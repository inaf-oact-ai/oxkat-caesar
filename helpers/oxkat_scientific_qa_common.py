"""Shared deterministic scientific QA infrastructure for OXKAT.

Provide bounded read-only scientific measurements, statistical
accumulators, resource management and portable report publication.

Stage-specific scientific diagnostics and scientific acceptance
decisions are outside the responsibility of this module.
"""

from collections import defaultdict
from contextlib import contextmanager
import json
import math
import os
from pathlib import Path
import tempfile
import time
import hashlib
import numpy as np


# Bound scientific I/O and report generation independently of the size
# of the original observation.
DEFAULT_MAX_SECONDS = 900
MAX_CHUNK_ROWS = 4096
MAX_CHUNK_ELEMENTS = 1024 * 1024
MAX_REPORT_BYTES = 256 * 1024
MAX_DETAIL_GROUPS = 256

# Retain a small deterministic selection of poorly covered scientific
# groups in the primary summary, independently of detailed diagnostics.
MAX_SUMMARY_GROUPS = 5

# -----------------------------------------------------------------------------
# Scientific diagnostic resource management
# -----------------------------------------------------------------------------

class QALimitError(RuntimeError):
	"""A configured scientific diagnostic resource limit was reached."""


class Budget:
	"""Shared monotonic time budget for scientific diagnostic operations."""

	def __init__(self, seconds=DEFAULT_MAX_SECONDS):
		if not isinstance(seconds, (int, float)) or not math.isfinite(seconds) or seconds <= 0:
			raise ValueError('Invalid scientific QA time budget')

		self.deadline = time.monotonic() + seconds

	def check(self):
		"""Stop additional scientific I/O when the time budget is exhausted."""
		if time.monotonic() >= self.deadline:
			raise QALimitError('Scientific QA time budget exhausted')


# -----------------------------------------------------------------------------
# Read-only scientific table access
# -----------------------------------------------------------------------------

@contextmanager
def open_table(path, table_factory):
	"""Open one scientific table read-only and always release its handle."""
	path = Path(path)

	if not path.is_dir() or path.is_symlink():
		raise ValueError('Scientific table is unavailable or not a real directory')

	table = table_factory(str(path), readonly=True, ack=False)

	try:
		yield table
	finally:
		table.close()


def chunk_rows(cell_shape):
	"""Choose a row count from the scientific array size per table row."""
	elements = math.prod(cell_shape)

	if elements <= 0 or elements > MAX_CHUNK_ELEMENTS:
		raise QALimitError('Scientific table cell exceeds element budget')

	return max(1, min(MAX_CHUNK_ROWS, MAX_CHUNK_ELEMENTS // elements))


def read_column(table, name, start, count):
	"""Read a bounded column section using the pyrap table interface."""
	return np.asarray(table.getcol(name, startrow=start, nrow=count))


# -----------------------------------------------------------------------------
# Common statistical measurement primitives
# -----------------------------------------------------------------------------

def fraction(numerator, denominator):
	"""Return a physical fraction or null when the denominator is absent."""
	if not 0 <= numerator <= denominator:
		raise ValueError('Invalid scientific fraction counts')

	return numerator / denominator if denominator else None


def count_summary(total, flagged):
	"""Return exact sample counts and their measured flagging fraction."""
	total = int(total)
	flagged = int(flagged)

	return {
		'total': total,
		'flagged': flagged,
		'unflagged': total - flagged,
		'flagged_fraction': fraction(flagged, total)
	}


def channel_ranges(indices):
	"""Compress exact channel indices into inclusive contiguous ranges."""
	values = sorted(set(int(value) for value in indices))

	if not values:
		return []

	ranges = []
	start = previous = values[0]

	for value in values[1:]:
		if value != previous + 1:
			ranges.append([start, previous])
			start = value

		previous = value

	ranges.append([start, previous])

	return ranges


class RunningStats:
	"""Bounded-memory finite-value statistics using parallel variance updates."""

	def __init__(self):
		self.count = 0
		self.mean = 0.0
		self.m2 = 0.0
		self.minimum = None
		self.maximum = None

	def add(self, values):
		"""Merge one batch without retaining individual scientific values."""
		values = np.asarray(values, dtype=np.float64)
		values = values[np.isfinite(values)]

		if not values.size:
			return

		count = int(values.size)
		mean = float(np.mean(values))
		m2 = float(np.sum((values - mean) ** 2))
		minimum = float(np.min(values))
		maximum = float(np.max(values))

		combined_count = self.count + count
		delta = mean - self.mean

		self.m2 += m2 + delta * delta * self.count * count / combined_count
		self.mean += delta * count / combined_count
		self.count = combined_count

		self.minimum = minimum if self.minimum is None else min(self.minimum, minimum)
		self.maximum = maximum if self.maximum is None else max(self.maximum, maximum)

	def result(self):
		"""Return population statistics with an explicit finite-value count."""
		return {
			'count': self.count,
			'mean': self.mean if self.count else None,
			'stddev': math.sqrt(max(0.0, self.m2 / self.count)) if self.count else None,
			'min': self.minimum,
			'max': self.maximum
		}


class CircularStats:
	"""Circular phase statistics that respect phase wrapping."""

	def __init__(self):
		self.count = 0
		self.sin_sum = 0.0
		self.cos_sum = 0.0

	def add(self, radians):
		"""Accumulate finite phase values in radians."""
		values = np.asarray(radians, dtype=np.float64)
		values = values[np.isfinite(values)]

		self.count += int(values.size)
		self.sin_sum += float(np.sum(np.sin(values)))
		self.cos_sum += float(np.sum(np.cos(values)))

	def result(self):
		"""Return circular mean, resultant length and circular dispersion."""
		if not self.count:
			return {
				'count': 0,
				'mean_deg': None,
				'resultant_length': None,
				'circular_stddev_deg': None
			}

		length = min(1.0, math.hypot(self.sin_sum, self.cos_sum) / self.count)

		return {
			'count': self.count,
			'mean_deg': math.degrees(math.atan2(self.sin_sum, self.cos_sum)) if length > 1e-12 else None,
			'resultant_length': length,
			'circular_stddev_deg': math.degrees(math.sqrt(-2.0 * math.log(length))) if length > 1e-12 else None
		}


# -----------------------------------------------------------------------------
# Scientific JSON and observation metadata
# -----------------------------------------------------------------------------

def json_safe(value):
	"""Convert scientific scalar values into strict portable JSON values."""
	if isinstance(value, np.generic):
		return json_safe(value.item())

	if isinstance(value, float) and not math.isfinite(value):
		return None

	if isinstance(value, np.ndarray):
		return json_safe(value.tolist())

	if isinstance(value, dict):
		return {str(key): json_safe(item) for key, item in value.items()}

	if isinstance(value, (tuple, list)):
		return [json_safe(item) for item in value]

	if value is None or isinstance(value, (str, bool, int, float)):
		return value

	raise TypeError('Unsupported scientific QA JSON value')

def read_bounded_artifact(path, max_bytes):
	"""Read an ordinary scientific artifact within an explicit byte budget."""
	path = Path(path)

	if not path.is_file() or path.is_symlink():
		raise ValueError('Scientific artifact is unavailable')

	if path.stat().st_size > max_bytes:
		raise QALimitError('Scientific artifact exceeds supported size')

	with path.open('rb') as stream:
		payload = stream.read(max_bytes + 1)

	if len(payload) > max_bytes:
		raise QALimitError('Scientific artifact exceeds supported size')

	return payload, hashlib.sha256(payload).hexdigest()


def read_json_artifact(path, max_bytes):
	"""Read a bounded JSON object and retain its content digest."""
	payload, digest = read_bounded_artifact(path, max_bytes)
	document = json.loads(payload)

	if not isinstance(document, dict):
		raise ValueError('Scientific JSON artifact must contain an object')

	return document, digest


def read_text_artifact(path, max_bytes):
	"""Read a bounded scientific text artifact and its content digest."""
	payload, digest = read_bounded_artifact(path, max_bytes)

	return payload.decode('utf-8', errors='replace'), digest


def validate_ms_name(name):
	"""Validate an explicit published Measurement Set identity."""
	if not isinstance(name, str) or Path(name).name != name or not name.endswith('.ms'):
		raise ValueError('Invalid target Measurement Set identity')

	return name
	
	
def read_project_info(results):
	"""Read the published observation metadata without exposing host paths."""
	path = Path(results) / 'project_info.json'

	if not path.is_file() or path.is_symlink():
		raise ValueError('Published project metadata is unavailable')

	if path.stat().st_size > 1024 * 1024:
		raise QALimitError('Project metadata exceeds scientific QA limit')

	with path.open(encoding='utf-8') as stream:
		info = json.load(stream)

	if not isinstance(info, dict):
		raise ValueError('Invalid published project metadata')

	return info


def _diagnostic_error(source, exc):
	"""Represent unavailable diagnostics without exposing internal paths."""
	return {
		'source': source,
		'status': 'UNAVAILABLE',
		'error_type': type(exc).__name__
	}


# -----------------------------------------------------------------------------
# Measurement Set metadata and spectral coordinates
# -----------------------------------------------------------------------------

def read_ms_metadata(ms_path, table_factory, budget):
	"""Read scientific identities and frequency coordinates from MS subtables."""
	budget.check()

	with open_table(ms_path / 'FIELD', table_factory) as table:
		fields = [str(value) for value in table.getcol('NAME')]

	with open_table(ms_path / 'ANTENNA', table_factory) as table:
		antennas = [str(value) for value in table.getcol('NAME')]

	with open_table(ms_path / 'DATA_DESCRIPTION', table_factory) as table:
		spw_ids = table.getcol('SPECTRAL_WINDOW_ID')
		pol_ids = table.getcol('POLARIZATION_ID')

		descriptions = {
			index: {
				'spw_id': int(spw_id),
				'polarization_id': int(pol_id)
			}
			for index, (spw_id, pol_id) in enumerate(zip(spw_ids, pol_ids))
		}

	with open_table(ms_path / 'POLARIZATION', table_factory) as table:
		polarizations = {
			index: [int(value) for value in table.getcell('CORR_TYPE', index)]
			for index in range(table.nrows())
		}

	spectral_windows = {}

	with open_table(ms_path / 'SPECTRAL_WINDOW', table_factory) as table:
		for index in range(table.nrows()):
			budget.check()

			frequencies = np.asarray(table.getcell('CHAN_FREQ', index), dtype=np.float64)
			widths = np.asarray(table.getcell('CHAN_WIDTH', index), dtype=np.float64)

			if frequencies.ndim != 1 or widths.shape != frequencies.shape:
				raise ValueError('Unsupported spectral-window frequency shape')

			if not np.all(np.isfinite(frequencies)) or not np.all(np.isfinite(widths)):
				raise ValueError('Non-finite spectral metadata')

			spectral_windows[index] = {
				'frequencies_hz': frequencies,
				'widths_hz': widths
			}

	return {
		'fields': fields,
		'antennas': antennas,
		'descriptions': descriptions,
		'polarizations': polarizations,
		'spectral_windows': spectral_windows
	}


def _spectral_metadata_summary(spw_id, spectral):
	"""Describe actual channel centers, widths and approximate bandwidth."""
	frequencies = spectral['frequencies_hz']
	widths = spectral['widths_hz']

	if not frequencies.size:
		raise ValueError('Empty spectral window')

	return {
		'spw_id': int(spw_id),
		'channel_count': int(frequencies.size),
		'first_channel_hz': float(frequencies[0]),
		'last_channel_hz': float(frequencies[-1]),
		'min_channel_center_hz': float(np.min(frequencies)),
		'max_channel_center_hz': float(np.max(frequencies)),
		'min_abs_channel_width_hz': float(np.min(np.abs(widths))),
		'max_abs_channel_width_hz': float(np.max(np.abs(widths))),
		'summed_channel_width_hz': float(np.sum(np.abs(widths)))
	}


# -----------------------------------------------------------------------------
# Scientific subgroup and spectral flagging measurements
# -----------------------------------------------------------------------------

def _accumulate_group_counts(groups, ids, totals, flagged):
	"""Accumulate exact integer denominators and flagged counts by identity."""
	ids = np.asarray(ids)

	for group_id in np.unique(ids):
		mask = ids == group_id
		key = int(group_id)

		groups[key][0] += int(np.sum(totals[mask], dtype=np.int64))
		groups[key][1] += int(np.sum(flagged[mask], dtype=np.int64))


def _group_summary(groups, names=None):
	"""Serialize bounded scientific group summaries with coverage accounting."""
	ordered = sorted(groups.items())

	if len(ordered) > MAX_DETAIL_GROUPS:
		# Prefer poorly covered groups for review, while explicitly
		# declaring that the remaining group records were omitted.
		ordered.sort(
			key=lambda item: (
				-(item[1][1] / item[1][0] if item[1][0] else 0.0),
				item[0]
			)
		)

	selected = ordered[:MAX_DETAIL_GROUPS]

	result = []

	for group_id, (total, flagged) in selected:
		record = {'id': group_id, **count_summary(total, flagged)}

		if names is not None and 0 <= group_id < len(names):
			record['name'] = names[group_id]

		result.append(record)

	return {
		'group_count': len(groups),
		'returned_group_count': len(result),
		'omitted_group_count': len(groups) - len(result),
		'groups': result
	}


def summarize_channel_flags(total, flagged, spectral):
	"""Summarize measured channel flagging without emitting full arrays.

	Channel width sums describe available spectral coverage, not an
	effective imaging sensitivity or exact usable bandwidth estimate.
	"""
	total = np.asarray(total, dtype=np.int64)
	flagged = np.asarray(flagged, dtype=np.int64)

	observed = total > 0
	fully_flagged = observed & (flagged == total)
	fully_unflagged = observed & (flagged == 0)
	partly_flagged = observed & (flagged > 0) & (flagged < total)
	has_unflagged = observed & (flagged < total)

	fractions = np.divide(
		flagged,
		total,
		out=np.zeros(total.shape, dtype=np.float64),
		where=observed
	)

	widths = np.abs(spectral['widths_hz'])

	return {
		'channel_count': int(total.size),
		'observed_channel_count': int(np.count_nonzero(observed)),
		'unobserved_channel_count': int(np.count_nonzero(~observed)),
		'fully_flagged_channel_count': int(np.count_nonzero(fully_flagged)),
		'fully_unflagged_channel_count': int(np.count_nonzero(fully_unflagged)),
		'partly_flagged_channel_count': int(np.count_nonzero(partly_flagged)),
		'fully_flagged_channel_ranges': channel_ranges(np.flatnonzero(fully_flagged)),
		'channel_width_sum_with_unflagged_samples_hz': float(np.sum(widths[has_unflagged])),
		'channel_width_sum_fully_flagged_hz': float(np.sum(widths[fully_flagged])),
		'flagged_fraction_quantiles': (
			[float(value) for value in np.percentile(fractions[observed], [0, 25, 50, 75, 100])]
			if np.any(observed) else None
		),
		'quantile_percentiles': [0, 25, 50, 75, 100]
	}


# -----------------------------------------------------------------------------
# Independent Measurement Set visibility flagging measurements
# -----------------------------------------------------------------------------

def measure_data_description(table, dd_id, metadata, budget):
	"""Measure one uniform MS data-description group in bounded chunks.

	FLAG is interpreted using the python-casacore row, channel and
	correlation ordering. FLAG_ROW marks every sample in that row.

	Overall statistics include autocorrelations; cross-correlation
	statistics explicitly exclude them.
	"""
	description = metadata['descriptions'][dd_id]
	spectral = metadata['spectral_windows'][description['spw_id']]
	correlations = metadata['polarizations'][description['polarization_id']]

	nchan = int(spectral['frequencies_hz'].size)
	ncorr = len(correlations)
	expected_shape = (nchan, ncorr)

	rows = int(table.nrows())
	processed = 0

	all_total = all_flagged = 0
	cross_total = cross_flagged = 0
	flagged_rows = 0

	by_field = defaultdict(lambda: [0, 0])
	by_antenna = defaultdict(lambda: [0, 0])
	by_scan = defaultdict(lambda: [0, 0])

	correlation_total = np.zeros(ncorr, dtype=np.int64)
	correlation_flagged = np.zeros(ncorr, dtype=np.int64)

	channel_total = np.zeros(nchan, dtype=np.int64)
	channel_flagged = np.zeros(nchan, dtype=np.int64)

	batch_rows = chunk_rows(expected_shape)
	status = 'COMPLETE'

	try:
		while processed < rows:
			budget.check()

			count = min(batch_rows, rows - processed)

			flags = read_column(table, 'FLAG', processed, count).astype(bool, copy=False)
			row_flags = read_column(table, 'FLAG_ROW', processed, count).astype(bool, copy=False)

			if flags.shape != (count, nchan, ncorr) or row_flags.shape != (count,):
				raise ValueError('Unexpected MS FLAG or FLAG_ROW array shape')

			antenna1 = read_column(table, 'ANTENNA1', processed, count)
			antenna2 = read_column(table, 'ANTENNA2', processed, count)
			field_ids = read_column(table, 'FIELD_ID', processed, count)
			scans = read_column(table, 'SCAN_NUMBER', processed, count)

			if any(values.shape != (count,) for values in (antenna1, antenna2, field_ids, scans)):
				raise ValueError('Unexpected MS row metadata shape')

			# FLAG_ROW is authoritative for complete row exclusion.
			flags = flags | row_flags[:, None, None]

			per_row_total = np.full(count, nchan * ncorr, dtype=np.int64)
			per_row_flagged = np.sum(flags, axis=(1, 2), dtype=np.int64)

			all_total += int(np.sum(per_row_total))
			all_flagged += int(np.sum(per_row_flagged))
			flagged_rows += int(np.count_nonzero(row_flags))

			cross = antenna1 != antenna2

			cross_total += int(np.sum(per_row_total[cross]))
			cross_flagged += int(np.sum(per_row_flagged[cross]))

			# Scientific subgroup diagnostics use cross-correlations
			# so intentionally flagged autocorrelations do not bias them.
			_accumulate_group_counts(
				by_field, field_ids[cross],
				per_row_total[cross], per_row_flagged[cross]
			)

			_accumulate_group_counts(
				by_scan, scans[cross],
				per_row_total[cross], per_row_flagged[cross]
			)

			# A cross-correlation contributes once to each participating
			# antenna. These denominators must not be summed globally.
			for antenna_ids in (antenna1, antenna2):
				_accumulate_group_counts(
					by_antenna, antenna_ids[cross],
					per_row_total[cross], per_row_flagged[cross]
				)

			cross_flags = flags[cross]
			cross_rows = int(np.count_nonzero(cross))

			channel_total += cross_rows * ncorr
			channel_flagged += np.sum(cross_flags, axis=(0, 2), dtype=np.int64)

			correlation_total += cross_rows * nchan
			correlation_flagged += np.sum(cross_flags, axis=(0, 1), dtype=np.int64)

			processed += count

	except QALimitError:
		status = 'PARTIAL'

	return {
		'status': status,
		'data_description_id': int(dd_id),
		'spectral_window_id': description['spw_id'],
		'polarization_id': description['polarization_id'],
		'rows_total': rows,
		'rows_processed': processed,
		'row_coverage': fraction(processed, rows),
		'flag_row_true_count': flagged_rows,
		'all_samples': count_summary(all_total, all_flagged),
		'cross_correlations': count_summary(cross_total, cross_flagged),
		'cross_correlation_fields': _group_summary(by_field, metadata['fields']),
		'cross_correlation_antennas': _group_summary(by_antenna, metadata['antennas']),
		'cross_correlation_scans': _group_summary(by_scan),
		'cross_correlation_polarizations': [
			{
				'correlation_index': index,
				'casa_correlation_type': correlation_type,
				**count_summary(correlation_total[index], correlation_flagged[index])
			}
			for index, correlation_type in enumerate(correlations)
		],
		'cross_correlation_channels': summarize_channel_flags(
			channel_total, channel_flagged, spectral
		)
	}


def measure_measurement_set(ms_path, table_factory, budget):
	"""Collect independent final flagging measurements for one derived MS."""
	metadata = read_ms_metadata(ms_path, table_factory, budget)

	result = {
		'path': ms_path.name,
		'status': 'COMPLETE',
		'method': 'Exact FLAG OR FLAG_ROW counts over processed rows',
		'fields': metadata['fields'],
		'antenna_count': len(metadata['antennas']),
		'spectral_windows': [
			_spectral_metadata_summary(index, spectral)
			for index, spectral in sorted(metadata['spectral_windows'].items())
		],
		'data_descriptions': []
	}

	with open_table(ms_path, table_factory) as table:
		result['rows_total'] = int(table.nrows())

		for dd_id in sorted(metadata['descriptions']):
			try:
				budget.check()

				# A selection avoids assuming that all MS rows have the
				# same number of channels or polarization correlations.
				selected = table.query('DATA_DESC_ID == %d' % dd_id)

				try:
					group = measure_data_description(
						selected, dd_id, metadata, budget
					)
				finally:
					selected.close()

				result['data_descriptions'].append(group)

				if group['status'] != 'COMPLETE':
					result['status'] = 'PARTIAL'
					break

			except QALimitError:
				result['status'] = 'PARTIAL'
				break

	groups = result['data_descriptions']
	processed = sum(group['rows_processed'] for group in groups)

	result['rows_processed'] = processed
	result['row_coverage'] = fraction(processed, result['rows_total'])

	for scope in ('all_samples', 'cross_correlations'):
		result[scope] = count_summary(
			sum(group[scope]['total'] for group in groups),
			sum(group[scope]['flagged'] for group in groups)
		)

	if processed != result['rows_total']:
		result['status'] = 'PARTIAL'

	return result, metadata


def summarize_visibility_groups(section):
	"""Preserve bounded representative scientific group coverage.

	Group records are selected by measured flagged fraction, not by
	assumed antenna quality or scientific importance.

	The number of omitted records includes omissions already made by
	the underlying Measurement Set diagnostic implementation.
	"""
	if not isinstance(section, dict):
		return None

	groups = section.get('groups', [])

	if not isinstance(groups, list):
		raise ValueError('Invalid visibility group inventory')

	observed = [
		item for item in groups
		if item.get('total', 0) > 0
		and item.get('flagged_fraction') is not None
	]

	selected = sorted(
		observed,
		key=lambda item: (-item['flagged_fraction'], item['id'])
	)[:MAX_SUMMARY_GROUPS]

	group_count = section.get('group_count', len(groups))

	return {
		'group_count': group_count,
		'available_group_record_count': len(groups),
		'returned_group_count': len(selected),
		'omitted_group_count': group_count - len(selected),
		'selection_method': 'highest_measured_flagged_fraction',
		'groups': selected,
	}


def summarize_data_description(measurement):
	"""Retain compact spectral and subgroup flagging measurements.

	Data-description identities are preserved so distinct spectral
	windows and polarization configurations are not combined.
	"""
	return {
		'status': measurement.get('status'),
		'data_description_id': measurement.get('data_description_id'),
		'spectral_window_id': measurement.get('spectral_window_id'),
		'polarization_id': measurement.get('polarization_id'),
		'rows_total': measurement.get('rows_total'),
		'rows_processed': measurement.get('rows_processed'),
		'row_coverage': measurement.get('row_coverage'),
		'flag_row_true_count': measurement.get('flag_row_true_count'),
		'all_samples': measurement.get('all_samples'),
		'cross_correlations': measurement.get('cross_correlations'),
		'cross_correlation_channels': measurement.get('cross_correlation_channels'),
		'cross_correlation_polarizations': measurement.get(
			'cross_correlation_polarizations', []
		),
		'cross_correlation_fields': summarize_visibility_groups(
			measurement.get('cross_correlation_fields')
		),
		'cross_correlation_antennas': summarize_visibility_groups(
			measurement.get('cross_correlation_antennas')
		),
		'cross_correlation_scans': summarize_visibility_groups(
			measurement.get('cross_correlation_scans')
		),
	}


def summarize_measurement_set(measurement):
	"""Retain independent final visibility and spectral coverage diagnostics."""
	return {
		'path': measurement['path'],
		'status': measurement['status'],
		'method': measurement.get('method'),
		'rows_total': measurement.get('rows_total'),
		'rows_processed': measurement.get('rows_processed'),
		'row_coverage': measurement.get('row_coverage'),
		'fields': measurement.get('fields'),
		'antenna_count': measurement.get('antenna_count'),
		'spectral_windows': measurement.get('spectral_windows', []),
		'all_samples': measurement.get('all_samples'),
		'cross_correlations': measurement.get('cross_correlations'),
		'data_descriptions': [
			summarize_data_description(item)
			for item in measurement.get('data_descriptions', [])
		],
	}
	
# -----------------------------------------------------------------------------
# Bounded scientific QA serialization and atomic publication
# -----------------------------------------------------------------------------

def encode_report(report):
	"""Encode a scientific report as strict, portable JSON bytes."""
	return (
		json.dumps(
			json_safe(report),
			sort_keys=True,
			separators=(',', ':'),
			ensure_ascii=True,
			allow_nan=False
		) + '\n'
	).encode('utf-8')


def serialize_report(report, *, max_bytes=None, compact_details=None):
	"""Serialize a bounded scientific QA report.

	The common mechanism preserves the primary report envelope,
	scientific summary, provenance and measurement coverage.

	An optional stage-specific compaction policy may first remove
	selected detailed records while preserving their omission metadata.

	If the report remains too large, all remaining detailed diagnostics
	are omitted explicitly. Scientific summary values are never
	silently truncated.
	"""
	if max_bytes is None:
		max_bytes = MAX_REPORT_BYTES

	if not isinstance(max_bytes, int) or isinstance(max_bytes, bool) or max_bytes <= 0:
		raise ValueError('Invalid scientific QA report size limit')

	payload = encode_report(report)

	if len(payload) <= max_bytes:
		return payload

	original_size = len(payload)

	# Give the producing stage an opportunity to compact detailed
	# scientific diagnostics using its own measurement semantics.
	if compact_details is not None:
		compact = compact_details(json.loads(payload), original_size)

		if compact is not None:
			compact_payload = encode_report(compact)

			if len(compact_payload) <= max_bytes:
				return compact_payload

	# Preserve the original scientific envelope and summary rather
	# than using a partially modified stage-specific report.
	reduced = dict(report)

	reduced['status'] = (
		'PARTIAL' if report['status'] == 'COMPLETE'
		else report['status']
	)

	reduced['limitations'] = list(report['limitations']) + [
		'Detailed diagnostics omitted to satisfy the serialized report size limit.'
	]

	omitted_sections = sorted(report['diagnostics'])

	# Maintain the existing diagnostic compaction representation for
	# consumers of previously generated 1GC scientific QA reports.
	reduced['diagnostics'] = {
		'details_omitted': True,
		'original_report_size_bytes': original_size,
		'omitted_sections': omitted_sections,
	}

	# Publish compaction information outside the optional detailed
	# diagnostics so consumers can project it independently.
	reduced['report_compaction'] = {
		**report.get('report_compaction', {}),
		'original_report_size_bytes': original_size,
		'omitted_sections': omitted_sections,
	}

	payload = encode_report(reduced)

	if len(payload) > max_bytes:
		raise QALimitError('Scientific QA summary exceeds report size limit')

	return payload


def write_report(report, destination, *, serializer=None):
	"""Atomically publish a complete bounded scientific QA document."""
	destination = Path(destination)

	if serializer is None:
		serializer = serialize_report

	payload = serializer(report)
	temporary = None

	try:
		with tempfile.NamedTemporaryFile(
			mode='wb',
			dir=str(destination.parent),
			prefix='.scientific-qa-',
			suffix='.tmp',
			delete=False
		) as stream:
			temporary = Path(stream.name)
			stream.write(payload)
			stream.flush()
			os.fsync(stream.fileno())

		os.replace(str(temporary), str(destination))
		temporary = None

	finally:
		if temporary is not None:
			temporary.unlink(missing_ok=True)

	return len(payload)
	
def read_published_report_status(destination):
	"""Read the status of the serialized scientific QA report.

	The published report may differ from the original in-memory
	report because bounded serialization can omit detailed records.
	"""
	destination = Path(destination)

	with destination.open(encoding='utf-8') as stream:
		document = json.load(stream)

	status = document.get('status')

	if status not in ('COMPLETE', 'PARTIAL', 'UNAVAILABLE'):
		raise ValueError('Invalid published scientific QA report status')

	return status	

"""Deterministic read-only scientific diagnostics for OXKAT 1GC.

The report describes measured scientific products and observed execution
diagnostics. It does not determine scientific acceptance or control the
pipeline lifecycle.

Designed for the NumPy and pyrap environment of the OXKAT scientific image.
"""

import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import hashlib
import json
import math
import os
from pathlib import Path
import re
import tempfile
import time

import numpy as np


SCHEMA_VERSION = '1.0'
DIAGNOSTIC_VERSION = '1.0'

# Bound scientific I/O and report generation independently of the size
# of the original observation.
DEFAULT_MAX_SECONDS = 900
MAX_CHUNK_ROWS = 4096
MAX_CHUNK_ELEMENTS = 1024 * 1024
MAX_REPORT_BYTES = 256 * 1024
MAX_TABLES = 128
MAX_LOG_BYTES = 32 * 1024 * 1024
MAX_LOG_FILES = 128
MAX_LOG_LINE_BYTES = 65536
MAX_LOG_RECORDS = 20000
MAX_PLOTS = 512
MAX_DETAIL_GROUPS = 256

CONFIG_KEYS = (
	'BAND',
	'CAL_1GC_REF_ANT',
	'CAL_1GC_REF_POOL',
	'CAL_1GC_PRIMARY',
	'CAL_1GC_SECONDARIES',
	'CAL_1GC_TARGETS',
	'CAL_1GC_PRIMARY_MODEL',
	'CAL_1GC_FREQRANGE',
	'CAL_1GC_UVRANGE',
	'CAL_1GC_FILLGAPS',
	'CAL_1GC_BAD_FREQS',
	'CAL_1GC_BL_FREQS',
	'CAL_1GC_BL_FLAG_UVRANGE'
)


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


def chunk_rows(cell_shape):
	"""Choose a row count from the scientific array size per table row."""
	elements = math.prod(cell_shape)

	if elements <= 0 or elements > MAX_CHUNK_ELEMENTS:
		raise QALimitError('Scientific table cell exceeds element budget')

	return max(1, min(MAX_CHUNK_ROWS, MAX_CHUNK_ELEMENTS // elements))


def read_column(table, name, start, count):
	"""Read a bounded column section using the pyrap table interface."""
	return np.asarray(table.getcol(name, startrow=start, nrow=count))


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


def read_effective_configuration(config):
	"""Capture selected effective run settings rather than only overrides."""
	result = {}

	if config is None:
		return result

	for name in CONFIG_KEYS:
		if hasattr(config, name):
			value = json_safe(getattr(config, name))

			# Model paths are not portable configuration identities.
			if name == 'CAL_1GC_PRIMARY_MODEL' and isinstance(value, str) and '/' in value:
				value = Path(value).name

			result[name] = value

	return result
	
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
	
	
def calibration_kind(name):
	"""Identify OXKAT calibration operations from upstream table names."""
	suffix = name.rsplit('.', 1)[-1]

	if re.fullmatch(r'K[0-9]+', suffix):
		return 'delay'

	if re.fullmatch(r'B[0-9]+', suffix):
		return 'bandpass'

	if re.fullmatch(r'G[0-9]+', suffix):
		return 'gain'

	if re.fullmatch(r'flux[0-9]+', suffix):
		return 'flux_scale'

	return 'unknown'


def solution_summary(total, flagged, nonfinite, valid):
	"""Summarize stored solution elements and disjoint validity categories."""
	total = int(total)
	flagged = int(flagged)
	nonfinite = int(nonfinite)
	valid = int(valid)

	if flagged + nonfinite + valid != total:
		raise ValueError('Inconsistent calibration solution counts')

	return {
		'stored_elements': total,
		'flagged_elements': flagged,
		'unflagged_nonfinite_elements': nonfinite,
		'valid_elements': valid,
		'valid_fraction': fraction(valid, total),
		'flagged_fraction': fraction(flagged, total)
	}


def _parameter_units(table, column):
	"""Read declared parameter units when provided by the CASA table."""
	keywords = table.getcolkeywords(column)
	units = keywords.get('QuantumUnits')

	if units is None:
		return None

	return json_safe(units)


def measure_calibration_table(path, table_factory, budget):
	"""Measure one CASA calibration table without modifying its contents.

	Stored, flagged and valid element statistics are not solver interval
	statistics. Interpolated and directly solved elements are not assumed
	to be distinguishable from the final table.
	"""
	result = {
		'path': 'GAINTABLES/' + path.name,
		'calibration_kind': calibration_kind(path.name),
		'status': 'COMPLETE',
		'method': 'Stored parameter elements; FLAG and finite-value checks',
		'direct_vs_interpolated': 'UNKNOWN'
	}

	parameters = RunningStats()
	phases = CircularStats()
	snr_stats = RunningStats()

	by_antenna = defaultdict(lambda: [0, 0])
	by_field = defaultdict(lambda: [0, 0])
	by_spw = defaultdict(lambda: [0, 0])

	total = flagged_count = nonfinite_count = valid_count = 0
	processed = 0

	with open_table(path, table_factory) as table:
		columns = set(table.colnames())

		parameter_columns = [
			name for name in ('CPARAM', 'FPARAM')
			if name in columns
		]

		if len(parameter_columns) != 1 or 'FLAG' not in columns:
			raise ValueError('Unsupported calibration parameter or FLAG columns')

		column = parameter_columns[0]

		result['parameter_column'] = column
		result['parameter_units'] = _parameter_units(table, column)
		result['snr_column_available'] = 'SNR' in columns

		rows = int(table.nrows())
		result['rows_total'] = rows

		# Process each SPW separately, since calibration-table cell
		# shapes may differ between spectral windows.
		if 'SPECTRAL_WINDOW_ID' in columns:
			observed_spws = set()

			for start in range(0, rows, MAX_CHUNK_ROWS):
				budget.check()

				values = read_column(
					table, 'SPECTRAL_WINDOW_ID',
					start, min(MAX_CHUNK_ROWS, rows - start)
				)

				observed_spws.update(int(value) for value in np.unique(values))

				if len(observed_spws) > MAX_DETAIL_GROUPS:
					raise QALimitError('Calibration spectral-window count exceeds limit')

			spw_ids = sorted(observed_spws)

		else:
			spw_ids = [None]

		spectral_details = []

		try:
			for spw_id in spw_ids:
				budget.check()

				selected = (
					table.query('SPECTRAL_WINDOW_ID == %d' % spw_id)
					if spw_id is not None else table
				)

				try:
					group_rows = int(selected.nrows())

					if not group_rows:
						continue

					shape = np.asarray(selected.getcell(column, 0)).shape

					if len(shape) != 2:
						raise ValueError('Unsupported calibration parameter cell shape')

					batch_rows = chunk_rows(shape)

					# In pyrap, CASA calibration array cells normally
					# expose parameter-channel and parameter axes.
					nchan, nparam = shape

					channel_total = np.zeros(nchan, dtype=np.int64)
					channel_valid = np.zeros(nchan, dtype=np.int64)

					polarization_total = np.zeros(nparam, dtype=np.int64)
					polarization_valid = np.zeros(nparam, dtype=np.int64)

					group_processed = 0

					while group_processed < group_rows:
						budget.check()

						count = min(batch_rows, group_rows - group_processed)

						values = read_column(selected, column, group_processed, count)
						flags = read_column(selected, 'FLAG', group_processed, count).astype(bool, copy=False)

						if values.shape != (count,) + shape or flags.shape != values.shape:
							raise ValueError('Unexpected calibration parameter array shape')

						if 'FLAG_ROW' in columns:
							row_flags = read_column(
								selected, 'FLAG_ROW', group_processed, count
							).astype(bool, copy=False)

							if row_flags.shape != (count,):
								raise ValueError('Unexpected calibration FLAG_ROW shape')

							flags = flags | row_flags[:, None, None]

						finite = np.isfinite(values)
						valid = ~flags & finite

						total += int(values.size)
						flagged_count += int(np.count_nonzero(flags))
						nonfinite_count += int(np.count_nonzero(~flags & ~finite))
						valid_count += int(np.count_nonzero(valid))

						good = values[valid]

						if column == 'CPARAM':
							parameters.add(np.abs(good))
							phases.add(np.angle(good))
						else:
							parameters.add(good)

						if 'SNR' in columns:
							snr = read_column(selected, 'SNR', group_processed, count)

							if snr.shape != values.shape:
								raise ValueError('Unexpected calibration SNR array shape')

							snr_stats.add(snr[valid])

						per_row_total = np.full(count, nchan * nparam, dtype=np.int64)

						# Here the complementary count represents
						# invalid elements, including non-finite values.
						per_row_invalid = np.sum(~valid, axis=(1, 2), dtype=np.int64)

						for column_name, accumulator in (
							('ANTENNA1', by_antenna),
							('FIELD_ID', by_field),
							('SPECTRAL_WINDOW_ID', by_spw)
						):
							if column_name in columns:
								ids = read_column(
									selected, column_name, group_processed, count
								)

								_accumulate_group_counts(
									accumulator, ids,
									per_row_total, per_row_invalid
								)

						channel_total += count * nparam
						channel_valid += np.sum(valid, axis=(0, 2), dtype=np.int64)

						polarization_total += count * nchan
						polarization_valid += np.sum(valid, axis=(0, 1), dtype=np.int64)

						group_processed += count
						processed += count

					# Parameter-channel indices are calibration-table
					# coordinates, not necessarily original MS channels.
					no_valid = (channel_total > 0) & (channel_valid == 0)

					spectral_details.append({
						'spectral_window_id': spw_id,
						'rows_processed': group_processed,
						'parameter_channel_count': nchan,
						'channels_without_valid_parameters': int(np.count_nonzero(no_valid)),
						'channels_without_valid_parameter_ranges': channel_ranges(
							np.flatnonzero(no_valid)
						),
						'parameters': [
							{
								'parameter_index': index,
								'stored_elements': int(polarization_total[index]),
								'valid_elements': int(polarization_valid[index]),
								'valid_fraction': fraction(
									int(polarization_valid[index]),
									int(polarization_total[index])
								)
							}
							for index in range(nparam)
						]
					})

				finally:
					if selected is not table:
						selected.close()

		except QALimitError:
			result['status'] = 'PARTIAL'

		result['spectral_details'] = spectral_details

	result['rows_processed'] = processed
	result['row_coverage'] = fraction(processed, result['rows_total'])

	result['solutions'] = solution_summary(
		total, flagged_count, nonfinite_count, valid_count
	)

	result['amplitude' if column == 'CPARAM' else 'parameter_values'] = parameters.result()

	if column == 'CPARAM':
		result['phase'] = phases.result()

	if result['snr_column_available']:
		result['snr'] = snr_stats.result()

	# Rename flagging-oriented group fields to accurately express
	# calibration validity rather than only explicit FLAG values.
	for name, groups in (
		('antennas', by_antenna),
		('fields', by_field),
		('spectral_windows', by_spw)
	):
		summary = _group_summary(groups)

		for group in summary['groups']:
			group['invalid_elements'] = group.pop('flagged')
			group['stored_elements'] = group.pop('total')
			group['valid_elements'] = group.pop('unflagged')
			group['valid_fraction'] = fraction(
				group['valid_elements'], group['stored_elements']
			)
			group.pop('flagged_fraction')

		result[name] = summary

	if processed != result['rows_total']:
		result['status'] = 'PARTIAL'

	return result
	
	
_WARNING_PATTERN = re.compile(
	r'Insufficient unflagged antennas to proceed with this solve',
	re.IGNORECASE
)

_SOLVER_TRIPLE_PATTERN = re.compile(
	r'expected\s*[:=]?\s*(\d+).*?attempted\s*[:=]?\s*(\d+).*?'
	r'succeeded\s*[:=]?\s*(\d+)',
	re.IGNORECASE
)

_SOLVER_SLASH_PATTERN = re.compile(
	r'expected\s*/\s*attempted\s*/\s*succeeded[^0-9]*'
	r'(\d+)\s*/\s*(\d+)\s*/\s*(\d+)',
	re.IGNORECASE
)

_INTERVAL_PATTERN = re.compile(
	r'For solint\s*=.*?found\s+(\d+)\s+solution intervals',
	re.IGNORECASE
)

_GOOD_BANDPASS_PATTERN = re.compile(
	r'Found good B Jones solutions in\s+(\d+)\s+solution intervals',
	re.IGNORECASE
)

def frequency_selection_mask(frequencies, spw_id, expressions):
	"""Evaluate supported CASA frequency selections at channel centers.

	This is an approximate geometric interpretation, not the CASA
	selection engine. Baseline constraints must be handled separately.
	"""
	frequencies = np.asarray(frequencies, dtype=np.float64)

	mask = np.zeros(frequencies.shape, dtype=bool)
	unsupported = []

	multipliers = {
		'hz': 1.0,
		'khz': 1e3,
		'mhz': 1e6,
		'ghz': 1e9
	}

	if not isinstance(expressions, (list, tuple)):
		return mask, ['Unsupported frequency selection container']

	for expression in expressions:
		if not isinstance(expression, str):
			unsupported.append('Non-string frequency selection')
			continue

		match = _FREQUENCY_RANGE_PATTERN.fullmatch(expression.strip())

		if match is None:
			unsupported.append(expression)
			continue

		parts = match.groupdict()

		if parts['spw'] != '*' and int(parts['spw']) != spw_id:
			continue

		low_unit = parts['low_unit'] or parts['high_unit']
		high_unit = parts['high_unit'] or parts['low_unit']

		if low_unit is None or high_unit is None:
			unsupported.append(expression)
			continue

		low = float(parts['low']) * multipliers[low_unit.lower()]

		high = (
			float(parts['high']) * multipliers[high_unit.lower()]
			if parts['high'] is not None else low
		)

		if high < low:
			low, high = high, low

		mask |= (frequencies >= low) & (frequencies <= high)

	return mask, unsupported


def warning_frequency_overlap(logs, metadata, configuration):
	"""Associate mapped warning channels with actual working-MS frequencies.

	Persistent channels are defined relative to all observed warning
	contexts for the same field and spectral window.

	This does not identify failed individual antenna solutions or
	reconstruct the exact operation-to-warning mapping.
	"""
	
	# Persistent-channel conclusions require all recognized contexts.
	# Do not silently calculate them from a truncated context inventory.
	if logs.get('warning_context_count', 0) != len(logs.get('warning_contexts', [])):
		return []

	if logs.get('status') != 'COMPLETE':
		return []

	if 'CAL_1GC_BAD_FREQS' not in configuration or 'CAL_1GC_BL_FREQS' not in configuration:
		return []
			
	groups = defaultdict(list)

	for context in logs.get('warning_contexts', []):
		spectral = metadata['spectral_windows'].get(context['spw_id'])

		if spectral is None:
			continue

		nchan = int(spectral['frequencies_hz'].size)
		channels = set()

		# Limit range expansion to actual scientific channel coordinates.
		# Out-of-range warning records must not produce arbitrary allocations.
		for first, last in context['channel_ranges']:
			start = max(0, first)
			stop = min(nchan, last + 1)

			if start < stop:
				channels.update(range(start, stop))

		groups[(context['field_id'], context['spw_id'])].append(channels)

	results = []

	for (field_id, spw_id), contexts in sorted(groups.items()):
		spectral = metadata['spectral_windows'].get(spw_id)

		if spectral is None:
			continue

		frequencies = spectral['frequencies_hz']
		nchan = int(frequencies.size)

		affected = set.union(*contexts)
		persistent = set.intersection(*contexts)

		valid_channels = {
			channel for channel in persistent
			if 0 <= channel < nchan
		}

		unconditional, unsupported_bad = frequency_selection_mask(
			frequencies,
			spw_id,
			configuration.get('CAL_1GC_BAD_FREQS', [])
		)

		conditional, unsupported_conditional = frequency_selection_mask(
			frequencies,
			spw_id,
			configuration.get('CAL_1GC_BL_FREQS', [])
		)

		unconditional_indices = set(np.flatnonzero(unconditional))
		conditional_indices = set(np.flatnonzero(conditional))

		overlap_bad = valid_channels & unconditional_indices
		overlap_conditional_only = (
			valid_channels & conditional_indices
		) - unconditional_indices

		overlap = overlap_bad | overlap_conditional_only

		results.append({
			'field_id': field_id,
			'spw_id': spw_id,
			'warning_context_count': len(contexts),
			'channel_coordinate_scope': 'Valid working-MS channel indices only',			
			'channel_count': nchan,
			'channels_mentioned_in_any_context': len(affected),
			'persistent_warning_channel_count': len(persistent),
			'persistent_warning_channel_ranges': channel_ranges(persistent),
			'overlap_unconditional_channel_centers': len(overlap_bad),
			'overlap_conditional_only_channel_centers': len(overlap_conditional_only),
			'outside_supported_selections': len(valid_channels - overlap),
			'overlap_fraction_of_mapped_persistent_channels': fraction(
				len(overlap), len(valid_channels)
			),
			'unsupported_unconditional_selections': unsupported_bad,
			'unsupported_conditional_selections': unsupported_conditional,
			'conditional_uvrange': configuration.get('CAL_1GC_BL_FLAG_UVRANGE'),
			'method': 'Approximate channel-center overlap; not exact CASA selection'
		})

	return results


def diagnostic_plot_inventory(results):
	"""Inventory existing diagnostic files without duplicating image payloads."""
	results = Path(results)
	entries = []
	counts = Counter()
	total_files = 0

	for directory_name in ('GAINPLOTS', 'VISPLOTS'):
		directory = results / directory_name

		if not directory.is_dir() or directory.is_symlink():
			continue

		for path in sorted(directory.iterdir(), key=lambda item: item.name):
			if not path.is_file() or path.is_symlink():
				continue

			suffix = path.suffix.lower()

			if suffix not in ('.png', '.html', '.json'):
				continue

			total_files += 1
			counts[directory_name + suffix] += 1

			if len(entries) >= MAX_PLOTS:
				continue

			entry = {
				'parent_directory': directory_name,
				'member_path': path.name,
				'size_bytes': path.stat().st_size,
				'format': suffix[1:]
			}

			if directory_name == 'GAINPLOTS':
				table_name = path.stem
				table_path = results / 'GAINTABLES' / table_name

				if table_path.is_dir() and not table_path.is_symlink():
					entry['calibration_table'] = 'GAINTABLES/' + table_name
					entry['calibration_kind'] = calibration_kind(table_name)

			entries.append(entry)

	return {
		'status': 'COMPLETE' if total_files <= MAX_PLOTS else 'PARTIAL',
		'file_count': total_files,
		'counts_by_directory_and_format': dict(counts),
		'returned_entries': len(entries),
		'omitted_entries': total_files - len(entries),
		'visual_contents_inspected': False,
		'entries': entries
	}

_FLAG_PERCENT_PATTERN = re.compile(
	r'Percentage of data flagged in table selection:\s*([0-9.]+)\s*%',
	re.IGNORECASE
)

_COORDINATE_PATTERNS = {
	'field_id': re.compile(r'\bfield(?:\s+id)?\s*[:=]?\s*(\d+)\b', re.IGNORECASE),
	'spw_id': re.compile(r'\bspw(?:\s+id)?\s*[:=]?\s*(\d+)\b', re.IGNORECASE),
	'channel': re.compile(r'\bchan(?:nel)?\s*[:=]?\s*(\d+)\b', re.IGNORECASE),
	'data_time': re.compile(r'\b\d{4}/\d{2}/\d{2}/\d{2}:\d{2}:\d{2}(?:\.\d+)?\b')
}

_FLUX_PATTERN = re.compile(
	r'\bFlux density for\b.*?(?:\bJy\b|Jansky)',
	re.IGNORECASE
)

_LEAP_PATTERN = re.compile(
	r'leap.second.*?(?:out of date|outdated|expired|not up.to.date)',
	re.IGNORECASE
)

_FREQUENCY_RANGE_PATTERN = re.compile(
	r'^(?P<spw>\*|\d+):'
	r'(?P<low>\d+(?:\.\d+)?)(?P<low_unit>Hz|kHz|MHz|GHz)?'
	r'(?:~(?P<high>\d+(?:\.\d+)?)(?P<high_unit>Hz|kHz|MHz|GHz)?)?$',
	re.IGNORECASE
)


def normalize_log_record(line):
	"""Normalize whitespace without discarding event times or coordinates."""
	return ' '.join(line.strip().split())


def classify_log_record(line):
	"""Recognize supported scientific diagnostics without broad assumptions."""
	if _WARNING_PATTERN.search(line):
		return 'insufficient_unflagged_antennas'

	if _SOLVER_TRIPLE_PATTERN.search(line) or _SOLVER_SLASH_PATTERN.search(line):
		return 'solver_intervals'

	if _GOOD_BANDPASS_PATTERN.search(line):
		return 'bandpass_good_intervals'

	if _INTERVAL_PATTERN.search(line):
		return 'expected_solution_intervals'

	if _FLAG_PERCENT_PATTERN.search(line):
		return 'reported_flagging_percentage'

	if _FLUX_PATTERN.search(line):
		return 'flux_density'

	if _LEAP_PATTERN.search(line):
		return 'leap_second_warning'

	if 'interpolation' in line.lower() and 'flagged solution channels' in line.lower():
		return 'bandpass_interpolation'

	return None


def _portable_log_excerpt(line):
	"""Bound diagnostic excerpts and redact absolute filesystem paths."""
	line = re.sub(
		r'(?<![\w/])/(?:[^/\s]+/)+[^ \t,;]+',
		'<path>',
		line
	)

	return line[:768]


def scan_scientific_logs(results, budget):
	"""Collect bounded scientific log records with source-aware deduplication.

	The maximum multiplicity of identical records across log files is
	used as a conservative mirrored-log deduplication estimate.

	Repeated identical records within the same source remain counted.
	No warning occurrence count is interpreted as a failed-solution ratio.
	"""
	results = Path(results)

	# Prioritize the CASA task logs and the aggregate reference
	# calibration logs, while retaining deterministic ordering.
	paths = sorted(
		(
			path for path in results.glob('*.log')
			if path.is_file() and not path.is_symlink()
		),
		key=lambda path: (
			0 if path.name.startswith('casa-') else 1,
			path.name
		)
	)

	records = defaultdict(Counter)
	file_coverage = []
	raw_counts = Counter()
	inspected_bytes = 0
	stored_record_count = 0
	status = 'COMPLETE'

	try:
		for path in paths[:MAX_LOG_FILES]:
			budget.check()

			size = path.stat().st_size
			consumed = 0

			with path.open('rb') as stream:
				while True:
					budget.check()

					remaining = MAX_LOG_BYTES - inspected_bytes

					if remaining <= 0:
						raise QALimitError('Scientific log byte budget exhausted')

					line = stream.readline(min(MAX_LOG_LINE_BYTES + 1, remaining))

					if not line:
						break

					consumed += len(line)
					inspected_bytes += len(line)

					if len(line) > MAX_LOG_LINE_BYTES:
						raise QALimitError('Scientific log line exceeds limit')

					# Do not interpret an incomplete line caused by a
					# bounded read as a complete scientific diagnostic.
					if not line.endswith(b'\n') and consumed < size:
						raise QALimitError('Incomplete bounded scientific log record')

					text = normalize_log_record(
						line.decode('utf-8', errors='replace')
					)

					kind = classify_log_record(text)

					if kind is None:
						continue

					raw_counts[kind] += 1
					key = (kind, text)

					if key not in records:
						if stored_record_count >= MAX_LOG_RECORDS:
							raise QALimitError('Scientific log record budget exhausted')

						stored_record_count += 1

					records[key][path.name] += 1

			file_coverage.append({
				'path': path.name,
				'size_bytes': size,
				'bytes_inspected': consumed
			})

	except QALimitError:
		status = 'PARTIAL'

		if 'path' in locals() and 'consumed' in locals():
			if not file_coverage or file_coverage[-1]['path'] != path.name:
				file_coverage.append({
					'path': path.name,
					'size_bytes': size,
					'bytes_inspected': consumed
				})

	if len(paths) > MAX_LOG_FILES:
		status = 'PARTIAL'

	deduplicated_counts = Counter()
	solver_records = []
	bandpass_expected_records = []
	bandpass_good_records = []
	flux_records = []
	anomalous_percentages = []
	warning_contexts = defaultdict(set)
	unmapped_warning_records = 0
	environmental_records = []

	for (kind, text), sources in sorted(records.items()):
		multiplicity = max(sources.values())
		deduplicated_counts[kind] += multiplicity

		record = {
			'occurrences': multiplicity,
			'sources': sorted(sources),
			'excerpt': _portable_log_excerpt(text)
		}

		if kind == 'solver_intervals':
			match = _SOLVER_TRIPLE_PATTERN.search(text) or _SOLVER_SLASH_PATTERN.search(text)
			expected, attempted, succeeded = map(int, match.groups())

			record.update({
				'expected': expected,
				'attempted': attempted,
				'succeeded': succeeded,
				'counts_consistent': 0 <= succeeded <= attempted <= expected
			})

			solver_records.append(record)

		elif kind == 'expected_solution_intervals':
			record['intervals'] = int(_INTERVAL_PATTERN.search(text).group(1))
			bandpass_expected_records.append(record)

		elif kind == 'bandpass_good_intervals':
			record['good_intervals'] = int(_GOOD_BANDPASS_PATTERN.search(text).group(1))
			bandpass_good_records.append(record)

		elif kind == 'reported_flagging_percentage':
			percentage = float(_FLAG_PERCENT_PATTERN.search(text).group(1))

			if not 0.0 <= percentage <= 100.0:
				record['reported_percentage'] = percentage
				anomalous_percentages.append(record)

		elif kind == 'flux_density':
			flux_records.append(record)

		elif kind == 'leap_second_warning':
			environmental_records.append(record)

		elif kind == 'insufficient_unflagged_antennas':
			coordinates = {}

			for name, pattern in _COORDINATE_PATTERNS.items():
				match = pattern.search(text)

				if match:
					coordinates[name] = (
						match.group(0) if name == 'data_time'
						else int(match.group(1))
					)

			if set(coordinates) != set(_COORDINATE_PATTERNS):
				unmapped_warning_records += multiplicity
				continue

			context = (
				coordinates['field_id'],
				coordinates['spw_id'],
				coordinates['data_time']
			)

			warning_contexts[context].add(coordinates['channel'])

	context_records = []

	for (field_id, spw_id, data_time), channels in sorted(warning_contexts.items()):
		context_records.append({
			'field_id': field_id,
			'spw_id': spw_id,
			'data_time': data_time,
			'channel_count': len(channels),
			'channel_ranges': channel_ranges(channels)
		})

	return {
		'status': status,
		'log_file_count': len(paths),
		'log_files': file_coverage,
		'inspected_bytes': inspected_bytes,
		'raw_record_counts': dict(raw_counts),
		'deduplicated_record_counts': dict(deduplicated_counts),
		'deduplication_method': 'Maximum identical normalized record multiplicity across inspected files',
		'solver_intervals': {
			'unit': 'reported solution intervals',
			'records': solver_records[:MAX_DETAIL_GROUPS],
			'record_count': len(solver_records),
			'expected_sum': sum(
				record['expected'] * record['occurrences']
				for record in solver_records
			),
			'attempted_sum': sum(
				record['attempted'] * record['occurrences']
				for record in solver_records
			),
			'succeeded_sum': sum(
				record['succeeded'] * record['occurrences']
				for record in solver_records
			)
		},
		'expected_solution_intervals': bandpass_expected_records[:MAX_DETAIL_GROUPS],
		'expected_solution_interval_record_count': len(bandpass_expected_records),
		'bandpass_good_intervals': bandpass_good_records[:MAX_DETAIL_GROUPS],
		'bandpass_good_interval_record_count': len(bandpass_good_records),
		'warning_contexts': context_records[:MAX_DETAIL_GROUPS],
		'warning_context_count': len(context_records),
		'unmapped_warning_records': unmapped_warning_records,
		'anomalous_flagging_percentages': anomalous_percentages[:MAX_DETAIL_GROUPS],
		'anomalous_flagging_percentage_record_count': len(anomalous_percentages),
		'flux_density_records': flux_records[:MAX_DETAIL_GROUPS],
		'flux_density_record_count': len(flux_records),
		'environmental_warnings': environmental_records[:MAX_DETAIL_GROUPS],
		'environmental_warning_record_count': len(environmental_records)
	}		
	
	
def _diagnostic_error(source, exc):
	"""Represent unavailable diagnostics without exposing internal paths."""
	return {
		'source': source,
		'status': 'UNAVAILABLE',
		'error_type': type(exc).__name__
	}


def build_scientific_summary(report):
	"""Build a compact overview without introducing scientific judgments."""
	measurements = report['diagnostics']['measurement_sets']
	tables = report['diagnostics']['calibration_tables']
	logs = report['diagnostics']['solver_diagnostics']
	plots = report['diagnostics']['diagnostic_plots']

	return {
		'measurement_sets': [
			{
				'path': item['path'],
				'status': item['status'],
				'rows_total': item.get('rows_total'),
				'rows_processed': item.get('rows_processed'),
				'row_coverage': item.get('row_coverage'),
				'all_samples': item.get('all_samples'),
				'cross_correlations': item.get('cross_correlations')
			}
			for item in measurements
		],
		'calibration_tables': [
			{
				'path': item['path'],
				'calibration_kind': item.get('calibration_kind'),
				'status': item['status'],
				'row_coverage': item.get('row_coverage'),
				'solutions': item.get('solutions'),
				'amplitude': item.get('amplitude'),
				'phase': item.get('phase'),
				'parameter_values': item.get('parameter_values'),
				'parameter_units': item.get('parameter_units'),
				'snr': item.get('snr')
			}
			for item in tables
		],
		'log_diagnostics': {
			'status': logs.get('status'),
			'raw_record_counts': logs.get('raw_record_counts'),
			'deduplicated_record_counts': logs.get('deduplicated_record_counts'),
			'solver_intervals': {
				key: value
				for key, value in logs.get('solver_intervals', {}).items()
				if key != 'records'
			},
			'warning_context_count': logs.get('warning_context_count'),
			'unmapped_warning_records': logs.get('unmapped_warning_records'),
			'warning_frequency_overlap': report['diagnostics']['warning_frequency_overlap'],
			'anomalous_flagging_percentage_record_count': logs.get(
				'anomalous_flagging_percentage_record_count'
			)
		},
		'diagnostic_plot_counts': plots.get('counts_by_directory_and_format', {}),
		'visual_contents_inspected': False
	}


def generate_report(results, configuration=None, table_factory=None,
		max_seconds=DEFAULT_MAX_SECONDS):
	"""Generate deterministic scientific measurements for published 1GC products.

	Independent diagnostic failures are recorded without converting a
	successful scientific execution into a failed pipeline job.

	No scientific acceptance or downstream execution decisions are made.
	"""
	results = Path(results)

	if not results.is_dir() or results.is_symlink():
		raise ValueError('Invalid scientific output directory')

	if table_factory is None:
		from pyrap.tables import table as table_factory

	budget = Budget(max_seconds)
	start = time.monotonic()

	limitations = [
		'Stored valid calibration parameters are not necessarily directly solved parameters.',
		'Calibration validity fractions use stored elements, not all theoretically expected solutions.',
		'Visibility flagging statistics are separate for each MS; products must not be summed.',
		'Partial table measurements are not representative random samples.',
		'Frequency-selection overlap is approximate and does not apply baseline constraints.',
		'Log deduplication estimates mirrored records, not globally unique scientific events.',
		'Diagnostic images are inventoried but not visually assessed.',
		'Visibility DATA and CORRECTED_DATA amplitude statistics are not measured.',
		'Flux-density log excerpts are not a complete structured fluxscale result.'
	]

	errors = []
	config = read_effective_configuration(configuration)

	if not config:
		limitations.append('Effective scientific configuration is unavailable.')

	diagnostics = {
		'measurement_sets': [],
		'calibration_tables': [],
		'solver_diagnostics': {},
		'warning_frequency_overlap': [],
		'diagnostic_plots': {}
	}

	report = {
		'schema_version': SCHEMA_VERSION,
		'producer': {
			'application': 'oxkat',
			'stage': '1GC',
			'diagnostic_name': 'scientific-qa',
			'diagnostic_version': DIAGNOSTIC_VERSION
		},
		'status': 'COMPLETE',
		'configuration': config,
		'limitations': limitations,
		'diagnostic_errors': errors,
		'diagnostics': diagnostics
	}

	try:
		project = read_project_info(results)

	except Exception as exc:
		project = {}
		errors.append(_diagnostic_error('project_info.json', exc))

	working_name = project.get('working_ms')
	target_names = project.get('target_ms', [])

	if not isinstance(target_names, list):
		target_names = []
		limitations.append('Unsupported target MS metadata representation.')

	report['observation'] = {
		'band': project.get('band'),
		'working_ms': working_name,
		'expected_target_ms': target_names,
		'target_names': project.get('target_names')
	}

	# Collect cheap scientific diagnostics before potentially expensive
	# Measurement Set scans so a time limit cannot discard all useful QA.
	try:
		diagnostics['solver_diagnostics'] = scan_scientific_logs(results, budget)

	except Exception as exc:
		errors.append(_diagnostic_error('execution_logs', exc))
		diagnostics['solver_diagnostics'] = {'status': 'UNAVAILABLE'}

	try:
		diagnostics['diagnostic_plots'] = diagnostic_plot_inventory(results)

	except Exception as exc:
		errors.append(_diagnostic_error('diagnostic_plots', exc))
		diagnostics['diagnostic_plots'] = {'status': 'UNAVAILABLE'}

	# Prioritize calibration tables over large MS scans.
	gain_dir = results / 'GAINTABLES'

	table_paths = []

	if gain_dir.is_dir() and not gain_dir.is_symlink():
		table_paths = sorted(
			path for path in gain_dir.glob('cal_1GC_*')
			if path.is_dir()
			and not path.is_symlink()
			and not path.name.endswith('.flagversions')
		)

	if not table_paths:
		limitations.append('No readable first-generation calibration tables discovered.')

	for path in table_paths[:MAX_TABLES]:
		try:
			diagnostics['calibration_tables'].append(
				measure_calibration_table(path, table_factory, budget)
			)

		except Exception as exc:
			item = _diagnostic_error('GAINTABLES/' + path.name, exc)
			item['path'] = item['source']
			item['calibration_kind'] = calibration_kind(path.name)

			errors.append(item)
			diagnostics['calibration_tables'].append(item)

	if len(table_paths) > MAX_TABLES:
		limitations.append('Some calibration tables were omitted by the table-count limit.')

	# Derive exact working-MS and expected-target identities from the
	# published metadata. Do not follow the original input MS symlink.
	ms_paths = sorted(
		path for path in results.glob('*.ms')
		if path.is_dir() and not path.is_symlink()
	)

	ms_paths.sort(key=lambda path: (path.name != working_name, path.name))

	found_names = {path.name for path in ms_paths}

	expected_names = {
		name for name in [working_name] + target_names
		if isinstance(name, str)
	}

	report['observation']['published_measurement_sets'] = sorted(found_names)
	report['observation']['missing_expected_measurement_sets'] = sorted(
		expected_names - found_names
	)

	# Retrieve working-MS spectral coordinates independently before
	# scanning the FLAG column, so an exhausted flagging budget
	# cannot hide the available frequency-selection measurements.
	if isinstance(working_name, str) and working_name in found_names:
		try:
			metadata = read_ms_metadata(
				results / working_name, table_factory, budget
			)

			report['observation']['working_ms_spectral_windows'] = [
				_spectral_metadata_summary(index, spectral)
				for index, spectral in sorted(metadata['spectral_windows'].items())
			]

			diagnostics['warning_frequency_overlap'] = warning_frequency_overlap(
				diagnostics['solver_diagnostics'],
				metadata,
				config
			)

		except Exception as exc:
			errors.append(_diagnostic_error('working_ms_spectral_metadata', exc))

	for path in ms_paths[:MAX_TABLES]:
		try:
			item, _ = measure_measurement_set(path, table_factory, budget)
			item['product_role'] = 'working_ms' if path.name == working_name else 'derived_ms'

			diagnostics['measurement_sets'].append(item)

		except Exception as exc:
			item = _diagnostic_error(path.name, exc)
			item['path'] = path.name

			errors.append(item)
			diagnostics['measurement_sets'].append(item)

	if len(ms_paths) > MAX_TABLES:
		limitations.append('Some Measurement Sets were omitted by the table-count limit.')

	if not ms_paths:
		limitations.append('No readable published Measurement Sets discovered.')

	logs = diagnostics['solver_diagnostics']

	if not logs.get('solver_intervals', {}).get('record_count'):
		limitations.append(
			'No supported expected/attempted/succeeded solver log records recognized.'
		)

	if not logs.get('bandpass_good_interval_record_count'):
		limitations.append(
			'No supported bandpass good-solution interval records recognized.'
		)

	if not logs.get('flux_density_record_count'):
		limitations.append(
			'No supported flux-density log records recognized.'
		)

	if logs.get('unmapped_warning_records'):
		limitations.append(
			'Some insufficient-antenna warnings could not be mapped to complete scientific coordinates.'
		)

	if not diagnostics['warning_frequency_overlap']:
		limitations.append(
			'No complete warning-frequency overlap measurement available.'
		)

	coverage = {
		'calibration_tables_discovered': len(table_paths),
		'calibration_tables_measured': sum(
			item['status'] in ('COMPLETE', 'PARTIAL')
			for item in diagnostics['calibration_tables']
		),
		'measurement_sets_discovered': len(ms_paths),
		'measurement_sets_measured': sum(
			item['status'] in ('COMPLETE', 'PARTIAL')
			for item in diagnostics['measurement_sets']
		),
		'time_budget_seconds': max_seconds,
		'elapsed_seconds': round(time.monotonic() - start, 3)
	}

	report['coverage'] = coverage

	incomplete = any(
		item['status'] != 'COMPLETE'
		for key in ('measurement_sets', 'calibration_tables')
		for item in diagnostics[key]
	)

	if (
		errors
		or incomplete
		or not config
		or not ms_paths
		or not table_paths
		or len(ms_paths) > MAX_TABLES
		or len(table_paths) > MAX_TABLES
		or diagnostics['solver_diagnostics'].get('status') != 'COMPLETE'
		or diagnostics['diagnostic_plots'].get('status') != 'COMPLETE'
		or report['observation']['missing_expected_measurement_sets']
		or not logs.get('solver_intervals', {}).get('record_count')
		or not logs.get('bandpass_good_interval_record_count')
		or not diagnostics['warning_frequency_overlap']		
	):
		report['status'] = 'PARTIAL'

	if not coverage['measurement_sets_measured'] and not coverage['calibration_tables_measured']:
		report['status'] = 'UNAVAILABLE'

	# The image build records the exact upstream OXKAT source revision.
	# Preserve that identity without exposing container filesystem paths.
	revision_file = Path('/opt/caesar/oxkat_commit.txt')

	if revision_file.is_file():
		revision = revision_file.read_text(encoding='utf-8').strip()

		if re.fullmatch(r'[0-9a-f]{40}', revision):
			report['producer']['upstream_revision'] = revision

	report['summary'] = build_scientific_summary(report)

	return json_safe(report)


def serialize_report(report):
	"""Serialize a strict bounded JSON report with explicit omission accounting.

	If detailed diagnostic records exceed the payload budget, preserve
	the primary scientific summary, observation and coverage metadata.
	"""
	def encode(document):
		"""Encode portable JSON without nonstandard NaN or Infinity values."""
		return (
			json.dumps(
				json_safe(document),
				sort_keys=True,
				separators=(',', ':'),
				ensure_ascii=True,
				allow_nan=False
			) + '\n'
		).encode('utf-8')

	payload = encode(report)

	if len(payload) <= MAX_REPORT_BYTES:
		return payload

	# Keep the important scientific quantities rather than truncate
	# raw JSON bytes or silently remove arbitrary nested records.
	reduced = dict(report)
	reduced['status'] = 'PARTIAL' if report['status'] == 'COMPLETE' else report['status']
	reduced['limitations'] = list(report['limitations']) + [
		'Detailed diagnostics omitted to satisfy the serialized report size limit.'
	]

	reduced['diagnostics'] = {
		'details_omitted': True,
		'original_report_size_bytes': len(payload),
		'omitted_sections': sorted(report['diagnostics'])
	}

	payload = encode(reduced)

	if len(payload) > MAX_REPORT_BYTES:
		# Do not publish an invalid or silently truncated report.
		raise QALimitError('Scientific QA summary exceeds report size limit')

	return payload


def write_report(report, destination):
	"""Publish a complete QA JSON document atomically."""
	destination = Path(destination)
	payload = serialize_report(report)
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


def main():
	"""Run 1GC scientific QA against an explicit published product directory."""
	parser = argparse.ArgumentParser()

	parser.add_argument('--results', required=True)
	parser.add_argument('--output', required=True)
	parser.add_argument('--max-seconds', type=int, default=DEFAULT_MAX_SECONDS)

	parser.add_argument(
		'--effective-config',
		action='store_true',
		help='Import the active run-local OXKAT configuration'
	)

	args = parser.parse_args()
	configuration = None

	if args.effective_config:
		from oxkat import config as configuration

	report = generate_report(
		args.results,
		configuration=configuration,
		max_seconds=args.max_seconds
	)

	size = write_report(report, args.output)

	print(
		'INFO: OXKAT scientific QA status=%s, bytes=%d' %
		(report['status'], size)
	)


if __name__ == '__main__':
	main()
		

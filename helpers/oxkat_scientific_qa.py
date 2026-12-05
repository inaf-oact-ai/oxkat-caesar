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
import sys
import tempfile
import time

import numpy as np


SCHEMA_VERSION = '1.0'
DIAGNOSTIC_VERSION = '1.1'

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

# Temporal measurements retain only bounded single-channel solution
# series. Large frequency-resolved bandpass cubes are not retained.
MAX_TEMPORAL_GROUPS = 4096
MAX_TEMPORAL_VALUES = 65536
MAX_TEMPORAL_EXAMPLES = 5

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

class TemporalCalibrationStats:
	"""Measure comparable single-channel calibration solution time series.

	A time series is identified by antenna, field, spectral window,
	observation, secondary antenna and parameter index.

	Adjacent differences are evaluated between successive available
	solutions, not necessarily consecutive expected solution intervals.
	"""

	def __init__(self, parameter_column):
		self.parameter_column = parameter_column
		self.series = defaultdict(list)
		self.value_count = 0
		self.limit_reached = False
		self.frequency_resolved_rows_omitted = 0
		self.invalid_coordinate_rows = 0
		self.missing_metadata = False
		self.error_count = 0
		
	def add(self, table, columns, start, count, values, valid):
		"""Collect one bounded batch of comparable valid solution values."""
		if values.shape[1] != 1:
			self.frequency_resolved_rows_omitted += count
			return

		required = {
			'TIME',
			'ANTENNA1',
			'FIELD_ID',
			'SPECTRAL_WINDOW_ID'
		}

		if not required.issubset(columns):
			self.missing_metadata = True
			return

		time_units = table.getcolkeywords('TIME').get('QuantumUnits')

		# Time differences are expressed in seconds only when the
		# actual table metadata declares seconds.
		if time_units is None or list(time_units) != ['s']:
			self.missing_metadata = True
			return

		if self.limit_reached:
			return

		times = read_column(table, 'TIME', start, count)
		antennas = read_column(table, 'ANTENNA1', start, count)
		fields = read_column(table, 'FIELD_ID', start, count)
		spws = read_column(table, 'SPECTRAL_WINDOW_ID', start, count)

		observations = (
			read_column(table, 'OBSERVATION_ID', start, count)
			if 'OBSERVATION_ID' in columns
			else np.full(count, -1, dtype=np.int64)
		)

		secondary_antennas = (
			read_column(table, 'ANTENNA2', start, count)
			if 'ANTENNA2' in columns
			else np.full(count, -1, dtype=np.int64)
		)

		metadata = (
			times, antennas, fields, spws,
			observations, secondary_antennas
		)

		if any(item.shape != (count,) for item in metadata):
			self.missing_metadata = True
			return

		for row in range(count):
			if not np.isfinite(times[row]):
				self.invalid_coordinate_rows += 1
				continue

			for parameter_index in np.flatnonzero(valid[row, 0, :]):
				key = (
					int(antennas[row]),
					int(fields[row]),
					int(spws[row]),
					int(observations[row]),
					int(secondary_antennas[row]),
					int(parameter_index)
				)

				if (
					self.value_count >= MAX_TEMPORAL_VALUES
					or (
						key not in self.series
						and len(self.series) >= MAX_TEMPORAL_GROUPS
					)
				):
					self.limit_reached = True
					return

				value = values[row, 0, parameter_index].item()

				self.series[key].append((float(times[row]), value))
				self.value_count += 1

	def result(self):
		"""Summarize within-series stability and bounded extreme examples."""
		group_results = []
		duplicate_time_groups = 0
		insufficient_groups = 0

		for key, samples in sorted(self.series.items()):
			ordered = sorted(samples, key=lambda item: item[0])

			times = np.asarray([item[0] for item in ordered], dtype=np.float64)
			values = np.asarray([item[1] for item in ordered])

			# Multiple solutions at the same coordinate and timestamp
			# require further scientific disambiguation.
			if np.unique(times).size != times.size:
				duplicate_time_groups += 1
				continue

			if times.size < 2:
				insufficient_groups += 1
				continue

			antenna, field, spw, observation, antenna2, parameter = key

			record = {
				'antenna_id': antenna,
				'field_id': field,
				'spw_id': spw,
				'observation_id': observation if observation >= 0 else None,
				'secondary_antenna_id': antenna2 if antenna2 >= 0 else None,
				'parameter_index': parameter,
				'valid_time_samples': int(times.size),
				'time_span_seconds': float(times[-1] - times[0]),
				'max_available_solution_gap_seconds': float(np.max(np.diff(times)))
			}

			if self.parameter_column == 'CPARAM':
				amplitude = np.abs(values)

				phase = CircularStats()
				phase.add(np.angle(values[amplitude > 0]))

				# Phase differences are defined only when both
				# adjacent available complex solutions are nonzero.
				phase_valid = (amplitude[1:] > 0) & (amplitude[:-1] > 0)

				phase_steps = np.degrees(
					np.angle(values[1:][phase_valid])
					- np.angle(values[:-1][phase_valid])
				)

				phase_steps = np.abs((phase_steps + 180.0) % 360.0 - 180.0)

				record.update({
					'amplitude_stddev': float(np.std(amplitude)),
					'max_adjacent_amplitude_change': float(np.max(np.abs(np.diff(amplitude)))),
					'phase_circular_stddev_deg': phase.result()['circular_stddev_deg'],
					'max_adjacent_phase_change_deg': (
						float(np.max(phase_steps)) if phase_steps.size else None
					),
					'valid_phase_step_count': int(phase_steps.size)
				})

			else:
				record.update({
					'parameter_stddev': float(np.std(values)),
					'max_adjacent_parameter_change': float(np.max(np.abs(np.diff(values))))
				})

			group_results.append(record)

		if self.parameter_column == 'CPARAM':
			metric_names = (
				'amplitude_stddev',
				'max_adjacent_amplitude_change',
				'phase_circular_stddev_deg',
				'max_adjacent_phase_change_deg'
			)

		else:
			metric_names = (
				'parameter_stddev',
				'max_adjacent_parameter_change'
			)

		metrics = {}
		examples = {}

		for name in metric_names:
			stats = RunningStats()

			available = [
				record for record in group_results
				if record.get(name) is not None
				and math.isfinite(record[name])
			]

			stats.add([record[name] for record in available])
			metrics[name] = stats.result()

			# Preserve a bounded number of groups with the largest
			# observed changes for each distinct scientific metric.
			ordered = sorted(
				available,
				key=lambda record: record[name],
				reverse=True
			)

			examples[name] = ordered[:MAX_TEMPORAL_EXAMPLES]

		if not self.series:
			status = 'UNAVAILABLE'

		elif (
			self.limit_reached
			or self.missing_metadata
			or self.invalid_coordinate_rows
			or self.frequency_resolved_rows_omitted
			or duplicate_time_groups
			or self.error_count			
		):
			status = 'PARTIAL'

		elif not group_results:
			status = 'INSUFFICIENT_TIME_SAMPLES'

		else:
			status = 'COMPLETE'

		return {
			'status': status,
			'method': 'Comparable single-parameter-channel solution series',
			'stored_valid_time_samples': self.value_count,
			'series_count': len(self.series),
			'series_with_comparable_time_samples': len(group_results),
			'series_with_insufficient_time_samples': insufficient_groups,
			'series_with_duplicate_times_omitted': duplicate_time_groups,
			'frequency_resolved_rows_omitted': self.frequency_resolved_rows_omitted,
			'invalid_coordinate_rows': self.invalid_coordinate_rows,
			'missing_coordinate_metadata': self.missing_metadata,
			'diagnostic_error_count': self.error_count,			
			'resource_limit_reached': self.limit_reached,
			'metrics': metrics,
			'largest_observed_changes': examples
		}
		
def calibration_table_metadata(table, parameter_column):
	"""Read scientific table declarations without exposing internal paths.

	Declared units are retained as provided. Missing parameter units
	are not silently reconstructed from the calibration filename.
	"""
	metadata = {
		'parameter_column': parameter_column,
		'parameter_units': _parameter_units(table, parameter_column),
		'parameter_units_source': 'UNAVAILABLE',
		'parameter_axis_order': ['parameter_channel', 'parameter_index']
	}

	if metadata['parameter_units'] is not None:
		metadata['parameter_units_source'] = 'COLUMN_METADATA'

	# Some synthetic or older table implementations do not expose
	# all table metadata methods.
	if hasattr(table, 'info'):
		info = table.info()

		metadata['table_type'] = info.get('type')
		metadata['table_subtype'] = info.get('subType')

	if hasattr(table, 'keywordnames') and hasattr(table, 'getkeyword'):
		keywords = set(table.keywordnames())

		for key, output_name in (
			('VisCal', 'viscal'),
			('ParType', 'parameter_type'),
			('PolBasis', 'polarization_basis'),
			('CASA_Version', 'casa_version')
		):
			if key in keywords:
				metadata[output_name] = json_safe(table.getkeyword(key))

	columns = set(table.colnames())

	if 'TIME' in columns:
		keywords = table.getcolkeywords('TIME')
		measinfo = keywords.get('MEASINFO', {})

		metadata['time_coordinates'] = {
			'units': json_safe(keywords.get('QuantumUnits')),
			'reference': measinfo.get('Ref'),
			'measure_type': measinfo.get('type')
		}

	if 'INTERVAL' in columns:
		metadata['interval_units'] = _parameter_units(table, 'INTERVAL')

	return metadata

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

	# SNR is a solver-populated column, not necessarily an independently
	# measured physical signal-to-noise ratio for every calibration type.
	snr_counts = Counter()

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
		
		temporal = TemporalCalibrationStats(column)		

		result['table_metadata'] = calibration_table_metadata(table, column)
		result['parameter_column'] = column
		result['parameter_units'] = result['table_metadata']['parameter_units']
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
							amplitudes = np.abs(good)
							parameters.add(amplitudes)

							# A finite zero-amplitude complex parameter
							# has no physically defined phase.
							phases.add(np.angle(good[amplitudes > 0]))
						else:
							parameters.add(good)

						if 'SNR' in columns:
							snr = read_column(selected, 'SNR', group_processed, count)

							if snr.shape != values.shape:
								raise ValueError('Unexpected calibration SNR array shape')

							stored_snr = snr[valid]
							finite_snr = np.isfinite(stored_snr)

							snr_counts['associated_valid_parameters'] += int(stored_snr.size)
							snr_counts['positive'] += int(np.count_nonzero(finite_snr & (stored_snr > 0)))
							snr_counts['zero'] += int(np.count_nonzero(finite_snr & (stored_snr == 0)))
							snr_counts['negative'] += int(np.count_nonzero(finite_snr & (stored_snr < 0)))
							snr_counts['nonfinite'] += int(np.count_nonzero(~finite_snr))

							snr_stats.add(stored_snr)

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
						
						# Reuse parameter and validity arrays that have
						# already been read by the core QA measurements.
						try:
							temporal.add(
								selected,
								columns,
								group_processed - count,
								count,
								values,
								valid
							)

						except Exception:
							# Preserve successful core calibration
							# measurements if optional temporal metadata
							# cannot be interpreted.
							temporal.error_count += 1					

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

		associated = snr_counts['associated_valid_parameters']
		positive = snr_counts['positive']
		zero = snr_counts['zero']

		if not associated:
			status = 'NO_ASSOCIATED_VALID_PARAMETERS'

		elif zero == associated:
			status = 'ALL_ZERO_STORED_VALUES'

		elif positive == associated:
			status = 'ALL_POSITIVE_FINITE_VALUES'

		elif positive:
			status = 'MIXED_STORED_VALUES'

		else:
			status = 'NO_POSITIVE_FINITE_VALUES'

		result['snr']['availability_status'] = status

		result['snr']['value_counts'] = {
			'name': 'Stored SNR values associated with valid calibration parameters',
			'associated_valid_parameters': associated,
			'positive': positive,
			'zero': zero,
			'negative': snr_counts['negative'],
			'nonfinite': snr_counts['nonfinite']
		}

		result['snr']['interpretation'] = (
			'Stored solver metadata; zero values alone do not establish failed calibration'
		)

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

	result['temporal_stability'] = temporal.result()

	# Temporal diagnostics cannot claim complete table coverage when
	# the parent calibration measurement was itself interrupted.
	if (
		processed != result['rows_total']
		and result['temporal_stability']['status'] == 'COMPLETE'
	):
		result['temporal_stability']['status'] = 'PARTIAL'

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

def frequency_selection_mask(frequencies, spw_id, expressions, channel_widths=None):
	"""Evaluate supported CASA frequency selections geometrically.

	Without channel_widths, evaluate channel centers.

	With channel_widths, evaluate intersection between the selected
	frequency interval and the finite channel extent.

	Neither mode reproduces the complete CASA selection engine.
	"""
	frequencies = np.asarray(frequencies, dtype=np.float64)

	mask = np.zeros(frequencies.shape, dtype=bool)
	unsupported = []

	if channel_widths is not None:
		widths = np.abs(np.asarray(channel_widths, dtype=np.float64))

		if widths.shape != frequencies.shape:
			raise ValueError('Frequency and channel-width shapes differ')

		lower_edges = frequencies - widths / 2.0
		upper_edges = frequencies + widths / 2.0

	else:
		lower_edges = upper_edges = frequencies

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

		if not math.isfinite(low) or not math.isfinite(high):
			unsupported.append(expression)
			continue

		if high < low:
			low, high = high, low

		# A point selection can intersect a finite channel even when
		# it does not coincide exactly with the channel center.
		mask |= (upper_edges >= low) & (lower_edges <= high)

	return mask, unsupported


def warning_frequency_overlap(logs, metadata, configuration):
	"""Associate complete warning contexts with actual MS spectral coordinates.

	Persistence is evaluated across observed warning contexts for
	each field and spectral window, not across all attempted solves.

	Baseline-dependent frequency selections remain conditional.
	"""
	if logs.get('status') != 'COMPLETE':
		return []

	if logs.get('unmapped_warning_records', 0):
		return []

	context_records = logs.get('warning_contexts', [])

	if logs.get('warning_context_count', 0) != len(context_records):
		return []

	required_settings = ('CAL_1GC_BAD_FREQS', 'CAL_1GC_BL_FREQS')

	if any(name not in configuration for name in required_settings):
		return []

	groups = defaultdict(list)
	invalid_coordinates = defaultdict(int)

	for context in context_records:
		key = (context['field_id'], context['spw_id'])
		spectral = metadata['spectral_windows'].get(context['spw_id'])

		if spectral is None:
			# An incomplete coordinate mapping invalidates the complete
			# warning-frequency comparison.
			return []

		nchan = int(spectral['frequencies_hz'].size)
		channels = set()

		for first, last in context['channel_ranges']:
			start = max(0, first)
			stop = min(nchan, last + 1)

			original_count = max(0, last - first + 1)
			retained_count = max(0, stop - start)

			invalid_coordinates[key] += original_count - retained_count

			if start < stop:
				channels.update(range(start, stop))

		groups[key].append(channels)

	results = []

	for (field_id, spw_id), contexts in sorted(groups.items()):
		spectral = metadata['spectral_windows'][spw_id]

		frequencies = spectral['frequencies_hz']
		widths = spectral['widths_hz']
		nchan = int(frequencies.size)

		affected = set.union(*contexts)
		persistent = set.intersection(*contexts)

		unconditional, unsupported_bad = frequency_selection_mask(
			frequencies,
			spw_id,
			configuration['CAL_1GC_BAD_FREQS']
		)

		conditional, unsupported_conditional = frequency_selection_mask(
			frequencies,
			spw_id,
			configuration['CAL_1GC_BL_FREQS']
		)

		unconditional_width, _ = frequency_selection_mask(
			frequencies,
			spw_id,
			configuration['CAL_1GC_BAD_FREQS'],
			channel_widths=widths
		)

		conditional_width, _ = frequency_selection_mask(
			frequencies,
			spw_id,
			configuration['CAL_1GC_BL_FREQS'],
			channel_widths=widths
		)

		unconditional_indices = set(np.flatnonzero(unconditional))
		conditional_indices = set(np.flatnonzero(conditional))

		overlap_bad = persistent & unconditional_indices

		overlap_conditional_only = (
			persistent & conditional_indices
		) - unconditional_indices

		overlap = overlap_bad | overlap_conditional_only

		width_overlap_bad = persistent & set(np.flatnonzero(unconditional_width))

		width_overlap_conditional_only = (
			persistent & set(np.flatnonzero(conditional_width))
		) - width_overlap_bad

		width_overlap = width_overlap_bad | width_overlap_conditional_only

		selection_complete = (
			not unsupported_bad
			and not unsupported_conditional
			and not invalid_coordinates[(field_id, spw_id)]
		)

		results.append({
			'field_id': field_id,
			'spw_id': spw_id,
			'warning_context_count': len(contexts),
			'channel_count': nchan,
			'channels_mentioned_in_any_context': len(affected),
			'persistent_warning_channel_count': len(persistent),
			'persistent_warning_channel_ranges': channel_ranges(persistent),
			'invalid_channel_coordinate_count': invalid_coordinates[(field_id, spw_id)],
			'selection_coverage_complete': selection_complete,
			'configured_unconditional_channel_center_count': len(unconditional_indices),
			'overlap_unconditional_channel_centers': len(overlap_bad),
			'overlap_conditional_only_channel_centers': len(overlap_conditional_only),
			'outside_supported_selections': len(persistent - overlap),
			'overlap_fraction_of_mapped_persistent_channels': fraction(
				len(overlap), len(persistent)
			),
			'finite_channel_width_overlap': {
				'unconditional': len(width_overlap_bad),
				'conditional_only': len(width_overlap_conditional_only),
				'total': len(width_overlap),
				'fraction': fraction(len(width_overlap), len(persistent))
			},
			'unsupported_unconditional_selections': unsupported_bad,
			'unsupported_conditional_selections': unsupported_conditional,
			'conditional_uvrange': configuration.get('CAL_1GC_BL_FLAG_UVRANGE'),
			'method': (
				'Approximate channel-center and finite-channel-width '
				'overlap; not exact CASA selection'
			)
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

# CASA fluxscale reports flux densities in Jy and their associated
# statistical uncertainties, even when the log omits the Jy suffix.
_NUMBER_PATTERN = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'

_FLUX_PATTERN = re.compile(
	r'\bFlux density for\s+(?P<field>.+?)\s+in\s+SpW\s*=\s*(?P<spw>\d+)'
	r'\s*\(\s*freq\s*=\s*(?P<frequency>' + _NUMBER_PATTERN + r')\s*Hz\s*\)'
	r'\s*is:\s*(?P<flux>' + _NUMBER_PATTERN + r')'
	r'\s*\+/-\s*(?P<error>' + _NUMBER_PATTERN + r')'
	r'\s*(?:Jy\s*)?'
	r'\(\s*SNR\s*=\s*(?P<snr>' + _NUMBER_PATTERN + r')'
	r'\s*,\s*N\s*=\s*(?P<count>\d+)\s*\)',
	re.IGNORECASE
)

_LEAP_PATTERN = re.compile(
	r'leap[\s-]+second.*?(?:out[\s-]+of[\s-]+date|outdated|expired|not[\s-]+up[\s-]+to[\s-]+date)',
	re.IGNORECASE
)

# CASA task boundaries are used to associate scientific diagnostics
# with the actual operation, including repeated solves of one table.
_TASK_BEGIN_PATTERN = re.compile(
	r'Begin Task:\s*([A-Za-z0-9_]+)',
	re.IGNORECASE
)

_TASK_END_PATTERN = re.compile(
	r'End Task:\s*([A-Za-z0-9_]+)',
	re.IGNORECASE
)

_CASA_TIMESTAMP_PATTERN = re.compile(
	r'^\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2}:\d{2}(?:\.\d+)?'
)

_SOLVER_HEADER_PATTERN = re.compile(
	r'Calibration solve statistics per spw:.*?expected\s*/\s*attempted\s*/\s*succeeded',
	re.IGNORECASE
)

_SOLVER_SPW_PATTERN = re.compile(
	r'\bSpw\s+(?P<spw>\d+)\s*:\s*'
	r'(?P<expected>\d+)\s*/\s*(?P<attempted>\d+)\s*/\s*(?P<succeeded>\d+)\b',
	re.IGNORECASE
)

_GOOD_JONES_PATTERN = re.compile(
	r'Found good\s+(?P<jones>[A-Za-z0-9]+)\s+Jones solutions in\s+'
	r'(?P<intervals>\d+)\s+solution intervals?',
	re.IGNORECASE
)

_TABLE_WRITE_PATTERN = re.compile(
	r'Writing solutions to table:\s*(?P<path>.+?)\s*$',
	re.IGNORECASE
)

_TASK_ARGUMENT_PATTERN = re.compile(
	r'\b(?P<name>caltable|fluxtable|field|spw|reference)\s*=\s*'
	r'(?:"(?P<double>[^"]*)"|\'(?P<single>[^\']*)\')'
)

_RECOGNIZED_CASA_TASKS = {'gaincal', 'bandpass', 'fluxscale'}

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


class CasaLogRecordParser:
	"""Reconstruct scientific records from CASA and OXKAT execution logs.

	Parser state belongs to one source file only. It must never cross
	file boundaries.

	Task associations are derived from explicit CASA task boundaries
	and arguments. Scientific coordinates are attached to multiline
	warnings before mirrored-log deduplication.
	"""

	def __init__(self):
		self.task = None
		self.pending_warning = None
		self.pending_solver_header = False
		self.solver_header_rows = 0
		self.issues = Counter()

	def _task_context(self):
		"""Return a detached snapshot of the current scientific operation."""
		return dict(self.task) if self.task is not None else {}

	def _record(self, kind, text, details=None):
		"""Create one normalized logical diagnostic record."""
		payload = self._task_context()

		if details:
			payload.update(details)

		return kind, text, payload

	def _coordinates(self, text):
		"""Extract complete scientific warning coordinates when available."""
		coordinates = {}

		for name, pattern in _COORDINATE_PATTERNS.items():
			match = pattern.search(text)

			if match:
				coordinates[name] = (
					match.group(0) if name == 'data_time'
					else int(match.group(1))
				)

		return coordinates

	def _warning_record(self, text):
		"""Produce a warning with its actual coordinate context."""
		coordinates = self._coordinates(text)

		# Coordinate-complete warning records can be mirrored into logs
		# that do not contain the same task boundary information.
		# Do not invent an exact operation association or let an absent
		# association prevent warning deduplication.
		return (
			'insufficient_unflagged_antennas',
			text,
			{'coordinates': coordinates}
		)

	def _close_solver_header(self):
		"""Account for a solver statistics header without numerical rows."""
		if self.pending_solver_header and not self.solver_header_rows:
			self.issues['solver_headers_without_rows'] += 1

		self.pending_solver_header = False
		self.solver_header_rows = 0

	def _close_task(self, completed, text):
		"""Close a recognized task without assuming scientific success."""
		if self.task is None:
			return None

		self._close_solver_header()

		kind = 'task_completion' if completed else 'task_incomplete'

		record = self._record(
			kind,
			text,
			{'task_end_observed': completed}
		)

		if not completed:
			self.issues['incomplete_tasks'] += 1

		self.task = None

		return record

	def feed(self, text):
		"""Consume one normalized physical line and emit logical records."""
		output = []

		# Complete the pending warning only with an immediate coordinate
		# continuation. Do not attach coordinates from unrelated tasks.
		if self.pending_warning is not None:
			coordinates = self._coordinates(text)

			is_continuation = (
				set(coordinates) == set(_COORDINATE_PATTERNS)
				and re.search(r'\(\s*time\s*=', text, re.IGNORECASE)
				and not _WARNING_PATTERN.search(text)
			)

			if is_continuation:
				combined = self.pending_warning + ' ' + text
				output.append(self._warning_record(combined))
				self.pending_warning = None

				return output

			output.append(self._warning_record(self.pending_warning))
			self.pending_warning = None

		# The beginning of any CASA task invalidates the previous task
		# context, including a task whose end marker was absent.
		begin = _TASK_BEGIN_PATTERN.search(text)

		if begin:
			previous = self._close_task(False, 'Missing task end before new task')

			if previous is not None:
				output.append(previous)

			name = begin.group(1).lower()

			if name in _RECOGNIZED_CASA_TASKS:
				timestamp = _CASA_TIMESTAMP_PATTERN.match(text)

				self.task = {
					'task': name,
					'task_started_at': timestamp.group(0) if timestamp else None
				}

			return output

		end = _TASK_END_PATTERN.search(text)

		if end:
			if self.task is not None:
				completed = end.group(1).lower() == self.task['task']

				record = self._close_task(completed, text)

				if record is not None:
					output.append(record)

			return output

		# Capture portable table and field identities from the actual
		# task invocation, not from assumptions about execution order.
		is_task_invocation = (
			self.task is not None
			and (
				re.search(
					r'\b' + re.escape(self.task['task']) + r'\s*\(',
					text
				)
				or re.search(
					r'\b' + re.escape(self.task['task']) + r'::::\+',
					text
				)
			)
		)

		if is_task_invocation:
			for match in _TASK_ARGUMENT_PATTERN.finditer(text):
				name = match.group('name')
				value = match.group('double')

				if value is None:
					value = match.group('single')

				if name in ('caltable', 'fluxtable'):
					value = Path(value).name

				self.task[name] = value

		# CASA writes a statistics header followed by one or more
		# spectral-window rows. Parse those rows in the current task.
		if _SOLVER_HEADER_PATTERN.search(text):
			self._close_solver_header()
			self.pending_solver_header = True

			return output

		if self.pending_solver_header:
			match = _SOLVER_SPW_PATTERN.search(text)

			if match:
				expected = int(match.group('expected'))
				attempted = int(match.group('attempted'))
				succeeded = int(match.group('succeeded'))

				output.append(self._record(
					'solver_intervals',
					text,
					{
						'spw_id': int(match.group('spw')),
						'expected': expected,
						'attempted': attempted,
						'succeeded': succeeded,
						'counts_consistent': 0 <= succeeded <= attempted <= expected
					}
				))

				self.solver_header_rows += 1

				return output

			# A non-statistics line terminates the current block.
			self._close_solver_header()

		# Support both complete single-line warnings and the actual
		# two-line warning format used by the deployed CASA version.
		if _WARNING_PATTERN.search(text):
			coordinates = self._coordinates(text)

			if set(coordinates) == set(_COORDINATE_PATTERNS):
				output.append(self._warning_record(text))

			else:
				self.pending_warning = text

			return output

		match = _INTERVAL_PATTERN.search(text)

		if match:
			output.append(self._record(
				'expected_solution_intervals',
				text,
				{'intervals': int(match.group(1))}
			))

			return output

		match = _GOOD_JONES_PATTERN.search(text)

		if match:
			jones = match.group('jones').upper()

			kind = (
				'bandpass_good_intervals'
				if jones == 'B' else 'gain_delay_good_intervals'
			)

			output.append(self._record(
				kind,
				text,
				{
					'jones_type': jones,
					'good_intervals': int(match.group('intervals'))
				}
			))

			return output

		match = _TABLE_WRITE_PATTERN.search(text)

		if match:
			output.append(self._record(
				'calibration_table_write',
				text,
				{'written_table': Path(match.group('path')).name}
			))

			return output

		match = _FLUX_PATTERN.search(text)

		if match:
			values = {
				'calibrator': match.group('field').strip(),
				'spw_id': int(match.group('spw')),
				'frequency_hz': float(match.group('frequency')),
				'flux_density_jy': float(match.group('flux')),
				'reported_uncertainty_jy': float(match.group('error')),
				'reported_snr': float(match.group('snr')),
				'reported_sample_count': int(match.group('count'))
			}

			values['numerically_consistent'] = (
				all(math.isfinite(values[name]) for name in (
					'frequency_hz',
					'flux_density_jy',
					'reported_uncertainty_jy',
					'reported_snr'
				))
				and values['frequency_hz'] > 0
				and values['reported_uncertainty_jy'] >= 0
				and values['reported_sample_count'] >= 0
			)

			output.append(self._record('flux_density', text, values))

			return output

		# Preserve support for the simpler single-line scientific
		# formats recognized by the original implementation.
		kind = classify_log_record(text)

		if kind == 'solver_intervals':
			match = (
				_SOLVER_TRIPLE_PATTERN.search(text)
				or _SOLVER_SLASH_PATTERN.search(text)
			)

			expected, attempted, succeeded = map(int, match.groups())

			output.append(self._record(
				kind,
				text,
				{
					'expected': expected,
					'attempted': attempted,
					'succeeded': succeeded,
					'counts_consistent': 0 <= succeeded <= attempted <= expected
				}
			))

		elif kind == 'reported_flagging_percentage':
			percentage = float(_FLAG_PERCENT_PATTERN.search(text).group(1))

			output.append(self._record(
				kind,
				text,
				{'reported_percentage': percentage}
			))

		elif kind == 'leap_second_warning':
			output.append(self._record(
				kind,
				text,
				{
					'severity': 'SEVERE' if re.search(r'\bSEVERE\b', text) else None,
					'demonstrated_scientific_impact': None
				}
			))

		elif kind == 'bandpass_interpolation':
			output.append(self._record(kind, text))

		return output

	def finish(self):
		"""Flush incomplete logical records at the end of one source file."""
		output = []

		if self.pending_warning is not None:
			output.append(self._warning_record(self.pending_warning))
			self.pending_warning = None

		self._close_solver_header()

		record = self._close_task(False, 'End of log before task end')

		if record is not None:
			output.append(record)

		return output

def scan_scientific_logs(results, budget):
	"""Collect bounded, task-aware scientific diagnostics from execution logs.

	Deduplication uses complete logical records and their scientific
	context. Identical mirrored records retain their maximum within-file
	multiplicity rather than being counted once per source file.

	Log-reading coverage and scientific parser coverage are reported
	separately.
	"""
	results = Path(results)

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
	parser_issues = Counter()

	inspected_bytes = 0
	status = 'COMPLETE' if paths else 'UNAVAILABLE'

	def add_record(record, source):
		"""Retain one normalized logical record under the shared limit."""
		kind, text, details = record

		context = json.dumps(
			json_safe(details),
			sort_keys=True,
			separators=(',', ':'),
			allow_nan=False
		)

		key = (kind, text, context)

		if key not in records and len(records) >= MAX_LOG_RECORDS:
			raise QALimitError('Scientific log record budget exhausted')

		records[key][source] += 1
		raw_counts[kind] += 1

	try:
		for path in paths[:MAX_LOG_FILES]:
			budget.check()

			size = path.stat().st_size
			consumed = 0
			parser = CasaLogRecordParser()

			try:
				with path.open('rb') as stream:
					while consumed < size:
						budget.check()

						remaining = MAX_LOG_BYTES - inspected_bytes

						if remaining <= 0:
							raise QALimitError('Scientific log byte budget exhausted')

						line = stream.readline(
							min(MAX_LOG_LINE_BYTES + 1, remaining)
						)

						if not line:
							break

						consumed += len(line)
						inspected_bytes += len(line)

						if len(line) > MAX_LOG_LINE_BYTES:
							raise QALimitError('Scientific log line exceeds limit')

						if not line.endswith(b'\n') and consumed < size:
							raise QALimitError('Incomplete bounded scientific log record')

						text = normalize_log_record(
							line.decode('utf-8', errors='replace')
						)

						for record in parser.feed(text):
							add_record(record, path.name)

				for record in parser.finish():
					add_record(record, path.name)

			finally:
				parser_issues.update(parser.issues)

				file_coverage.append({
					'path': path.name,
					'size_bytes': size,
					'bytes_inspected': consumed
				})

	except QALimitError:
		status = 'PARTIAL'

	if len(paths) > MAX_LOG_FILES:
		status = 'PARTIAL'

	deduplicated_counts = Counter()
	by_kind = defaultdict(list)

	warning_contexts = defaultdict(set)
	unmapped_warning_records = 0

	for (kind, text, context), sources in sorted(records.items()):
		multiplicity = max(sources.values())
		details = json.loads(context)

		deduplicated_counts[kind] += multiplicity

		record = {
			'occurrences': multiplicity,
			'sources': sorted(sources),
			'excerpt': _portable_log_excerpt(text),
			**details
		}

		if kind == 'insufficient_unflagged_antennas':
			coordinates = details.get('coordinates', {})

			if set(coordinates) != set(_COORDINATE_PATTERNS):
				unmapped_warning_records += multiplicity
				continue

			key = (
				coordinates['field_id'],
				coordinates['spw_id'],
				coordinates['data_time']
			)

			warning_contexts[key].add(coordinates['channel'])

		elif kind == 'reported_flagging_percentage':
			percentage = record.get('reported_percentage')

			if percentage is not None and not 0 <= percentage <= 100:
				by_kind['anomalous_flagging_percentages'].append(record)

		else:
			by_kind[kind].append(record)

	context_records = []

	for (field_id, spw_id, data_time), channels in sorted(warning_contexts.items()):
		context_records.append({
			'field_id': field_id,
			'spw_id': spw_id,
			'data_time': data_time,
			'channel_count': len(channels),
			'channel_ranges': channel_ranges(channels)
		})

	solver_records = by_kind['solver_intervals']

	# Aggregate repeated operations by their actual calibration table.
	# Counts from distinct operations on one table remain included.
	table_totals = defaultdict(lambda: {
		'expected': 0,
		'attempted': 0,
		'succeeded': 0,
		'reported_spw_record_count': 0
	})

	for record in solver_records:
		table_name = record.get('caltable')

		if not table_name:
			continue

		summary = table_totals[table_name]
		multiplicity = record['occurrences']

		for key in ('expected', 'attempted', 'succeeded'):
			summary[key] += record[key] * multiplicity

		summary['reported_spw_record_count'] += multiplicity

	solver_summary = {
		'unit': 'reported solution intervals',
		'record_count': len(solver_records),
		'reported_record_occurrences': sum(
			record['occurrences'] for record in solver_records
		),
		'inconsistent_record_count': sum(
			not record['counts_consistent'] for record in solver_records
		),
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
		),
		'by_table': [
			{
				'table': table_name,
				'calibration_kind': calibration_kind(table_name),
				**summary
			}
			for table_name, summary in sorted(table_totals.items())
		],
		'unassociated_record_count': sum(
			not record.get('caltable') for record in solver_records
		),
		'records': solver_records[:MAX_DETAIL_GROUPS]
	}

	# Keep bandpass interval statistics separate from the per-SPW
	# expected/attempted/succeeded gaincal statistics.
	bandpass_expected = [
		record for record in by_kind['expected_solution_intervals']
		if record.get('task') == 'bandpass'
	]

	bandpass_good = by_kind['bandpass_good_intervals']

	bandpass_summary = {
		'unit': 'reported solution intervals',
		'expected_record_count': len(bandpass_expected),
		'good_record_count': len(bandpass_good),
		'expected_sum': (
			sum(record['intervals'] * record['occurrences'] for record in bandpass_expected)
			if bandpass_expected else None
		),
		'good_sum': (
			sum(record['good_intervals'] * record['occurrences'] for record in bandpass_good)
			if bandpass_good else None
		),
		'expected_records': bandpass_expected[:MAX_DETAIL_GROUPS],
		'good_records': bandpass_good[:MAX_DETAIL_GROUPS]
	}

	# Structured flux-density measurements are retained alongside task
	# completion and table-write evidence. The reported uncertainty is
	# not interpreted as the total absolute flux-scale uncertainty.
	flux_records = by_kind['flux_density']

	result = {
		'status': status,
		'log_file_count': len(paths),
		'log_files': file_coverage,
		'inspected_bytes': inspected_bytes,
		'raw_record_counts': dict(raw_counts),
		'deduplicated_record_counts': dict(deduplicated_counts),
		'deduplication_method': (
			'Maximum identical logical record and scientific-context '
			'multiplicity across inspected files'
		),
		'parser_issues': dict(parser_issues),
		'solver_intervals': solver_summary,
		'bandpass_intervals': bandpass_summary,
		'expected_solution_intervals': by_kind['expected_solution_intervals'][:MAX_DETAIL_GROUPS],
		'expected_solution_interval_record_count': len(by_kind['expected_solution_intervals']),
		'bandpass_good_intervals': bandpass_good[:MAX_DETAIL_GROUPS],
		'bandpass_good_interval_record_count': len(bandpass_good),
		'gain_delay_good_intervals': by_kind['gain_delay_good_intervals'][:MAX_DETAIL_GROUPS],
		'warning_contexts': context_records[:MAX_DETAIL_GROUPS],
		'warning_context_count': len(context_records),
		'unmapped_warning_records': unmapped_warning_records,
		'anomalous_flagging_percentages': by_kind['anomalous_flagging_percentages'][:MAX_DETAIL_GROUPS],
		'anomalous_flagging_percentage_record_count': len(by_kind['anomalous_flagging_percentages']),
		'flux_density_records': flux_records[:MAX_DETAIL_GROUPS],
		'flux_density_record_count': len(flux_records),
		'environmental_warnings': by_kind['leap_second_warning'][:MAX_DETAIL_GROUPS],
		'environmental_warning_record_count': len(by_kind['leap_second_warning']),
		'task_completions': by_kind['task_completion'][:MAX_DETAIL_GROUPS],
		'task_completion_record_count': len(by_kind['task_completion']),
		'incomplete_tasks': by_kind['task_incomplete'][:MAX_DETAIL_GROUPS],
		'incomplete_task_record_count': len(by_kind['task_incomplete']),
		'calibration_table_writes': by_kind['calibration_table_write'][:MAX_DETAIL_GROUPS],
		'calibration_table_write_record_count': len(by_kind['calibration_table_write'])
	}

	return result
	
	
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
				'snr': item.get('snr'),
				'table_metadata': item.get('table_metadata'),
				'temporal_stability': {
					key: value
					for key, value in item.get('temporal_stability', {}).items()
					if key != 'largest_observed_changes'
				}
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
			'bandpass_intervals': {
				key: value
				for key, value in logs.get('bandpass_intervals', {}).items()
				if key not in ('expected_records', 'good_records')
			},
			'parser_issues': logs.get('parser_issues'),
			'flux_density_record_count': logs.get('flux_density_record_count'),
			'flux_density_measurements': [
				{
					key: value for key, value in record.items()
					if key != 'excerpt'
				}
				for record in logs.get('flux_density_records', [])[:32]
			],
			'environmental_warning_record_count': logs.get('environmental_warning_record_count'),
			'task_completion_record_count': logs.get('task_completion_record_count'),
			'incomplete_task_record_count': logs.get('incomplete_task_record_count'),			
			'warning_context_count': logs.get('warning_context_count'),
			'unmapped_warning_records': logs.get('unmapped_warning_records'),
			'warning_frequency_overlap': report['diagnostics']['warning_frequency_overlap'],
			'anomalous_flagging_percentage_record_count': logs.get(
				'anomalous_flagging_percentage_record_count'
			)
		},
		'configuration_available': bool(report.get('configuration')),
		'working_ms_spectral_windows': report.get(
			'observation', {}
		).get('working_ms_spectral_windows', []),		
		'diagnostic_plot_counts': plots.get('counts_by_directory_and_format', {}),
		'visual_contents_inspected': False
	}


def generate_report(results, configuration=None, table_factory=None,
		max_seconds=DEFAULT_MAX_SECONDS, logs_only=False):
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
	
	diagnostic_timings = {}

	def progress(message):
		"""Emit lightweight operational progress outside the JSON document."""
		print('INFO: Scientific QA: ' + message, file=sys.stderr, flush=True)	

	limitations = [
		'Stored valid calibration parameters are not necessarily directly solved parameters.',
		'Calibration validity fractions use stored elements, not all theoretically expected solutions.',
		'Visibility flagging statistics are separate for each MS; products must not be summed.',
		'Partial table measurements are not representative random samples.',
		'Frequency-selection overlap is approximate and does not apply baseline constraints.',
		'Log deduplication estimates mirrored records, not globally unique scientific events.',
		'Diagnostic images are inventoried but not visually assessed.',
		'Visibility DATA and CORRECTED_DATA amplitude statistics are not measured.',
		'Reported fluxscale uncertainties do not include all possible absolute flux-scale systematic uncertainties.',
		'Temporal diagnostics compare successive available single-channel solutions, not all expected solution intervals.',
		'Frequency-resolved bandpass temporal stability is not measured by the single-channel temporal diagnostic.'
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
		'measurement_mode': 'LOGS_ONLY' if logs_only else 'FULL',		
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
	progress('Inspecting scientific execution logs')
	section_start = time.monotonic()

	try:
		diagnostics['solver_diagnostics'] = scan_scientific_logs(results, budget)

	except Exception as exc:
		errors.append(_diagnostic_error('execution_logs', exc))
		diagnostics['solver_diagnostics'] = {'status': 'UNAVAILABLE'}

	finally:
		diagnostic_timings['execution_logs_seconds'] = round(
			time.monotonic() - section_start, 3
		)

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

	for path in ([] if logs_only else table_paths[:MAX_TABLES]):
		progress('Measuring calibration table: ' + path.name)
		table_start = time.monotonic()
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
			
		finally:
			diagnostic_timings.setdefault('calibration_tables_seconds', {})[
				'GAINTABLES/' + path.name
			] = round(time.monotonic() - table_start, 3)			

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

	for path in ([] if logs_only else ms_paths[:MAX_TABLES]):
		progress('Measuring visibility flags: ' + path.name)
		ms_start = time.monotonic()
		try:
			item, _ = measure_measurement_set(path, table_factory, budget)
			item['product_role'] = 'working_ms' if path.name == working_name else 'derived_ms'

			diagnostics['measurement_sets'].append(item)

		except Exception as exc:
			item = _diagnostic_error(path.name, exc)
			item['path'] = path.name

			errors.append(item)
			diagnostics['measurement_sets'].append(item)

		finally:
			diagnostic_timings.setdefault('measurement_sets_seconds', {})[
				path.name
			] = round(time.monotonic() - ms_start, 3)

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

	# A missing fluxscale record is particularly relevant when
	# flux-scale calibration tables have actually been produced.
	flux_tables_present = any(
		calibration_kind(path.name) == 'flux_scale'
		for path in table_paths
	)

	if flux_tables_present and not logs.get('flux_density_record_count'):
		limitations.append(
			'Flux-scale tables are present but no supported flux-density log records were recognized.'
		)

	if logs.get('unmapped_warning_records'):
		limitations.append(
			'Some insufficient-antenna warnings could not be mapped to complete scientific coordinates.'
		)

	if logs.get('parser_issues'):
		limitations.append(
			'Some CASA log task boundaries or statistics blocks were incomplete.'
		)

	has_antenna_warnings = bool(
		logs.get('deduplicated_record_counts', {}).get(
			'insufficient_unflagged_antennas'
		)
	)

	if has_antenna_warnings and not diagnostics['warning_frequency_overlap']:
		limitations.append(
			'No complete warning-frequency overlap measurement available.'
		)

	if any(
		not item.get('selection_coverage_complete', False)
		for item in diagnostics['warning_frequency_overlap']
	):
		limitations.append(
			'Some frequency selection expressions or warning coordinates could not be fully interpreted.'
		)

	if logs_only:
		limitations.append(
			'Logs-only diagnostic mode: visibility flag and calibration parameter arrays were intentionally not measured.'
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
	report['diagnostic_timings'] = diagnostic_timings
	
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
		or logs.get('status') != 'COMPLETE'
		or diagnostics['diagnostic_plots'].get('status') != 'COMPLETE'
		or report['observation']['missing_expected_measurement_sets']
		or not logs.get('solver_intervals', {}).get('record_count')
		or logs.get('solver_intervals', {}).get('inconsistent_record_count')
		or not logs.get('bandpass_good_interval_record_count')
		or (flux_tables_present and not logs.get('flux_density_record_count'))
		or logs.get('parser_issues')
		or logs.get('unmapped_warning_records')
		or (has_antenna_warnings and not diagnostics['warning_frequency_overlap'])
		or any(
			not item.get('selection_coverage_complete', False)
			for item in diagnostics['warning_frequency_overlap']
		)
	):
		report['status'] = 'PARTIAL'

	if logs_only:
		# Logs-only mode is not a complete scientific measurement,
		# even when all supported log records were successfully parsed.
		report['status'] = (
			'UNAVAILABLE' if logs.get('status') == 'UNAVAILABLE'
			else 'PARTIAL'
		)

	elif (
		not coverage['measurement_sets_measured']
		and not coverage['calibration_tables_measured']
	):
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
		
	# First remove verbose temporal examples while preserving scientific
	# distributions, spectral measurements, solver records and the
	# primary compact summary.
	compact = json.loads(payload)

	removed_examples = 0

	for table in compact.get('diagnostics', {}).get('calibration_tables', []):
		temporal = table.get('temporal_stability', {})
		examples = temporal.pop('largest_observed_changes', None)

		if examples:
			removed_examples += sum(
				len(records) for records in examples.values()
			)

	if removed_examples:
		compact['status'] = (
			'PARTIAL' if compact['status'] == 'COMPLETE'
			else compact['status']
		)

		compact['limitations'].append(
			'Detailed temporal extreme examples omitted to satisfy the serialized report size limit.'
		)

		compact['report_compaction'] = {
			'original_report_size_bytes': len(payload),
			'omitted_temporal_example_count': removed_examples
		}

		compact_payload = encode(compact)

		if len(compact_payload) <= MAX_REPORT_BYTES:
			return compact_payload		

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
		'--logs-only',
		action='store_true',
		help='Inspect execution logs and spectral metadata without scanning scientific parameter arrays'
	)
	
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
		max_seconds=args.max_seconds,
		logs_only=args.logs_only
	)

	size = write_report(report, args.output)

	print(
		'INFO: OXKAT scientific QA status=%s, bytes=%d' %
		(report['status'], size)
	)


if __name__ == '__main__':
	main()
		

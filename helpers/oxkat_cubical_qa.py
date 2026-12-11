"""Deterministic configuration and processing diagnostics for CubiCal.

The module interprets effective solver parsets and recognized execution
log records without executing scientific processing or deserializing
native calibration databases.

Diagnostic availability and execution completion are independent of
scientific acceptance and verified solver convergence.
"""

import configparser
import math
import re
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time

import numpy as np

from oxkat_scientific_qa_common import (
	Budget,
	CircularStats,
	QALimitError,
	RunningStats,
	json_safe,
)

_NUMBER = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'

_FLAG_NAMES = (
	'FLAG', 'legacy', 'cubical', 'DESEL', 'IN', 'NEW', 'OUT',
)
DEFAULT_NATIVE_TIMEOUT = 120
DEFAULT_NATIVE_MEMORY_BYTES = 12 * 1024 ** 3
DEFAULT_NATIVE_MAX_FILE_BYTES = 2 * 1024 ** 3

MAX_NATIVE_RESULT_BYTES = 8 * 1024 ** 2
MAX_NATIVE_PARAMETERS = 64
MAX_NATIVE_SLICES = 250000
MAX_NATIVE_GRID_ELEMENTS = 1000000000
MAX_NATIVE_SLICE_ELEMENTS = 1024 * 1024
MAX_NATIVE_SUMMARY_GROUPS = 8
MAX_NATIVE_QUANTILE_ELEMENTS = 65536

def parse_scalar(value):
	"""Convert recognized scalar configuration values without evaluating code."""
	value = value.strip()
	lower = value.lower()

	if lower == 'true':
		return True

	if lower == 'false':
		return False

	if lower in ('none', 'null'):
		return None

	if re.fullmatch(r'[+-]?\d+', value):
		return int(value)

	if re.fullmatch(_NUMBER, value):
		number = float(value)
		return number if math.isfinite(number) else value

	return value


def parse_cubical_parset(text):
	"""Extract effective CubiCal configuration and active Jones terms.

	Only explicitly active terms are included in active_jones_terms.
	Inactive template sections must not be interpreted as executed
	calibration operations.

	Interpolation is disabled because CubiCal configuration files may
	contain native output templates and other literal expressions.
	"""
	parser = configparser.ConfigParser(interpolation=None)
	parser.read_string(text)

	sections = {}

	# Preserve effective options while excluding documentation and
	# internal template metadata.
	for section in parser.sections():
		sections[section.lower()] = {
			key: parse_scalar(value)
			for key, value in parser.items(section)
			if not key.startswith('_')
		}

	solver = sections.get('sol', {})
	raw_terms = solver.get('jones', '')

	if not isinstance(raw_terms, str):
		raise ValueError('Invalid CubiCal active Jones term declaration')

	labels = [
		label for label in re.split(r'[\s,]+', raw_terms.strip())
		if label
	]

	active_terms = []
	missing_sections = []

	for label in labels:
		options = sections.get(label.lower())

		if options is None:
			missing_sections.append(label)
			continue

		active_terms.append({
			'label': label,
			'options': options,
		})

	warnings = []

	if not labels:
		warnings.append('No active Jones terms declared')

	if missing_sections:
		warnings.append('Missing effective sections for active Jones terms')

	bbc = sections.get('bbc', {})

	return {
		'status': 'COMPLETE' if labels and not missing_sections else 'PARTIAL',
		'data': sections.get('data', {}),
		'selection': sections.get('sel', {}),
		'output': sections.get('out', {}),
		'model': sections.get('model', {}),
		'weight': sections.get('weight', {}),
		'flags': sections.get('flags', {}),
		'solver': solver,
		'postmortem': sections.get('postmortem', {}),
		'madmax': sections.get('madmax', {}),
		'bbc': bbc,
		'distribution': sections.get('dist', {}),
		'active_jones_terms': active_terms,
		'missing_jones_sections': missing_sections,
		'warnings': warnings,
	}


def parse_flagging_summary(line):
	"""Extract reported visibility flagging percentages and validate them.

	The original CubiCal categories are retained because their
	denominators and meanings are not necessarily interchangeable.
	"""
	matches = re.findall(
		r'([A-Za-z_]+)\s*:\s*(' + _NUMBER + r')\s*%',
		line
	)

	values = {}
	duplicates = []

	for name, value in matches:
		if name not in _FLAG_NAMES:
			continue

		if name in values:
			duplicates.append(name)

		number = float(value)

		if not math.isfinite(number):
			raise ValueError('Non-finite CubiCal flagging percentage')

		values[name] = number

	missing = [name for name in _FLAG_NAMES if name not in values]

	invalid = [
		name for name, value in values.items()
		if not 0.0 <= value <= 100.0
	]

	return {
		'status': (
			'INCONSISTENT' if invalid or duplicates
			else 'PARTIAL' if missing
			else 'COMPLETE'
		),
		'reported_percent': values,
		'missing_categories': missing,
		'invalid_categories': invalid,
		'duplicate_categories': duplicates,
	}


def parse_cubical_log(text, max_details=128):
	"""Extract recognized CubiCal execution and scientific log diagnostics.

	The detailed native log is the preferred source. Aggregate wrapper
	logs may contain additional records, but they must not be combined
	as independent calibration populations.

	Reported statistics are not independently measured solution counts
	or proof of scientific convergence.
	"""
	if max_details < 1:
		raise ValueError('max_details must be positive')

	result = {
		'status': 'PARTIAL',
		'version': None,
		'execution': {
			'mode': None,
			'completed_successfully': False,
			'completion_status': 'UNCONFIRMED',
			'completion_evidence': None,
			'solve_seconds': None,
		},
		'observation': {},
		'flagging': None,
		'calibration_selection': {
			'reported_deselected_rows': 0,
			'deselection_record_count': 0,
		},
		'native_parameters': {},
		'native_parameter_count': 0,
		'chunk_chi2': [],
		'chunk_chi2_count': 0,
		'resources': {},
		'casa_export': {
			'status': 'UNKNOWN',
		},
		'bbc': {
			'suggested_corrections_reported': False,
		},
		'warnings': [],
		'errors': [],
		'warning_count': 0,
		'error_count': 0,
	}

	chunk_header = None

	for line in text.splitlines():
		# Remove terminal formatting without changing scientific values.
		line = re.sub(r'\x1b\[[0-9;]*m', '', line)

		match = re.search(r'Using CubiCal version\s+([^\s.]+(?:\.[^\s.]+)*)', line)

		if match:
			result['version'] = match.group(1).rstrip('.')

		match = re.search(r'\|\s*mode:\s*([A-Za-z]+)', line)

		if match:
			result['execution']['mode'] = match.group(1)

		# Recognize successful termination from the CubiCal main logger.
		# Depending on the effective logging configuration, the message
		# may follow a pipe separator or a memory-usage diagnostic block.
		if re.fullmatch(
			r'\s*INFO\s+(?:\d{2}:\d{2}:\d{2}\s+)?-\s*main\s+'
			r'(?:\|\s*|\[[^\]\r\n]+\]\s*)?completed successfully\s*',
			line
		):
			result['execution']['completed_successfully'] = True
			result['execution']['completion_status'] = 'SUCCESS_REPORTED'
			result['execution']['completion_evidence'] = line.strip()[:500]


		match = re.search(
			r'Time taken for\s+(\w+):\s*(' + _NUMBER + r')\s+seconds',
			line
		)

		if match:
			value = float(match.group(2))

			if math.isfinite(value) and value >= 0:
				result['execution']['mode'] = match.group(1)
				result['execution']['solve_seconds'] = value

		# Read the actual selected observation dimensions.
		match = re.search(
			r'(\d+) antennas,\s*(\d+) rows,\s*(\d+)/(\d+) DDIDs,\s*'
			r'(\d+) timeslots,\s*(\d+) corrs',
			line
		)

		if match:
			values = [int(value) for value in match.groups()]

			result['observation'].update(dict(zip(
				('antennas', 'rows', 'selected_ddids', 'total_ddids',
				 'timeslots', 'correlations'),
				values
			)))

		match = re.search(r'MS contains\s+(\d+)\s+spectral windows?', line)

		if match:
			result['observation']['spectral_windows'] = int(match.group(1))

		match = re.search(
			r'applying solvable baseline cutoff deselects\s+(\d+)\s+rows',
			line
		)

		if match:
			result['calibration_selection']['reported_deselected_rows'] += int(match.group(1))
			result['calibration_selection']['deselection_record_count'] += 1

		if 'Flagging stats:' in line:
			result['flagging'] = parse_flagging_summary(
				line.split('Flagging stats:', 1)[1]
			)

		# Preserve native database dimensions without interpreting them
		# as independent fitted solution counts.
		match = re.search(
			r'dimensions of\s+(\S+)\s+are\s+(\d+(?:,\s*\d+)*)',
			line
		)

		if match:
			name = match.group(1)
			shape = [int(value) for value in match.group(2).split(',')]

			result['native_parameter_count'] += 1

			if name in result['native_parameters'] or len(result['native_parameters']) < max_details:
				result['native_parameters'][name] = {
					'shape': shape,
					'grid_elements': math.prod(shape),
				}

		# CubiCal emits a compact table of reported chunk chi-square
		# statistics following the summary-statistics message.
		if 'summary stats for {chi2:' in line:
			chunk_header = []
			continue

		if chunk_header is not None:
			tokens = line.split()

			if tokens and all(re.fullmatch(r'D\d+T\d+F\d+', token) for token in tokens):
				chunk_header = tokens
				continue

			if (
				chunk_header
				and len(tokens) == len(chunk_header) + 1
				and re.fullmatch(r'D\d+T\d+F\d+', tokens[0])
			):
				for label, value in zip(chunk_header, tokens[1:]):
					if re.fullmatch(_NUMBER, value):
						number = float(value)

						if math.isfinite(number):
							result['chunk_chi2_count'] += 1

							if len(result['chunk_chi2']) < max_details:
								result['chunk_chi2'].append({
									'label': label,
									'value': number,
								})

				continue

			chunk_header = None

		match = re.search(
			r'Total peak memory usage estimated at\s+(' + _NUMBER + r')\s*GiB',
			line
		)

		if match:
			value = float(match.group(1))

			if math.isfinite(value):
				result['resources']['estimated_peak_memory_gib'] = value

		if 'Cannot use TBB threading' in line:
			result['resources']['tbb_fallback_reported'] = True
			result['warning_count'] += 1

			if len(result['warnings']) < max_details:
				result['warnings'].append({
					'code': 'TBB_THREADING_UNAVAILABLE',
					'message': 'CubiCal reported fallback to workqueue parallelization',
				})

		if 'Gaintables cannot be written in Python 3 mode' in line:
			result['casa_export']['status'] = 'UNAVAILABLE'
			result['warning_count'] += 1

			if len(result['warnings']) < max_details:
				result['warnings'].append({
					'code': 'CASA_GAIN_TABLE_EXPORT_UNAVAILABLE',
					'message': 'Native calibration may remain available despite unavailable CASA export',
				})

			# This known interoperability limitation is not evidence
			# of failure of the native calibration execution.
			continue

		if 'will compute & save suggested baseline-based corrections' in line:
			result['bbc']['suggested_corrections_reported'] = True

		# Preserve other recognized error records without assuming
		# that every ERROR-level record caused execution termination.
		if re.match(r'\s*(?:ERROR|CRITICAL)\s+', line):
			result['error_count'] += 1

			if len(result['errors']) < max_details:
				result['errors'].append(line.strip()[:500])

	selection = result['calibration_selection']
	rows = result['observation'].get('rows')

	if rows and selection['deselection_record_count']:
		deselected = selection['reported_deselected_rows']

		selection['reported_deselected_row_fraction'] = (
			deselected / rows if 0 <= deselected <= rows else None
		)

	result['details_truncated'] = (
		result['native_parameter_count'] > max_details
		or result['chunk_chi2_count'] > max_details
		or result['warning_count'] > max_details
		or result['error_count'] > max_details
	)

	# Completeness describes recognized diagnostic coverage, not
	# scientific acceptance of the resulting calibration.
	if (
		result['execution']['completed_successfully']
		and result['execution']['solve_seconds'] is not None
		and result['observation'].get('rows')
		and result['flagging']
		and result['flagging']['status'] == 'COMPLETE'
		and not result['details_truncated']
	):
		result['status'] = 'COMPLETE'

	return result
	
class NativePopulation:
	"""Accumulate exact coverage and bounded-memory scientific statistics."""

	def __init__(self):
		self.grid_elements = 0
		self.retained_elements = 0
		self.masked_elements = 0
		self.nonfinite_elements = 0
		self.valid_elements = 0
		self.zero_elements = 0
		self.negative_elements = 0
		self.values = RunningStats()
		self.amplitudes = RunningStats()
		self.phases = CircularStats()

	def add(self, grid_elements, array):
		"""Measure one native slice without reconstructing missing coordinates."""
		self.grid_elements += int(grid_elements)

		if array is None:
			return

		array = np.ma.asarray(array)
		data = np.asarray(array.data)

		if data.size > grid_elements or data.size > MAX_NATIVE_SLICE_ELEMENTS:
			raise QALimitError('Native parameter slice exceeds supported shape or size')

		mask = np.ma.getmaskarray(array)
		finite = np.isfinite(data)
		valid = ~mask & finite

		self.retained_elements += int(data.size)
		self.masked_elements += int(np.count_nonzero(mask))
		self.nonfinite_elements += int(np.count_nonzero(~mask & ~finite))
		self.valid_elements += int(np.count_nonzero(valid))

		values = data[valid]

		self.zero_elements += int(np.count_nonzero(values == 0))

		if np.iscomplexobj(values):
			self.amplitudes.add(np.abs(values))

			# The phase of a zero-valued complex element is undefined.
			self.phases.add(np.angle(values[values != 0]))
		else:
			self.negative_elements += int(np.count_nonzero(values < 0))
			self.values.add(values)

	def result(self):
		"""Return measured counts with explicit native availability semantics."""
		omitted = self.grid_elements - self.retained_elements

		accounted = (
			omitted + self.masked_elements
			+ self.nonfinite_elements + self.valid_elements
		)

		return {
			'grid_elements': self.grid_elements,
			'retained_elements': self.retained_elements,
			'omitted_grid_elements': omitted,
			'masked_elements': self.masked_elements,
			'nonfinite_unmasked_elements': self.nonfinite_elements,
			'valid_elements': self.valid_elements,
			'zero_elements': self.zero_elements,
			'negative_real_elements': self.negative_elements,
			'valid_fraction': self.valid_elements / self.grid_elements if self.grid_elements else None,
			'accounting_consistent': omitted >= 0 and accounted == self.grid_elements,
			'values': self.values.result(),
			'amplitudes': self.amplitudes.result(),
			'complex_phase': self.phases.result(),
		}


def native_slice_axes(parameter, slicer):
	"""Associate discrete native slice indices with their physical labels."""
	return {
		axis: parameter.grid[index][position]
		for index, (axis, position) in enumerate(zip(parameter.axis_labels, slicer))
		if position is not None
	}


def native_matrix_population(axes):
	"""Identify diagonal and off-diagonal matrix elements when available."""
	if 'corr1' not in axes or 'corr2' not in axes:
		return 'scalar_or_receptor'

	return 'diagonal' if axes['corr1'] == axes['corr2'] else 'off_diagonal'


def native_baseline_population(axes):
	"""Separate autocorrelations and ordered cross-correlation populations."""
	if 'ant1' not in axes or 'ant2' not in axes:
		return 'not_baseline_parameter'

	first = str(axes['ant1'])
	second = str(axes['ant2'])

	if first == second:
		return 'autocorrelation'

	# A stable representative orientation avoids counting conjugate
	# baseline counterparts as independent physical baselines.
	return 'canonical_cross_correlation' if first < second else 'reverse_cross_correlation'


def summarize_native_grid(parameter):
	"""Describe native coordinate axes without retaining large coordinate arrays."""
	result = {}

	for axis, coordinates in zip(parameter.axis_labels, parameter.grid):
		values = np.asarray(coordinates)

		if values.ndim != 1:
			raise ValueError('Unexpected native parameter grid dimensions')

		record = {
			'count': int(values.size),
			'dtype': str(values.dtype),
			'first': json_safe(values[0]) if values.size else None,
			'last': json_safe(values[-1]) if values.size else None,
		}

		if values.dtype.kind in 'iuf' and values.size:
			record['minimum'] = json_safe(np.min(values))
			record['maximum'] = json_safe(np.max(values))

			if values.size > 1:
				steps = np.diff(values.astype(np.float64))
				record['median_coordinate_spacing'] = json_safe(np.median(steps))

		if axis in ('ant', 'ant1', 'ant2', 'corr', 'corr1', 'corr2', 'dir') and values.size <= 128:
			record['labels'] = json_safe(values)

		result[axis] = record

	return result


def summarize_native_groups(groups, max_groups=MAX_NATIVE_SUMMARY_GROUPS):
	"""Retain the least available native groups with explicit omissions."""
	records = [
		{'label': label, **population.result()}
		for label, population in groups.items()
	]

	records.sort(key=lambda item: (
		item['valid_fraction'] if item['valid_fraction'] is not None else -1,
		item['label'],
	))

	return {
		'group_count': len(records),
		'returned_group_count': min(len(records), max_groups),
		'omitted_group_count': max(0, len(records) - max_groups),
		'selection_method': 'lowest_native_availability',
		'groups': records[:max_groups],
	}


def measure_native_parameter(parameter, budget):
	"""Measure native stored solutions without interpolation.

	CubiCal's finalized native slice representation retains the original
	solution arrays and explicitly omits fully masked grid coordinates.

	Access to this representation is confined to this application-specific
	adapter. Unsupported versions fail as unavailable diagnostics.
	"""
	shape = tuple(int(value) for value in parameter.shape)
	full_count = math.prod(shape)

	if full_count <= 0 or full_count > MAX_NATIVE_GRID_ELEMENTS:
		raise QALimitError('Native parameter grid exceeds supported size')

	axes = list(parameter.axis_labels)
	interpolation_axes = set(parameter.interpolation_axes)

	if len(shape) != len(axes) or len(axes) != len(set(axes)):
		raise ValueError('Invalid native parameter axes')

	slices = parameter._array_slices

	if len(slices) > MAX_NATIVE_SLICES:
		raise QALimitError('Native parameter slice count exceeds supported size')

	slice_grid_count = math.prod(shape[index] for index in interpolation_axes)

	# Every discrete coordinate combination represents one native slice.
	expected_slice_count = math.prod(
		size for index, size in enumerate(shape)
		if index not in interpolation_axes
	)

	if len(slices) != expected_slice_count:
		raise ValueError('Incomplete native slice inventory')

	total = NativePopulation()
	populations = {}
	antenna_groups = {}
	coverage = {}

	for axis in ('time', 'freq'):
		if axis in axes and axes.index(axis) in interpolation_axes:
			index = axes.index(axis)

			coverage[axis] = {
				'grid': np.asarray(parameter.grid[index]),
				'valid': np.zeros(shape[index], dtype=np.int64),
			}

	quantile_values = []
	quantile_enabled = full_count <= MAX_NATIVE_QUANTILE_ELEMENTS
	empty_slices = 0

	for slicer, record in slices.items():
		budget.check()

		if len(slicer) != len(shape):
			raise ValueError('Invalid native slice identity')

		discrete = native_slice_axes(parameter, slicer)
		array = record.array

		total.add(slice_grid_count, array)

		if array is None:
			empty_slices += 1

		matrix_group = native_matrix_population(discrete)
		baseline_group = native_baseline_population(discrete)

		group = matrix_group if baseline_group == 'not_baseline_parameter' else baseline_group + ':' + matrix_group

		populations.setdefault(group, NativePopulation()).add(slice_grid_count, array)

		if 'ant' in discrete:
			label = str(discrete['ant'])
			antenna_groups.setdefault(label, NativePopulation()).add(slice_grid_count, array)

		if array is None:
			continue

		array = np.ma.asarray(array)
		data = np.asarray(array.data)
		valid = ~np.ma.getmaskarray(array) & np.isfinite(data)

		if quantile_enabled:
			values = data[valid]
			quantile_values.append(np.abs(values) if np.iscomplexobj(values) else values.copy())

		# Retain exact valid-element coverage on native interpolation
		# coordinates, including coordinates omitted by the native reader.
		for native_axis, index in enumerate(sorted(interpolation_axes)):
			axis = axes[index]

			if axis not in coverage:
				continue

			grid = coverage[axis]['grid']
			slice_grid = np.asarray(record.grid[native_axis])

			if slice_grid.size != data.shape[native_axis]:
				raise ValueError('Native slice grid does not match array dimensions')

			positions = np.searchsorted(grid, slice_grid)

			if np.any(positions >= grid.size) or not np.array_equal(grid[positions], slice_grid):
				raise ValueError('Native slice coordinates are outside parameter grid')

			reduction = tuple(i for i in range(data.ndim) if i != native_axis)

			counts = np.sum(valid, axis=reduction, dtype=np.int64) if reduction else valid.astype(np.int64)

			np.add.at(coverage[axis]['valid'], positions, counts)

	measurement = total.result()

	if measurement['grid_elements'] != full_count or not measurement['accounting_consistent']:
		raise ValueError('Native parameter accounting is inconsistent')

	axis_coverage = {}

	for axis, record in coverage.items():
		valid = record['valid']
		denominator = full_count // valid.size

		axis_coverage[axis] = {
			'coordinate_count': int(valid.size),
			'coordinates_with_valid_elements': int(np.count_nonzero(valid)),
			'coordinates_without_valid_elements': int(np.count_nonzero(valid == 0)),
			'fully_available_coordinates': int(np.count_nonzero(valid == denominator)),
			'elements_per_coordinate': denominator,
		}

	result = {
		'name': parameter.name,
		'dtype': str(np.dtype(parameter.dtype)),
		'shape': list(shape),
		'axes': axes,
		'interpolation_axes': [axes[index] for index in sorted(interpolation_axes)],
		'grid': summarize_native_grid(parameter),
		'native_slice_count': len(slices),
		'empty_slice_count': empty_slices,
		'measurement': measurement,
		'populations': {
			label: population.result()
			for label, population in populations.items()
		},
		'axis_coverage': axis_coverage,
		'antenna_coverage': summarize_native_groups(antenna_groups),
		'quantiles': None,
	}

	if quantile_enabled and quantile_values:
		values = np.concatenate(quantile_values)

		if values.size:
			result['quantiles'] = {
				'method': 'exact_finite_native_values',
				'quantity': 'amplitude' if np.issubdtype(np.dtype(parameter.dtype), np.complexfloating) else 'native_value',
				'count': int(values.size),
				'percentiles': [5, 50, 95],
				'values': json_safe(np.percentile(values, [5, 50, 95])),
			}

	# These are the native values, not assumed physical delay units.
	if parameter.name.rsplit(':', 1)[-1] in ('delay', 'delay.err'):
		result['unit'] = 'native_normalized_frequency_slope'
		result['physical_unit_verified'] = False

	return result


def measure_native_database(path, budget):
	"""Load one trusted private native database and measure every parameter."""
	import cubical.param_db as param_db

	start = time.monotonic()
	database = param_db.load(str(path))

	try:
		names = database.names()

		if len(names) > MAX_NATIVE_PARAMETERS:
			raise QALimitError('Native database contains too many parameters')

		parameters = {}
		errors = []

		for name in names:
			budget.check()

			try:
				parameters[name] = measure_native_parameter(database.get(name), budget)
			except Exception as exc:
				errors.append({
					'parameter': name,
					'error_type': type(exc).__name__,
				})

		return {
			'status': 'COMPLETE' if parameters and not errors else 'PARTIAL' if parameters else 'UNAVAILABLE',
			'method': 'exact_native_slice_measurements_without_interpolation',
			'parameter_count': len(names),
			'parameters': parameters,
			'diagnostic_errors': errors,
			'elapsed_seconds': time.monotonic() - start,
		}

	finally:
		database.close()
		
def summarize_supported_statistic(record, field):
	"""Measure a stored statistic only where its contributing count is positive."""
	values = np.asarray(record[field], dtype=np.float64)
	count_field = field + 'n'

	if count_field not in record.dtype.names:
		raise ValueError('Missing native statistical support field')

	counts = np.asarray(record[count_field])
	supported = counts > 0
	valid = supported & np.isfinite(values)

	statistics = RunningStats()
	statistics.add(values[valid])

	result = {
		'cell_count': int(values.size),
		'supported_cell_count': int(np.count_nonzero(supported)),
		'unsupported_cell_count': int(np.count_nonzero(counts == 0)),
		'invalid_count_cell_count': int(np.count_nonzero(counts < 0)),
		'nonfinite_supported_cell_count': int(np.count_nonzero(supported & ~np.isfinite(values))),
		'contributing_count_sum': int(np.sum(counts[supported], dtype=np.int64)),
		'stored_value_statistics': statistics.result(),
		'quantiles': None,
		'localized_high_values': [],
	}

	if np.any(valid):
		result['quantiles'] = json_safe(np.percentile(values[valid], [5, 50, 95]))

		# Preserve a bounded number of localized high-value cells with
		# their native multidimensional coordinate indices.
		indices = np.flatnonzero(valid)
		order = np.argsort(values.reshape(-1)[indices], kind='stable')[-MAX_NATIVE_SUMMARY_GROUPS:][::-1]

		for index in indices[order]:
			result['localized_high_values'].append({
				'index': json_safe(np.unravel_index(index, values.shape)),
				'value': float(values.reshape(-1)[index]),
				'contributing_count': int(counts.reshape(-1)[index]),
			})

	return result


def summarize_solver_chunks(record):
	"""Preserve chunk statistics and detect invalid convergence accounting."""
	fields = record.dtype.names or ()

	required = ('num_solutions', 'num_converged', 'frac_converged')

	result = {
		'chunk_count': int(record.size),
		'fields': {},
		'convergence': {
			'status': 'UNAVAILABLE',
			'verified_convergence_fraction': None,
		},
		'chunk_details': [],
	}

	names = (
		'num_prior_flagged', 'num_data_points', 'chi2u', 'noise',
		'chi2', 'iters', 'num_solutions', 'num_converged',
		'num_stalled', 'num_sol_flagged', 'num_mad_flagged',
		'frac_converged', 'frac_stalled', 'end_chi2',
		'chi2u_0', 'noise_0', 'chi2_0',
	)

	for name in names:
		if name not in fields:
			continue

		values = np.asarray(record[name])
		statistics = RunningStats()
		statistics.add(values)

		result['fields'][name] = statistics.result()

		# Preserve exact sums only for actual count fields.
		if name.startswith('num_') and values.dtype.kind in 'iu':
			result['fields'][name]['sum'] = sum(int(value) for value in values.reshape(-1))

	if all(name in fields for name in required):
		solutions = np.asarray(record['num_solutions'])
		converged = np.asarray(record['num_converged'])
		fractions = np.asarray(record['frac_converged'])

		invalid = (
			~np.isfinite(fractions)
			| (fractions < 0)
			| (fractions > 1)
			| (solutions < 0)
			| (converged < 0)
			| (converged > solutions)
		)

		result['convergence'] = {
			'status': 'INCONSISTENT_REPORTED_STATISTICS' if np.any(invalid) else 'REPORTED_STATISTICS_AVAILABLE',
			'fraction_valid': bool(np.all(np.isfinite(fractions) & (fractions >= 0) & (fractions <= 1))),
			'inconsistent_chunk_count': int(np.count_nonzero(invalid)),
			'reported_num_solutions': sum(int(value) for value in solutions.reshape(-1)),
			'reported_num_converged': sum(int(value) for value in converged.reshape(-1)),
			'verified_convergence_fraction': None,
		}

	# Keep bounded individual records without expanding hundreds of
	# preallocated, potentially unused intermediate fields.
	for index, chunk in enumerate(record.reshape(-1)[:128]):
		detail = {'index': index}

		if 'label' in fields:
			label = chunk['label']
			detail['label'] = label.decode('utf-8', errors='replace') if isinstance(label, bytes) else str(label)

		for name in names:
			if name in fields:
				detail[name] = json_safe(chunk[name])

		result['chunk_details'].append(detail)

	result['omitted_chunk_count'] = int(record.size) - len(result['chunk_details'])

	comparisons = {}

	for name in ('noise', 'chi2u', 'chi2'):
		before = result['fields'].get(name + '_0', {}).get('mean')
		after = result['fields'].get(name, {}).get('mean')

		if before is not None and after is not None:
			comparisons[name] = {
				'initial_stored_mean': before,
				'final_stored_mean': after,
				'relative_change': (after - before) / abs(before) if before else None,
				'method': 'unweighted_mean_of_stored_chunk_values',
			}

	result['initial_final_comparisons'] = comparisons

	return result


def measure_native_statistics(path, budget):
	"""Measure trusted native CubiCal solver statistics without renormalization."""
	import pickle

	budget.check()

	with Path(path).open('rb') as stream:
		records = pickle.load(stream)

	if not isinstance(records, tuple) or len(records) != 4:
		raise ValueError('Unsupported native solver statistics structure')

	result = {
		'status': 'COMPLETE',
		'method': 'stored_native_statistics_without_renormalization',
		'projections': {},
	}

	for name, record in zip(('chanant', 'timeant', 'timechan'), records[:3]):
		budget.check()

		record = np.asarray(record)

		if not record.dtype.names or record.ndim != 2:
			raise ValueError('Invalid native solver statistics projection')

		projection = {
			'shape': list(record.shape),
			'statistics': {},
		}

		for field in ('dv2', 'dr2', 'chi2', 'initchi2'):
			if field in record.dtype.names and field + 'n' in record.dtype.names:
				projection['statistics'][field] = summarize_supported_statistic(record, field)
			else:
				result['status'] = 'PARTIAL'

		result['projections'][name] = projection

	budget.check()

	chunks = np.asarray(records[3])

	if not chunks.dtype.names:
		raise ValueError('Invalid native solver chunk statistics')

	result['chunks'] = summarize_solver_chunks(chunks)

	return result
			
def copy_native_input(source, destination, max_bytes, budget):
	"""Copy a trusted ordinary file with bounded I/O and preserved timestamps."""
	source = Path(source)
	destination = Path(destination)

	if not source.is_file() or source.is_symlink():
		raise ValueError('Invalid native scientific product')

	size = source.stat().st_size

	if size <= 0 or size > max_bytes:
		raise QALimitError('Native scientific product exceeds supported size')

	copied = 0

	with source.open('rb') as reader, destination.open('xb') as writer:
		while True:
			budget.check()

			block = reader.read(1024 * 1024)

			if not block:
				break

			copied += len(block)

			if copied > max_bytes:
				raise QALimitError('Native scientific product exceeds supported size')

			writer.write(block)

	if copied != size:
		raise ValueError('Native scientific product changed during copying')

	shutil.copystat(source, destination)


def run_native_measurement(source, kind, budget,
		max_seconds=DEFAULT_NATIVE_TIMEOUT,
		max_memory_bytes=DEFAULT_NATIVE_MEMORY_BYTES,
		max_file_bytes=DEFAULT_NATIVE_MAX_FILE_BYTES):
	"""Measure one trusted local native product in an isolated subprocess.

	This is resource isolation, not a sandbox for untrusted pickle files.
	Native database loading may regenerate a private copied skeleton.
	"""
	if kind not in ('database', 'statistics'):
		raise ValueError('Unsupported native measurement kind')

	source = Path(source)
	budget.check()

	with tempfile.TemporaryDirectory(prefix='oxkat-native-qa-') as directory:
		work = Path(directory)
		private = work / source.name
		output = work / 'measurement.json'

		copy_native_input(source, private, max_file_bytes, budget)

		if kind == 'database':
			skeleton = Path(str(source) + '.skel')

			if skeleton.exists() or skeleton.is_symlink():
				copy_native_input(skeleton, Path(str(private) + '.skel'), max_file_bytes, budget)

		remaining = budget.deadline - time.monotonic()
		timeout = min(float(max_seconds), remaining)

		if timeout <= 0:
			raise QALimitError('Native measurement time budget exhausted')

		env = dict(os.environ)

		for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
			env[name] = '1'

		command = [
			sys.executable,
			str(Path(__file__).resolve()),
			'--native-worker',
			kind,
			str(private),
			str(output),
			str(timeout),
			str(max_memory_bytes),
		]

		# Suppress native diagnostic verbosity. Scientific results are
		# communicated through a separate bounded JSON output file.
		process = subprocess.Popen(
			command,
			env=env,
			stdout=subprocess.DEVNULL,
			stderr=subprocess.DEVNULL,
			start_new_session=True,
		)

		try:
			returncode = process.wait(timeout=timeout)

		except subprocess.TimeoutExpired:
			os.killpg(process.pid, signal.SIGKILL)
			process.wait()

			raise QALimitError('Native scientific measurement timed out')

		if returncode != 0:
			raise RuntimeError('Native scientific measurement worker failed: %d' % returncode)

		if not output.is_file() or output.stat().st_size > MAX_NATIVE_RESULT_BYTES:
			raise QALimitError('Invalid or oversized native measurement result')

		with output.open(encoding='utf-8') as stream:
			result = json.load(stream)

		if not isinstance(result, dict):
			raise ValueError('Invalid native measurement result')

		return result


def native_worker_main():
	"""Internal isolated worker entry point for trusted native products."""
	import argparse
	import resource

	parser = argparse.ArgumentParser()

	parser.add_argument('--native-worker', choices=('database', 'statistics'), required=True)
	parser.add_argument('source', type=Path)
	parser.add_argument('output', type=Path)
	parser.add_argument('timeout', type=float)
	parser.add_argument('memory_bytes', type=int)

	args = parser.parse_args()

	# Set the address-space limit before native database deserialization.
	resource.setrlimit(resource.RLIMIT_AS, (args.memory_bytes, args.memory_bytes))

	budget = Budget(args.timeout)

	if args.native_worker == 'database':
		result = measure_native_database(args.source, budget)
	else:
		result = measure_native_statistics(args.source, budget)

	result['peak_rss_mib'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0

	payload = json.dumps(json_safe(result), allow_nan=False).encode('utf-8')

	if len(payload) > MAX_NATIVE_RESULT_BYTES:
		raise QALimitError('Native scientific measurement output exceeds supported size')

	with args.output.open('xb') as stream:
		stream.write(payload)


if __name__ == '__main__':
	native_worker_main()
	

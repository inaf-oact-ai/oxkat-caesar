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


_NUMBER = r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'

_FLAG_NAMES = (
	'FLAG', 'legacy', 'cubical', 'DESEL', 'IN', 'NEW', 'OUT',
)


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

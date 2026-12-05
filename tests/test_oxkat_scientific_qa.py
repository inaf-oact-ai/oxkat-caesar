"""Tests for deterministic OXKAT scientific QA measurements."""

import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import oxkat_scientific_qa as qa


class FakeTable:
	"""Synthetic pyrap-compatible table with bounded read instrumentation."""

	def __init__(self, columns, keywords=None):
		self.columns = {
			name: np.asarray(values)
			for name, values in columns.items()
		}
		self.keywords = keywords or {}
		self.closed = False
		self.reads = []

	def nrows(self):
		"""Return the synthetic row count."""
		return len(next(iter(self.columns.values()))) if self.columns else 0

	def colnames(self):
		"""Return available column names."""
		return list(self.columns)

	def getcol(self, name, startrow=0, nrow=-1):
		"""Return a requested row range without scientific data access."""
		assert name not in ('DATA', 'CORRECTED_DATA', 'MODEL_DATA')

		self.reads.append((name, startrow, nrow))

		values = self.columns[name]

		if nrow == -1:
			return values[startrow:].copy()

		return values[startrow:startrow + nrow].copy()

	def getcell(self, name, row):
		"""Return one cell."""
		return self.columns[name][row]

	def getcolkeywords(self, name):
		"""Return declared column metadata."""
		return self.keywords.get(name, {})

	def query(self, expression):
		"""Support the exact equality selections used by the QA helper."""
		name, value = expression.split(' == ')
		mask = self.columns[name] == int(value)

		return FakeTable(
			{
				key: values[mask]
				for key, values in self.columns.items()
			},
			self.keywords
		)

	def close(self):
		"""Record closure of the scientific table."""
		self.closed = True


class FakeTableFactory:
	"""Resolve synthetic tables while enforcing read-only access."""

	def __init__(self):
		self.tables = {}
		self.opened = []

	def add(self, path, columns, keywords=None):
		"""Register a synthetic scientific table at a real directory."""
		path = Path(path)
		path.mkdir(parents=True, exist_ok=True)

		self.tables[str(path)] = (columns, keywords)

	def __call__(self, path, readonly, ack):
		"""Open an independent synthetic read-only table handle."""
		assert readonly is True
		assert ack is False

		columns, keywords = self.tables[str(path)]
		table = FakeTable(columns, keywords)

		self.opened.append(table)

		return table


@pytest.fixture
def measurement_set(tmp_path):
	"""Construct a small two-channel, two-correlation synthetic MS."""
	ms = tmp_path / 'working.ms'
	factory = FakeTableFactory()

	# Rows:
	# 0: cross-correlation with one flagged sample.
	# 1: cross-correlation excluded by FLAG_ROW.
	# 2: fully flagged autocorrelation.
	# 3: unflagged cross-correlation.
	flags = [
		[[True, False], [False, False]],
		[[False, False], [False, False]],
		[[True, True], [True, True]],
		[[False, False], [False, False]]
	]

	factory.add(ms, {
		'FLAG': flags,
		'FLAG_ROW': [False, True, False, False],
		'ANTENNA1': [0, 0, 1, 1],
		'ANTENNA2': [1, 2, 1, 2],
		'FIELD_ID': [0, 0, 0, 1],
		'SCAN_NUMBER': [1, 2, 2, 3],
		'DATA_DESC_ID': [0, 0, 0, 0]
	})

	factory.add(ms / 'FIELD', {
		'NAME': ['calibrator', 'science_target']
	})

	factory.add(ms / 'ANTENNA', {
		'NAME': ['antenna0', 'antenna1', 'antenna2']
	})

	factory.add(ms / 'DATA_DESCRIPTION', {
		'SPECTRAL_WINDOW_ID': [0],
		'POLARIZATION_ID': [0]
	})

	factory.add(ms / 'POLARIZATION', {
		'CORR_TYPE': [[9, 12]]
	})

	factory.add(ms / 'SPECTRAL_WINDOW', {
		'CHAN_FREQ': [[1.0e9, 1.1e9]],
		'CHAN_WIDTH': [[1.0e8, 1.0e8]]
	})

	return ms, factory


def test_exact_flagging_counts_include_flag_row(measurement_set):
	"""Flagging fractions use sample counts and include FLAG_ROW semantics."""
	ms, factory = measurement_set

	report, _ = qa.measure_measurement_set(ms, factory, qa.Budget(30))

	assert report['status'] == 'COMPLETE'
	assert report['rows_processed'] == 4
	assert report['row_coverage'] == 1.0

	assert report['all_samples'] == {
		'total': 16,
		'flagged': 9,
		'unflagged': 7,
		'flagged_fraction': 9 / 16
	}

	assert report['cross_correlations']['total'] == 12
	assert report['cross_correlations']['flagged'] == 5
	assert report['cross_correlations']['flagged_fraction'] == 5 / 12

	assert all(table.closed for table in factory.opened)


def test_field_and_antenna_flagging_use_cross_correlations(measurement_set):
	"""Exclude autocorrelations from field and antenna scientific statistics."""
	ms, factory = measurement_set
	report, _ = qa.measure_measurement_set(ms, factory, qa.Budget(30))

	group = report['data_descriptions'][0]

	fields = {
		item['id']: item
		for item in group['cross_correlation_fields']['groups']
	}

	assert fields[0]['total'] == 8
	assert fields[0]['flagged'] == 5

	assert fields[1]['total'] == 4
	assert fields[1]['flagged'] == 0

	antennas = {
		item['id']: item
		for item in group['cross_correlation_antennas']['groups']
	}

	assert antennas[0]['total'] == 8
	assert antennas[0]['flagged'] == 5

	# Each cross-correlation contributes to both endpoint antennas.
	assert sum(item['total'] for item in antennas.values()) == 24


def test_channel_and_polarization_flagging(measurement_set):
	"""Preserve channel and correlation measurement dimensions."""
	ms, factory = measurement_set

	report, _ = qa.measure_measurement_set(ms, factory, qa.Budget(30))
	group = report['data_descriptions'][0]

	channels = group['cross_correlation_channels']

	assert channels['observed_channel_count'] == 2
	assert channels['fully_flagged_channel_count'] == 0
	assert channels['partly_flagged_channel_count'] == 2

	polarizations = group['cross_correlation_polarizations']

	assert polarizations[0]['total'] == 6
	assert polarizations[0]['flagged'] == 3

	assert polarizations[1]['total'] == 6
	assert polarizations[1]['flagged'] == 2


def test_chunking_is_independent_of_measurement_set_size(monkeypatch, measurement_set):
	"""Results must not change when scientific reads use smaller chunks."""
	ms, factory = measurement_set

	original, _ = qa.measure_measurement_set(ms, factory, qa.Budget(30))

	monkeypatch.setattr(qa, 'MAX_CHUNK_ROWS', 1)

	chunked, _ = qa.measure_measurement_set(ms, factory, qa.Budget(30))

	assert chunked == original


def test_partial_flagging_scan_reports_exact_processed_coverage(monkeypatch):
	"""A time-limited scan must not claim full measurement coverage."""
	table = FakeTable({
		'FLAG': np.zeros((3, 2, 2), dtype=bool),
		'FLAG_ROW': [False, False, False],
		'ANTENNA1': [0, 0, 0],
		'ANTENNA2': [1, 1, 1],
		'FIELD_ID': [0, 0, 0],
		'SCAN_NUMBER': [1, 1, 1]
	})

	metadata = {
		'descriptions': {0: {'spw_id': 0, 'polarization_id': 0}},
		'polarizations': {0: [9, 12]},
		'fields': ['field0'],
		'antennas': ['a0', 'a1'],
		'spectral_windows': {
			0: {
				'frequencies_hz': np.array([1.0e9, 1.1e9]),
				'widths_hz': np.array([1.0e8, 1.0e8])
			}
		}
	}

	class LimitedBudget:
		"""Allow exactly one scientific data chunk."""

		def __init__(self):
			self.calls = 0

		def check(self):
			self.calls += 1

			if self.calls > 1:
				raise qa.QALimitError('Synthetic time limit')

	monkeypatch.setattr(qa, 'MAX_CHUNK_ROWS', 1)

	result = qa.measure_data_description(table, 0, metadata, LimitedBudget())

	assert result['status'] == 'PARTIAL'
	assert result['rows_processed'] == 1
	assert result['row_coverage'] == 1 / 3
	assert result['all_samples']['total'] == 4


def test_complex_calibration_validity_and_phase(tmp_path):
	"""Measure flags, nonfinite values, amplitudes and circular phase."""
	path = tmp_path / 'cal_1GC_test.B0'
	factory = FakeTableFactory()

	values = np.array([
		[[2.0 + 0j, np.nan + 0j], [3.0 + 0j, 1.0 + 0j]],
		[[1.0 + 0j, 1.0 + 0j], [1.0 + 0j, 1.0 + 0j]]
	])

	flags = np.zeros(values.shape, dtype=bool)
	flags[0, 1, 0] = True

	factory.add(path, {
		'CPARAM': values,
		'FLAG': flags,
		'SNR': np.full(values.shape, 10.0),
		'ANTENNA1': [0, 1],
		'FIELD_ID': [0, 0],
		'SPECTRAL_WINDOW_ID': [0, 0]
	})

	result = qa.measure_calibration_table(path, factory, qa.Budget(30))

	assert result['calibration_kind'] == 'bandpass'
	assert result['parameter_column'] == 'CPARAM'
	assert result['solutions']['stored_elements'] == 8
	assert result['solutions']['flagged_elements'] == 1
	assert result['solutions']['unflagged_nonfinite_elements'] == 1
	assert result['solutions']['valid_elements'] == 6
	assert result['solutions']['valid_fraction'] == 0.75
	assert result['amplitude']['mean'] == pytest.approx(7 / 6)
	assert result['phase']['mean_deg'] == pytest.approx(0.0)
	assert result['snr']['count'] == 6
	assert result['snr']['mean'] == 10.0

	assert result['direct_vs_interpolated'] == 'UNKNOWN'


def test_real_delay_parameters_preserve_sign_and_units(tmp_path):
	"""Do not interpret real delay parameters as complex gain amplitudes."""
	path = tmp_path / 'cal_1GC_test.K0'
	factory = FakeTableFactory()

	factory.add(path, {
		'FPARAM': [[[-2.0, 3.0]]],
		'FLAG': [[[False, False]]],
		'ANTENNA1': [0],
		'FIELD_ID': [0],
		'SPECTRAL_WINDOW_ID': [0]
	}, {
		'FPARAM': {'QuantumUnits': ['ns']}
	})

	result = qa.measure_calibration_table(path, factory, qa.Budget(30))

	assert result['calibration_kind'] == 'delay'
	assert result['parameter_units'] == ['ns']
	assert result['parameter_values']['min'] == -2.0
	assert result['parameter_values']['max'] == 3.0
	assert result['parameter_values']['mean'] == 0.5
	assert 'amplitude' not in result
	assert 'phase' not in result


def test_circular_phase_handles_wraparound():
	"""Phases near opposite angular boundaries must have a mean near 180."""
	stats = qa.CircularStats()
	stats.add(np.radians([179.0, -179.0]))

	result = stats.result()

	assert abs(result['mean_deg']) == pytest.approx(180.0)
	assert result['circular_stddev_deg'] == pytest.approx(1.0, rel=0.01)


def test_running_statistics_match_numpy():
	"""Chunked finite-value statistics agree with direct NumPy calculations."""
	stats = qa.RunningStats()

	stats.add([1.0, 2.0, np.nan])
	stats.add([3.0, 4.0, np.inf])

	result = stats.result()
	values = np.array([1.0, 2.0, 3.0, 4.0])

	assert result['count'] == 4
	assert result['mean'] == pytest.approx(np.mean(values))
	assert result['stddev'] == pytest.approx(np.std(values))


def test_warning_deduplication_preserves_within_source_multiplicity(tmp_path):
	"""Mirrored logs must not double-count identical diagnostic records."""
	warning = (
		'2019/11/24/08:05:15.5 field=0 spw=0 channel=2 '
		'Insufficient unflagged antennas to proceed with this solve.\n'
	)

	(tmp_path / 'caesar_run_1GC.log').write_text(warning * 2)
	(tmp_path / 'task.log').write_text(warning * 2)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))

	assert result['raw_record_counts']['insufficient_unflagged_antennas'] == 4

	assert result['deduplicated_record_counts'][
		'insufficient_unflagged_antennas'
	] == 2

	assert result['unmapped_warning_records'] == 0
	assert result['warning_context_count'] == 1
	assert result['warning_contexts'][0]['channel_ranges'] == [[2, 2]]


def test_solver_intervals_and_anomalous_flagging_are_separate(tmp_path):
	"""Preserve solver interval counts without treating them as flag fractions."""
	text = (
		'gaincal expected=2 attempted=2 succeeded=2\n'
		'For solint = inf, found 2 solution intervals.\n'
		'Found good B Jones solutions in 2 solution intervals.\n'
		'Percentage of data flagged in table selection: 152.082%\n'
	)

	(tmp_path / 'casa-task.log').write_text(text)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))

	solver = result['solver_intervals']

	assert solver['expected_sum'] == 2
	assert solver['attempted_sum'] == 2
	assert solver['succeeded_sum'] == 2

	assert result['bandpass_good_intervals'][0]['good_intervals'] == 2

	assert result['anomalous_flagging_percentages'][0][
		'reported_percentage'
	] == pytest.approx(152.082)


def test_frequency_selection_distinguishes_unconditional_and_conditional():
	"""Conditional overlap is separate from unconditional frequency exclusions."""
	metadata = {
		'spectral_windows': {
			0: {
				'frequencies_hz': np.array([850, 900, 950, 1000]) * 1e6,
				'widths_hz': np.full(4, 50e6)
			}
		}
	}

	logs = {
		'status': 'COMPLETE',
		'warning_context_count': 2,
		'warning_contexts': [
			{'field_id': 0, 'spw_id': 0, 'channel_ranges': [[0, 2]]},
			{'field_id': 0, 'spw_id': 0, 'channel_ranges': [[0, 3]]}
		]
	}

	config = {
		'CAL_1GC_BAD_FREQS': ['*:850~900MHz'],
		'CAL_1GC_BL_FREQS': ['*:925MHz~975MHz'],
		'CAL_1GC_BL_FLAG_UVRANGE': '<600'
	}

	result = qa.warning_frequency_overlap(logs, metadata, config)[0]

	assert result['persistent_warning_channel_count'] == 3
	assert result['overlap_unconditional_channel_centers'] == 2
	assert result['overlap_conditional_only_channel_centers'] == 1
	assert result['outside_supported_selections'] == 0
	assert result['conditional_uvrange'] == '<600'


def test_unsupported_frequency_selection_is_explicit():
	"""Do not interpret unsupported CASA selection syntax as known coverage."""
	mask, unsupported = qa.frequency_selection_mask(
		np.array([1.0e9, 1.1e9]),
		0,
		['*:1~5^2']
	)

	assert not np.any(mask)
	assert unsupported == ['*:1~5^2']


def test_plot_inventory_preserves_parent_member_identity(tmp_path):
	"""Existing diagnostic images remain members of their parent directory."""
	table = tmp_path / 'GAINTABLES' / 'cal_1GC_test.B0'
	table.mkdir(parents=True)

	plots = tmp_path / 'GAINPLOTS'
	plots.mkdir()

	(plots / 'cal_1GC_test.B0.png').write_bytes(b'png')
	(plots / 'cal_1GC_test.B0.html').write_bytes(b'html')

	report = qa.diagnostic_plot_inventory(tmp_path)

	assert report['file_count'] == 2
	assert report['visual_contents_inspected'] is False

	png = next(item for item in report['entries'] if item['format'] == 'png')

	assert png['parent_directory'] == 'GAINPLOTS'
	assert png['member_path'] == 'cal_1GC_test.B0.png'
	assert png['calibration_table'] == 'GAINTABLES/cal_1GC_test.B0'


def test_report_generation_and_atomic_json_publication(measurement_set):
	"""Generate a strict JSON report from actual synthetic scientific products."""
	ms, factory = measurement_set
	results = ms.parent

	(results / 'project_info.json').write_text(json.dumps({
		'working_ms': ms.name,
		'band': 'L',
		'target_ms': []
	}))

	config = SimpleNamespace(
		BAND='L',
		CAL_1GC_BAD_FREQS=[],
		CAL_1GC_BL_FREQS=[]
	)

	report = qa.generate_report(
		results,
		configuration=config,
		table_factory=factory,
		max_seconds=30
	)

	assert report['producer']['application'] == 'oxkat'
	assert report['producer']['stage'] == '1GC'

	# The synthetic fixture deliberately lacks calibration tables.
	assert report['status'] == 'PARTIAL'
	assert report['summary']['measurement_sets'][0]['row_coverage'] == 1.0

	output = results / 'scientific_qa.json'
	size = qa.write_report(report, output)

	assert size == output.stat().st_size
	assert size <= qa.MAX_REPORT_BYTES
	assert json.loads(output.read_text()) == report

	assert not list(results.glob('.scientific-qa-*.tmp'))


def test_report_size_limit_preserves_primary_summary(monkeypatch):
	"""Oversized details are omitted explicitly, never truncated as raw JSON."""
	report = {
		'status': 'COMPLETE',
		'summary': {'measurement': 0.25},
		'limitations': [],
		'diagnostics': {'large_detail': 'x' * 10000}
	}

	monkeypatch.setattr(qa, 'MAX_REPORT_BYTES', 1024)

	document = json.loads(qa.serialize_report(report))

	assert document['status'] == 'PARTIAL'
	assert document['summary'] == report['summary']
	assert document['diagnostics']['details_omitted'] is True
	assert document['diagnostics']['omitted_sections'] == ['large_detail']
	
def test_multiline_warning_records_preserve_scientific_coordinates(tmp_path):
	"""Attach coordinate continuations before mirrored-log deduplication."""
	first = (
		' Insufficient unflagged antennas to proceed with this solve.\n'
		'   (time=2020/01/01/01:02:03.4 field=0 spw=0 chan=5)\n'
	)

	second = (
		' Insufficient unflagged antennas to proceed with this solve.\n'
		'   (time=2020/01/01/01:02:03.4 field=0 spw=0 chan=6)\n'
	)

	(tmp_path / 'aggregate.log').write_text(first + second + first)
	(tmp_path / 'task.log').write_text(first + second + first)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))

	assert result['raw_record_counts']['insufficient_unflagged_antennas'] == 6

	assert result['deduplicated_record_counts'][
		'insufficient_unflagged_antennas'
	] == 3

	assert result['unmapped_warning_records'] == 0
	assert result['warning_context_count'] == 1

	context = result['warning_contexts'][0]

	assert context['channel_count'] == 2
	assert context['channel_ranges'] == [[5, 6]]


def test_warning_coordinates_do_not_cross_unrelated_lines(tmp_path):
	"""Do not associate a warning with coordinates from a later operation."""
	text = (
		'Insufficient unflagged antennas to proceed with this solve.\n'
		'Unrelated execution message\n'
		'(time=2020/01/01/01:02:03.4 field=0 spw=0 chan=5)\n'
	)

	(tmp_path / 'task.log').write_text(text)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))

	assert result['unmapped_warning_records'] == 1
	assert result['warning_context_count'] == 0


def test_warning_state_does_not_cross_log_file_boundaries(tmp_path):
	"""Never reconstruct a logical warning using two separate files."""
	(tmp_path / 'a.log').write_text(
		'Insufficient unflagged antennas to proceed with this solve.\n'
	)

	(tmp_path / 'b.log').write_text(
		'(time=2020/01/01/01:02:03.4 field=0 spw=0 chan=5)\n'
	)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))

	assert result['unmapped_warning_records'] == 1
	assert result['warning_context_count'] == 0
	
def _gaincal_log(start, end, table, field, spw_counts):
	"""Construct a synthetic CASA task using the observed multiline format."""
	lines = [
		f'{start} INFO gaincal::::+ ##### Begin Task: gaincal #####',
		f'{start} INFO gaincal:::: gaincal(vis="test.ms",caltable="/private/{table}",field="{field}",spw="",',
		f'{start} INFO Calibrater::solve For solint = inf, found 4 solution intervals.',
		f'{end} INFO Calibrater::solve Found good G Jones solutions in 4 solution intervals.',
		f'{end} INFO gaincal:::: Calibration solve statistics per spw: (expected/attempted/succeeded):'
	]

	for spw, expected, attempted, succeeded in spw_counts:
		lines.append(
			f'{end} INFO gaincal:::: Spw {spw}: {expected}/{attempted}/{succeeded}'
		)

	lines.append(f'{end} INFO gaincal:::: ##### End Task: gaincal #####')

	return '\n'.join(lines) + '\n'


def test_multiline_solver_statistics_preserve_repeated_table_operations(tmp_path):
	"""Repeated gaincal operations remain distinct even with one output table."""
	first = _gaincal_log(
		'2026-01-01 10:00:00',
		'2026-01-01 10:00:10',
		'cal_1GC_test.G2',
		'calibrator_a',
		[(0, 4, 4, 3), (1, 2, 2, 2)]
	)

	second = _gaincal_log(
		'2026-01-01 10:00:11',
		'2026-01-01 10:00:20',
		'cal_1GC_test.G2',
		'calibrator_b',
		[(0, 4, 4, 4)]
	)

	(tmp_path / 'casa-reference.log').write_text(first + second)
	(tmp_path / 'mirrored.log').write_text(first + second)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))
	solver = result['solver_intervals']

	assert solver['record_count'] == 3
	assert solver['expected_sum'] == 10
	assert solver['attempted_sum'] == 10
	assert solver['succeeded_sum'] == 9
	assert solver['inconsistent_record_count'] == 0

	assert result['raw_record_counts']['solver_intervals'] == 6
	assert result['deduplicated_record_counts']['solver_intervals'] == 3

	assert len(solver['by_table']) == 1

	table = solver['by_table'][0]

	assert table['table'] == 'cal_1GC_test.G2'
	assert table['calibration_kind'] == 'gain'
	assert table['expected'] == 10
	assert table['attempted'] == 10
	assert table['succeeded'] == 9

	assert {item['field'] for item in solver['records']} == {
		'calibrator_a', 'calibrator_b'
	}

	assert result['task_completion_record_count'] == 2


def test_solver_header_without_statistics_is_explicit(tmp_path):
	"""A missing numerical continuation is not interpreted as zero solves."""
	text = (
		'2026-01-01 10:00:00 INFO gaincal::::+ ##### Begin Task: gaincal #####\n'
		'2026-01-01 10:00:01 INFO gaincal:::: Calibration solve statistics per spw: (expected/attempted/succeeded):\n'
		'2026-01-01 10:00:01 INFO gaincal:::: ##### End Task: gaincal #####\n'
	)

	(tmp_path / 'casa-reference.log').write_text(text)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))

	assert result['solver_intervals']['record_count'] == 0
	assert result['parser_issues']['solver_headers_without_rows'] == 1


def test_bandpass_interval_statistics_are_independent(tmp_path):
	"""Do not merge bandpass interval counts into gaincal per-SPW counts."""
	text = (
		'2026-01-01 10:00:00 INFO bandpass::::+ ##### Begin Task: bandpass #####\n'
		'2026-01-01 10:00:00 INFO bandpass:::: bandpass(vis="test.ms",caltable="/private/cal_1GC_test.B0",field="primary",spw="",\n'
		'2026-01-01 10:00:01 INFO Calibrater::solve For solint = inf, found 3 solution intervals.\n'
		'2026-01-01 10:00:02 INFO Calibrater::solve Found good B Jones solutions in 2 solution intervals.\n'
		'2026-01-01 10:00:02 INFO Filling in flagged solution channels by interpolation.\n'
		'2026-01-01 10:00:02 INFO Writing solutions to table: /private/cal_1GC_test.B0\n'
		'2026-01-01 10:00:02 INFO bandpass:::: ##### End Task: bandpass #####\n'
	)

	(tmp_path / 'casa-reference.log').write_text(text)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))

	assert result['solver_intervals']['record_count'] == 0
	assert result['bandpass_intervals']['expected_sum'] == 3
	assert result['bandpass_intervals']['good_sum'] == 2

	assert result['bandpass_good_intervals'][0]['caltable'] == (
		'cal_1GC_test.B0'
	)

	assert result['deduplicated_record_counts']['bandpass_interpolation'] == 1
	assert result['calibration_table_write_record_count'] == 1
	
def test_fluxscale_extracts_structured_measurements_without_jy_suffix(tmp_path):
	"""Parse the actual CASA fluxscale numerical reporting convention."""
	text = (
		'2026-01-01 10:00:00 INFO fluxscale::::+ ##### Begin Task: fluxscale #####\n'
		'2026-01-01 10:00:00 INFO fluxscale:::: fluxscale(vis="test.ms",caltable="/private/cal_1GC_test.G2",fluxtable="/private/cal_1GC_test.flux2",reference="primary",transfer="",\n'
		'2026-01-01 10:00:01 INFO fluxscale:::: Flux density for secondary in SpW=0 (freq=1.35e+09 Hz) is: 5.25 +/- 0.003 (SNR = 1750, N = 120)\n'
		'2026-01-01 10:00:01 INFO fluxscale:::: Writing solutions to table: /private/cal_1GC_test.flux2\n'
		'2026-01-01 10:00:01 INFO fluxscale:::: ##### End Task: fluxscale #####\n'
	)

	(tmp_path / 'casa-reference.log').write_text(text)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))

	assert result['flux_density_record_count'] == 1

	record = result['flux_density_records'][0]

	assert record['calibrator'] == 'secondary'
	assert record['reference'] == 'primary'
	assert record['spw_id'] == 0
	assert record['frequency_hz'] == 1.35e9
	assert record['flux_density_jy'] == pytest.approx(5.25)
	assert record['reported_uncertainty_jy'] == pytest.approx(0.003)
	assert record['reported_snr'] == 1750
	assert record['reported_sample_count'] == 120
	assert record['caltable'] == 'cal_1GC_test.G2'
	assert record['fluxtable'] == 'cal_1GC_test.flux2'
	assert record['numerically_consistent'] is True

	assert result['task_completion_record_count'] == 1


def test_hyphenated_leap_second_warning_is_recognized(tmp_path):
	"""Recognize environmental warnings without inferring scientific failure."""
	(tmp_path / 'casa-reference.log').write_text(
		'2026-01-01 10:00:00 SEVERE MeasTable::dUTC '
		'Leap second table TAI_UTC seems out-of-date.\n'
	)

	result = qa.scan_scientific_logs(tmp_path, qa.Budget(30))

	assert result['environmental_warning_record_count'] == 1

	record = result['environmental_warnings'][0]

	assert record['severity'] == 'SEVERE'
	assert record['demonstrated_scientific_impact'] is None
	
def test_point_frequency_overlaps_finite_channel_width():
	"""Point selections may intersect a channel without matching its center."""
	frequencies = np.array([100.0, 110.0, 120.0]) * 1e6
	widths = np.full(3, 10.0e6)

	center_mask, unsupported = qa.frequency_selection_mask(
		frequencies, 0, ['*:113MHz']
	)

	width_mask, _ = qa.frequency_selection_mask(
		frequencies, 0, ['*:113MHz'],
		channel_widths=widths
	)

	assert unsupported == []
	assert center_mask.tolist() == [False, False, False]
	assert width_mask.tolist() == [False, True, False]


def test_unmapped_warning_prevents_complete_frequency_overlap():
	"""Do not report persistent-channel overlap from incomplete coordinates."""
	logs = {
		'status': 'COMPLETE',
		'unmapped_warning_records': 1,
		'warning_context_count': 1,
		'warning_contexts': [
			{
				'field_id': 0,
				'spw_id': 0,
				'channel_ranges': [[0, 1]]
			}
		]
	}

	metadata = {
		'spectral_windows': {
			0: {
				'frequencies_hz': np.array([100e6, 110e6]),
				'widths_hz': np.array([10e6, 10e6])
			}
		}
	}

	config = {
		'CAL_1GC_BAD_FREQS': ['*:100~110MHz'],
		'CAL_1GC_BL_FREQS': []
	}

	assert qa.warning_frequency_overlap(logs, metadata, config) == []
	
def test_temporal_phase_statistics_compare_same_antenna_and_field(tmp_path):
	"""Global phase differences between antennas are not temporal changes."""
	path = tmp_path / 'cal_1GC_test.G0'
	factory = FakeTableFactory()

	phases = np.radians([179.0, -179.0, -10.0, -10.0])
	values = np.exp(1j * phases).reshape(4, 1, 1)

	factory.add(path, {
		'CPARAM': values,
		'FLAG': np.zeros(values.shape, dtype=bool),
		'ANTENNA1': [0, 0, 1, 1],
		'FIELD_ID': [0, 0, 0, 0],
		'SPECTRAL_WINDOW_ID': [0, 0, 0, 0],
		'OBSERVATION_ID': [0, 0, 0, 0],
		'ANTENNA2': [-1, -1, -1, -1],
		'TIME': [100.0, 110.0, 100.0, 110.0]
	}, {
		'TIME': {
			'QuantumUnits': ['s'],
			'MEASINFO': {'type': 'epoch', 'Ref': 'UTC'}
		}
	})

	result = qa.measure_calibration_table(path, factory, qa.Budget(30))
	temporal = result['temporal_stability']

	assert temporal['status'] == 'COMPLETE'
	assert temporal['series_count'] == 2
	assert temporal['series_with_comparable_time_samples'] == 2

	assert temporal['metrics']['max_adjacent_phase_change_deg'][
		'max'
	] == pytest.approx(2.0)

	assert temporal['metrics']['max_adjacent_amplitude_change'][
		'max'
	] == pytest.approx(0.0, abs=1e-12)


def test_temporal_delay_statistics_preserve_signed_parameters(tmp_path):
	"""Time-resolved real parameters must retain their physical signs."""
	path = tmp_path / 'cal_1GC_test.K0'
	factory = FakeTableFactory()

	factory.add(path, {
		'FPARAM': [[[-0.2]], [[0.3]]],
		'FLAG': [[[False]], [[False]]],
		'SNR': [[[0.0]], [[0.0]]],
		'ANTENNA1': [0, 0],
		'FIELD_ID': [0, 0],
		'SPECTRAL_WINDOW_ID': [0, 0],
		'TIME': [100.0, 110.0]
	}, {
		'TIME': {'QuantumUnits': ['s']}
	})

	result = qa.measure_calibration_table(path, factory, qa.Budget(30))

	temporal = result['temporal_stability']

	assert temporal['status'] == 'COMPLETE'

	assert temporal['metrics']['max_adjacent_parameter_change'][
		'max'
	] == pytest.approx(0.5)

	assert result['parameter_units'] is None

	assert result['snr']['availability_status'] == 'ALL_ZERO_STORED_VALUES'

	assert result['snr']['value_counts']['zero'] == 2
	assert result['solutions']['valid_elements'] == 2


def test_frequency_resolved_table_does_not_claim_temporal_coverage(tmp_path):
	"""Do not misinterpret bandpass channel variation as temporal variation."""
	path = tmp_path / 'cal_1GC_test.B0'
	factory = FakeTableFactory()

	values = np.ones((2, 4, 2), dtype=np.complex64)

	factory.add(path, {
		'CPARAM': values,
		'FLAG': np.zeros(values.shape, dtype=bool),
		'ANTENNA1': [0, 0],
		'FIELD_ID': [0, 0],
		'SPECTRAL_WINDOW_ID': [0, 0],
		'TIME': [100.0, 110.0]
	}, {
		'TIME': {'QuantumUnits': ['s']}
	})

	result = qa.measure_calibration_table(path, factory, qa.Budget(30))

	assert result['status'] == 'COMPLETE'
	assert result['solutions']['valid_fraction'] == 1.0
	assert result['temporal_stability']['status'] == 'UNAVAILABLE'
	assert result['temporal_stability']['frequency_resolved_rows_omitted'] == 2
	
def test_logs_only_mode_does_not_open_scientific_main_tables(
		monkeypatch, measurement_set):
	"""Parser validation must not rescan scientific parameter arrays."""
	ms, factory = measurement_set

	(ms.parent / 'project_info.json').write_text(json.dumps({
		'working_ms': ms.name,
		'band': 'L',
		'target_ms': []
	}))

	(ms.parent / 'casa-task.log').write_text(
		'gaincal expected=2 attempted=2 succeeded=2\n'
	)

	def forbidden_measurement(*args, **kwargs):
		"""Reject accidental full scientific-array measurements."""
		raise AssertionError('Full scientific measurement was invoked')

	monkeypatch.setattr(
		qa, 'measure_measurement_set', forbidden_measurement
	)

	monkeypatch.setattr(
		qa, 'measure_calibration_table', forbidden_measurement
	)

	config = SimpleNamespace(
		BAND='L',
		CAL_1GC_BAD_FREQS=[],
		CAL_1GC_BL_FREQS=[]
	)

	report = qa.generate_report(
		ms.parent,
		configuration=config,
		table_factory=factory,
		max_seconds=30,
		logs_only=True
	)

	assert report['measurement_mode'] == 'LOGS_ONLY'
	assert report['status'] == 'PARTIAL'

	assert report['coverage']['measurement_sets_discovered'] == 1
	assert report['coverage']['measurement_sets_measured'] == 0
	assert report['coverage']['calibration_tables_measured'] == 0

	assert report['summary']['log_diagnostics']['solver_intervals'][
		'succeeded_sum'
	] == 2

	assert not report['diagnostic_errors']

	assert report['observation']['working_ms_spectral_windows'][0][
		'channel_count'
	] == 2
	
		

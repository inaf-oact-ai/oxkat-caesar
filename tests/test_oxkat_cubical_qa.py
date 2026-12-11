"""Tests for deterministic CubiCal configuration and log diagnostics."""

import pytest
from types import SimpleNamespace
import numpy as np

from oxkat_cubical_qa import (
	parse_cubical_log,
	parse_cubical_parset,
	parse_flagging_summary,
)

from oxkat_scientific_qa_common import Budget

from oxkat_cubical_qa import (
	NativePopulation,
	measure_native_parameter,
	summarize_supported_statistic,
	summarize_solver_chunks,
)


PARSET = """
[data]
column = DATA
time-chunk = 36
freq-chunk = 1024

[out]
mode = sc
column = CORRECTED_DATA
apply-solver-flags = True

[model]
list = MODEL_DATA

[weight]
column = WEIGHT_SPECTRUM

[sol]
jones = K
min-bl = 100.0
stall-quorum = 0.99

[bbc]
load-from =
save-to = {out[name]}-BBC-field_{sel[field]}.parmdb
compute-2x2 = False
apply-2x2 = False

[JONES-TEMPLATE]
type = complex-2x2

[g]
time-int = 1

[de]
dd-term = 1

[k]
type = f-slope
time-int = 4
freq-int = 1024
max-iter = 50
diag-only = 1
ref-ant = None
save-to = delaycal_test.parmdb
"""


LOG = """
INFO - main | Using CubiCal version 1.6.0.
INFO - main | mode: SolveAndCorrect
INFO - data_handler | MS contains 1 spectral windows
INFO - data_handler | 61 antennas, 204960 rows, 1/1 DDIDs, 112 timeslots, 4 corrs
INFO - ms_tile | applying solvable baseline cutoff deselects 2520 rows
INFO - ms_tile | applying solvable baseline cutoff deselects 1400 rows
ERROR - casa_db_adaptor | Gaintables cannot be written in Python 3 mode due to current casacore implementation issues
INFO - gain_machine | will compute & save suggested baseline-based corrections (BBCs)
INFO - main | Cannot use TBB threading (check your installation). Reverting to workqueue parallelization
INFO - wisdom | Total peak memory usage estimated at 87.55GiB: 34.83% of total system memory.
INFO - param_db | dimensions of K:gain are 1,112,1024,61,2,2
INFO - param_db | dimensions of K:phase are 1,28,1,61,2
INFO - param_db | dimensions of K:delay are 1,28,1,61,2
INFO - param_db | dimensions of BBC are 1024,61,61,2,2
INFO - main | Time taken for SolveAndCorrect: 551.374978 seconds
INFO - main | Flagging stats: FLAG:0.00% legacy:45.54% cubical:0.00% DESEL:1.91% IN:46.30% NEW:0.00% OUT:45.54%
INFO - main | summary stats for {chi2:.3f}:
          D0T0F0 D0T1F0 D0T2F0 D0T3F0
D0T0F0    1.081  1.082  1.080  1.078
INFO - main | completed successfully
"""


def test_parse_effective_cubical_parset():
	"""Only declared active terms represent the executed calibration."""
	result = parse_cubical_parset(PARSET)

	assert result['status'] == 'COMPLETE'
	assert result['data']['column'] == 'DATA'
	assert result['output']['column'] == 'CORRECTED_DATA'
	assert result['output']['apply-solver-flags'] is True

	assert len(result['active_jones_terms']) == 1

	term = result['active_jones_terms'][0]

	assert term['label'] == 'K'
	assert term['options']['type'] == 'f-slope'
	assert term['options']['time-int'] == 4
	assert term['options']['freq-int'] == 1024
	assert term['options']['ref-ant'] is None

	assert result['bbc']['save-to'] == '{out[name]}-BBC-field_{sel[field]}.parmdb'


def test_multiple_active_terms():
	"""Support alternative scientific configurations without fixed term names."""
	text = """
[sol]
jones = G, K

[g]
type = complex-2x2

[k]
type = f-slope
"""

	result = parse_cubical_parset(text)

	assert [term['label'] for term in result['active_jones_terms']] == ['G', 'K']


def test_missing_active_term_section():
	"""Report partial configuration instead of inventing missing options."""
	result = parse_cubical_parset('[sol]\njones = G, K\n[g]\ntime-int = 2\n')

	assert result['status'] == 'PARTIAL'
	assert result['missing_jones_sections'] == ['K']


def test_cubical_processing_log():
	"""Extract the principal historical scientific processing diagnostics."""
	result = parse_cubical_log(LOG)

	assert result['status'] == 'COMPLETE'
	assert result['version'] == '1.6.0'

	assert result['execution']['completed_successfully'] is True
	assert result['execution']['mode'] == 'SolveAndCorrect'
	assert result['execution']['solve_seconds'] == pytest.approx(551.374978)

	assert result['observation']['antennas'] == 61
	assert result['observation']['rows'] == 204960
	assert result['observation']['timeslots'] == 112

	assert result['flagging']['reported_percent']['legacy'] == 45.54
	assert result['flagging']['reported_percent']['NEW'] == 0.0

	selection = result['calibration_selection']

	assert selection['reported_deselected_rows'] == 3920
	assert selection['reported_deselected_row_fraction'] == pytest.approx(3920 / 204960)

	assert result['native_parameters']['K:gain']['grid_elements'] == 27983872
	assert result['native_parameters']['K:phase']['grid_elements'] == 3416

	assert len(result['chunk_chi2']) == 4
	assert result['chunk_chi2'][0]['label'] == 'D0T0F0'
	assert result['chunk_chi2'][0]['value'] == pytest.approx(1.081)

	assert result['resources']['estimated_peak_memory_gib'] == 87.55
	assert result['resources']['tbb_fallback_reported'] is True

	assert result['casa_export']['status'] == 'UNAVAILABLE'
	assert result['bbc']['suggested_corrections_reported'] is True

	# Known CASA export limitations are not native execution failures.
	assert result['error_count'] == 0


def test_invalid_flagging_percentages():
	"""Reject percentages outside their valid numerical domain."""
	result = parse_flagging_summary(
		'FLAG:0% legacy:45% cubical:0% DESEL:1% IN:46% NEW:101% OUT:45%'
	)

	assert result['status'] == 'INCONSISTENT'
	assert result['invalid_categories'] == ['NEW']


def test_missing_flagging_categories():
	"""Distinguish unavailable categories from genuine zero values."""
	result = parse_flagging_summary('legacy:45% NEW:0%')

	assert result['status'] == 'PARTIAL'
	assert 'OUT' in result['missing_categories']
	assert 'OUT' not in result['reported_percent']


def test_duplicate_flagging_categories():
	"""Do not silently treat duplicate reported categories as consistent."""
	result = parse_flagging_summary('NEW:0% NEW:10%')

	assert result['status'] == 'INCONSISTENT'
	assert result['duplicate_categories'] == ['NEW']


def test_incomplete_execution_log():
	"""A truncated log must not establish successful completion."""
	result = parse_cubical_log(
		'INFO - main | mode: SolveAndCorrect\n'
	)

	assert result['status'] == 'PARTIAL'
	assert result['execution']['completed_successfully'] is False
	assert result['flagging'] is None


def test_preserve_other_errors():
	"""Retain unexpected error records independently of completion."""
	result = parse_cubical_log(LOG + '\nERROR - other | unexpected diagnostic error\n')

	assert result['error_count'] == 1
	assert 'unexpected diagnostic error' in result['errors'][0]


def test_bounded_details():
	"""Enforce bounded details while preserving evidence counts."""
	result = parse_cubical_log(LOG, max_details=1)

	assert result['status'] == 'PARTIAL'
	assert result['details_truncated'] is True

	assert len(result['native_parameters']) == 1
	assert result['native_parameter_count'] == 4

	assert len(result['chunk_chi2']) == 1
	assert result['chunk_chi2_count'] == 4
	
@pytest.mark.parametrize('completion_line', [
	'INFO - main | completed successfully',
	'INFO      16:56:08 - main               [1.9/7.3 13.0/50.6 0.0Gb] completed successfully',
	'INFO      16:56:08 - main               | completed successfully',
	'INFO      16:56:08 - main               completed successfully',
	'\x1b[1;37;42mINFO      \x1b[0m16:56:08 - main [1.9/7.3 13.0/50.6 0.0Gb] completed successfully',
])
def test_cubical_completion_log_formats(completion_line):
	"""Recognize successful completion with supported logger prefixes."""
	text = LOG.replace(
		'INFO - main | completed successfully',
		completion_line
	)

	result = parse_cubical_log(text)
	execution = result['execution']

	assert result['status'] == 'COMPLETE'
	assert execution['completed_successfully'] is True
	assert execution['completion_status'] == 'SUCCESS_REPORTED'
	assert execution['completion_evidence'].endswith('completed successfully')


@pytest.mark.parametrize('completion_line', [
	'INFO - worker | completed successfully',
	'INFO - main | tile completed successfully',
	'INFO - main | not completed successfully',
	'INFO - main | completed successfully? unconfirmed',
	'ERROR - main | completed successfully',
	'completed successfully',
])
def test_reject_ambiguous_completion_messages(completion_line):
	"""Unrelated or ambiguous messages must not confirm execution success."""
	text = LOG.replace(
		'INFO - main | completed successfully',
		completion_line
	)

	result = parse_cubical_log(text)
	execution = result['execution']

	assert result['status'] == 'PARTIAL'
	assert execution['completed_successfully'] is False
	assert execution['completion_status'] == 'UNCONFIRMED'
	assert execution['completion_evidence'] is None
	
def test_native_population_accounting():
	"""Distinguish omitted, masked, non-finite and finite native elements."""
	population = NativePopulation()

	array = np.ma.array(
		[1.0, 0.0, np.nan, 4.0],
		mask=[False, False, False, True]
	)

	population.add(6, array)

	result = population.result()

	assert result['grid_elements'] == 6
	assert result['retained_elements'] == 4
	assert result['omitted_grid_elements'] == 2
	assert result['masked_elements'] == 1
	assert result['nonfinite_unmasked_elements'] == 1
	assert result['valid_elements'] == 2
	assert result['zero_elements'] == 1
	assert result['accounting_consistent'] is True


def test_complex_zero_has_no_phase():
	"""A structural complex zero must not contribute an artificial phase."""
	population = NativePopulation()

	population.add(3, np.ma.array([1j, 0j, -1j]))

	result = population.result()

	assert result['zero_elements'] == 1
	assert result['amplitudes']['count'] == 3
	assert result['complex_phase']['count'] == 2


def test_native_matrix_population_separation():
	"""Measure diagonal active terms separately from structural zeros."""
	slices = {}

	for corr1 in range(2):
		for corr2 in range(2):
			values = np.ones(2, dtype=np.complex64) if corr1 == corr2 else np.zeros(2, dtype=np.complex64)

			slices[(None, corr1, corr2)] = SimpleNamespace(
				array=np.ma.array(values),
				grid=[np.array([100.0, 200.0])],
			)

	parameter = SimpleNamespace(
		name='K:gain',
		dtype=np.complex64,
		shape=[2, 2, 2],
		axis_labels=['freq', 'corr1', 'corr2'],
		interpolation_axes=[0],
		grid=[
			np.array([100.0, 200.0]),
			np.array(['x', 'y']),
			np.array(['x', 'y']),
		],
		_array_slices=slices,
	)

	result = measure_native_parameter(parameter, Budget(10))

	assert result['measurement']['grid_elements'] == 8
	assert result['measurement']['valid_elements'] == 8

	diagonal = result['populations']['diagonal']
	off_diagonal = result['populations']['off_diagonal']

	assert diagonal['amplitudes']['mean'] == 1.0
	assert diagonal['zero_elements'] == 0

	assert off_diagonal['zero_elements'] == 4
	assert off_diagonal['complex_phase']['count'] == 0

	assert result['axis_coverage']['freq']['fully_available_coordinates'] == 2


def test_native_compressed_frequency_coordinates():
	"""Preserve omitted native frequency coordinates without interpolation."""
	parameter = SimpleNamespace(
		name='K:delay',
		dtype=np.float32,
		shape=[3],
		axis_labels=['freq'],
		interpolation_axes=[0],
		grid=[np.array([100.0, 200.0, 300.0])],
		_array_slices={
			(None,): SimpleNamespace(
				array=np.ma.array([0.1, 0.3]),
				grid=[np.array([100.0, 300.0])],
			),
		},
	)

	result = measure_native_parameter(parameter, Budget(10))

	assert result['measurement']['valid_elements'] == 2
	assert result['measurement']['omitted_grid_elements'] == 1
	assert result['axis_coverage']['freq']['coordinates_without_valid_elements'] == 1
	assert result['physical_unit_verified'] is False
	assert result['quantiles']['count'] == 2


def test_supported_statistical_population():
	"""Exclude unsupported cells without treating zeros as missing generally."""
	record = np.array(
		[(0.0, 0), (1.0, 10), (3.0, 20)],
		dtype=[('chi2', 'f8'), ('chi2n', 'i4')]
	)

	result = summarize_supported_statistic(record, 'chi2')

	assert result['cell_count'] == 3
	assert result['supported_cell_count'] == 2
	assert result['unsupported_cell_count'] == 1
	assert result['contributing_count_sum'] == 30
	assert result['stored_value_statistics']['mean'] == 2.0


def test_inconsistent_historical_convergence_statistics():
	"""Reject the historically observed expanded-grid convergence mismatch."""
	record = np.zeros(4, dtype=[
		('num_solutions', 'i4'),
		('num_converged', 'i4'),
		('frac_converged', 'f8'),
		('iters', 'i4'),
	])

	record['num_solutions'] = [9, 9, 9, 1]
	record['num_converged'] = [36864, 36864, 36864, 4096]
	record['frac_converged'] = 4096.0
	record['iters'] = [16, 16, 16, 15]

	result = summarize_solver_chunks(record)
	convergence = result['convergence']

	assert convergence['status'] == 'INCONSISTENT_REPORTED_STATISTICS'
	assert convergence['reported_num_solutions'] == 28
	assert convergence['reported_num_converged'] == 114688
	assert convergence['inconsistent_chunk_count'] == 4
	assert convergence['verified_convergence_fraction'] is None
	assert convergence['fraction_valid'] is False


def test_valid_reported_convergence_is_not_verified_convergence():
	"""A numerically valid reported fraction is not independent verification."""
	record = np.array(
		[(10, 9, 0.9)],
		dtype=[
			('num_solutions', 'i4'),
			('num_converged', 'i4'),
			('frac_converged', 'f8'),
		]
	)

	result = summarize_solver_chunks(record)

	assert result['convergence']['status'] == 'REPORTED_STATISTICS_AVAILABLE'
	assert result['convergence']['verified_convergence_fraction'] is None
		

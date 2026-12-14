"""Tests for deterministic WSClean execution diagnostics."""

import pytest

from oxkat_wsclean_qa import (
	parse_duration,
	parse_wsclean_commands,
	parse_wsclean_log,
)


TIMINGS = (
	'Inversion: 00:05:20.726012, '
	'prediction: 00:03:10.110952, '
	'deconvolution: 00:08:14.771949'
)


def test_minor_iteration_limited_deconvolution():
	"""Historical 2GC terminal messages must not imply convergence."""
	text = '\n'.join((
		'Stopped on peak 42.51 uJy, because the minor-loop threshold was reached. Continuing cleaning after inversion/prediction round.',
		'P14: Sub-image 14 finished its deconvolution iteration.',
		'1 / 16 sub-images finished: Continue next major iteration.',
		'Stopped on peak -23.92 uJy, because maximum number of iterations was reached.',
		'4 / 16 sub-images finished, but nr. of iterations reached at least once: Deconvolution finished.',
		'6 major iterations were performed.',
		TIMINGS,
	))

	result = parse_wsclean_log(text)

	assert result['status'] == 'COMPLETE'
	assert result['major_iterations'] == 6

	assert result['parallel_subimages']['total'] == 16
	assert result['parallel_subimages']['finished_at_terminal_summary'] == 4

	assert result['minor_loop_threshold_events'] == 1
	assert result['minor_iteration_limit_events'] == 1

	assert result['termination']['reason'] == 'MINOR_ITERATION_LIMIT'
	assert result['termination']['global_convergence_established'] is False

	assert result['timing_seconds']['inversion'] == pytest.approx(320.726012)
	assert result['timing_seconds']['prediction'] == pytest.approx(190.110952)
	assert result['timing_seconds']['deconvolution'] == pytest.approx(494.771949)


def test_major_iteration_limit():
	"""Recognize the iteration limit observed during live FLAG testing."""
	text = '\n'.join((
		'Maximum number of major iterations reached.',
		'20 major iterations were performed.',
		TIMINGS,
	))

	result = parse_wsclean_log(text)

	assert result['termination']['reason'] == 'MAJOR_ITERATION_LIMIT'
	assert result['major_iterations'] == 20
	assert result['termination']['global_convergence_established'] is False


def test_minor_loop_threshold_is_not_global_completion():
	"""Do not classify an intermediate minor-loop event as convergence."""
	result = parse_wsclean_log(
		'Stopped on peak 42.51 uJy, because the minor-loop threshold was reached. '
		'Continuing cleaning after inversion/prediction round.'
	)

	assert result['status'] == 'PARTIAL'
	assert result['termination']['reason'] == 'UNKNOWN'
	assert result['minor_loop_threshold_events'] == 1


def test_individual_subimage_iteration_is_not_global_completion():
	"""Recognize individual iteration messages as non-terminal evidence."""
	result = parse_wsclean_log(
		'P14: Sub-image 14 finished its deconvolution iteration.'
	)

	assert result['termination']['reason'] == 'UNKNOWN'


def test_all_subimages_finished():
	"""Keep reported completion distinct from independent convergence."""
	result = parse_wsclean_log(
		'16 / 16 sub-images finished: Deconvolution finished.\n'
		'6 major iterations were performed.\n'
		+ TIMINGS
	)

	assert result['termination']['reason'] == 'ALL_SUBIMAGES_FINISHED'
	assert result['termination']['global_convergence_established'] is False


def test_nonparallel_threshold_completion():
	"""Identify an explicit non-parallel reported threshold stop."""
	result = parse_wsclean_log(
		'Stopped on peak 1.0 uJy, because the threshold was reached.\n'
		'6 major iterations were performed.\n'
		+ TIMINGS
	)

	assert result['termination']['reason'] == 'THRESHOLD_REACHED'
	assert result['termination']['reported_threshold_completion'] is True
	assert result['termination']['global_convergence_established'] is False


def test_iteration_limit_takes_precedence():
	"""An isolated threshold record must not override terminal iteration limits."""
	result = parse_wsclean_log(
		'Stopped on peak 1.0 uJy, because the threshold was reached.\n'
		'4 / 16 sub-images finished, but nr. of iterations reached at least once: Deconvolution finished.'
	)

	assert result['termination']['reason'] == 'MINOR_ITERATION_LIMIT'
	assert result['termination']['reported_threshold_completion'] is False


@pytest.mark.parametrize('value', ['abc', '00:99:00', '00:00:99'])
def test_invalid_timing(value):
	"""Reject malformed durations instead of silently reporting false timings."""
	with pytest.raises(ValueError):
		parse_duration(value)


def test_parse_generated_wsclean_commands():
	"""Extract comparable DATA and CORRECTED_DATA imaging configurations."""
	text = """
# Pre-calibration
wsclean -name /tmp/test_datamask -data-column DATA -size 10240 10240 -weight briggs -0.3 -fits-mask /tmp/mask0.fits -niter 80000 -join-channels input.ms | tee data.log
# Post-calibration
wsclean -name /tmp/test_pcalmask -data-column CORRECTED_DATA -size 10240 10240 -weight briggs -0.3 -fits-mask /tmp/mask0.fits -niter 80000 -join-channels input.ms | tee corrected.log
"""

	commands = parse_wsclean_commands(text)

	assert len(commands) == 2

	before, after = commands

	assert before['data_column'] == 'DATA'
	assert after['data_column'] == 'CORRECTED_DATA'

	assert before['options']['size'] == ['10240', '10240']
	assert before['options']['weight'] == ['briggs', '-0.3']
	assert before['options']['niter'] == '80000'

	assert before['options']['fits-mask'] == after['options']['fits-mask']
	assert 'join-channels' in before['switches']

	assert 'tee' not in before['command_tokens']


def test_natural_weighting():
	"""Support weighting modes without a Briggs robust parameter."""
	result = parse_wsclean_commands(
		'wsclean -weight natural -niter 100 input.ms'
	)

	assert result[0]['options']['weight'] == 'natural'
	assert result[0]['options']['niter'] == '100'


def test_command_count_budget():
	"""Bound the number of generated application commands."""
	with pytest.raises(ValueError):
		parse_wsclean_commands(
			'wsclean input.ms\nwsclean input.ms',
			max_commands=1
		)
		
def test_major_iteration_limit_preserves_last_subimage_progress():
	"""Preserve FLAG progress without inventing terminal subimage completion."""

	text = '\n'.join((
		'0 / 16 sub-images finished: Continue next major iteration.',
		'2 / 16 sub-images finished: Continue next major iteration.',
		'0 / 16 sub-images finished.',
		'Maximum number of major iterations was reached: not continuing deconvolution.',
		'20 major iterations were performed.',
		TIMINGS,
	))

	result = parse_wsclean_log(text)

	assert result['status'] == 'COMPLETE'
	assert result['major_iterations'] == 20

	subimages = result['parallel_subimages']

	assert subimages['total'] == 16
	assert subimages['finished_at_last_reported_summary'] == 0
	assert subimages['finished_at_terminal_summary'] is None

	termination = result['termination']

	assert termination['reason'] == 'MAJOR_ITERATION_LIMIT'
	assert termination['global_convergence_established'] is False
	assert termination['reported_threshold_completion'] is False


def test_last_subimage_progress_preserves_explicit_terminal_summary():
	"""Retain both progress and actual terminal subimage measurements."""

	text = '\n'.join((
		'1 / 16 sub-images finished: Continue next major iteration.',
		'4 / 16 sub-images finished, but nr. of iterations reached at least once: Deconvolution finished.',
		'6 major iterations were performed.',
		TIMINGS,
	))

	result = parse_wsclean_log(text)

	subimages = result['parallel_subimages']

	assert subimages['finished_at_last_reported_summary'] == 4
	assert subimages['finished_at_terminal_summary'] == 4

	assert result['termination']['reason'] == 'MINOR_ITERATION_LIMIT'
	assert result['termination']['global_convergence_established'] is False		

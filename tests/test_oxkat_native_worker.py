"""Tests for bounded private native scientific product inspection."""

import pickle

import numpy as np
import pytest

from oxkat_cubical_qa import (
	copy_native_input,
	run_native_measurement,
)

from oxkat_scientific_qa_common import Budget, QALimitError


def test_native_copy_preserves_source(tmp_path):
	"""Private scientific inspection must not change its source."""
	source = tmp_path / 'source.parmdb'
	destination = tmp_path / 'private.parmdb'

	source.write_bytes(b'original trusted native data')

	copy_native_input(source, destination, 1024, Budget(10))

	assert destination.read_bytes() == source.read_bytes()
	assert destination.stat().st_mtime_ns == source.stat().st_mtime_ns

	destination.write_bytes(b'private modification')

	assert source.read_bytes() == b'original trusted native data'


def test_native_copy_rejects_symlink(tmp_path):
	"""Do not follow a native product symlink."""
	source = tmp_path / 'source'
	link = tmp_path / 'link'

	source.write_bytes(b'data')
	link.symlink_to(source)

	with pytest.raises(ValueError):
		copy_native_input(link, tmp_path / 'private', 1024, Budget(10))


def test_native_copy_size_budget(tmp_path):
	"""Reject an oversized native product before copying it."""
	source = tmp_path / 'source'
	source.write_bytes(b'1234567890')

	with pytest.raises(QALimitError):
		copy_native_input(source, tmp_path / 'private', 4, Budget(10))


def test_native_statistics_worker(tmp_path):
	"""Exercise the actual isolated worker using a trusted synthetic pickle."""
	dtype = []

	for name in ('dv2', 'dr2', 'chi2', 'initchi2'):
		dtype.extend([(name, 'f8'), (name + 'n', 'i4')])

	projection = np.zeros((2, 2), dtype=dtype)

	for name in ('dv2', 'dr2', 'chi2', 'initchi2'):
		projection[name] = 1.0
		projection[name + 'n'] = 10

	chunks = np.zeros((1, 1), dtype=[
		('num_solutions', 'i4'),
		('num_converged', 'i4'),
		('frac_converged', 'f8'),
	])

	chunks['num_solutions'] = 1
	chunks['num_converged'] = 1
	chunks['frac_converged'] = 1.0

	source = tmp_path / 'test.stats.pickle'

	with source.open('wb') as stream:
		pickle.dump((projection, projection, projection, chunks), stream)

	original = source.read_bytes()

	result = run_native_measurement(
		source, 'statistics', Budget(30),
		max_seconds=20,
	)

	assert result['status'] == 'COMPLETE'
	assert source.read_bytes() == original

	assert result['projections']['chanant']['statistics']['chi2']['supported_cell_count'] == 4
	assert result['chunks']['convergence']['verified_convergence_fraction'] is None

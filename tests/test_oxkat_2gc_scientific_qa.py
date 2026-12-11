"""Tests for deterministic 2GC scientific report aggregation."""

import json

from oxkat_2gc_scientific_qa import generate_2gc_report
from oxkat_scientific_qa_common import serialize_report


def test_missing_products_produce_unavailable_report(tmp_path):
	"""Missing scientific evidence must not imply scientific acceptance."""
	report = generate_2gc_report(
		tmp_path,
		target='test',
		target_ms='test.ms',
		max_seconds=10,
	)

	assert report['producer']['stage'] == '2GC'
	assert report['status'] == 'UNAVAILABLE'
	assert report['diagnostic_errors']

	payload = serialize_report(report)

	assert json.loads(payload)['status'] == 'UNAVAILABLE'


def test_independent_native_diagnostic_failures(tmp_path):
	"""One native product failure must not suppress other diagnostics."""
	gain_dir = tmp_path / 'GAINTABLES'
	cubical_dir = gain_dir / 'delaycal_test.cc'

	cubical_dir.mkdir(parents=True)

	(gain_dir / 'delaycal_test.parmdb').write_bytes(b'trusted synthetic primary database')
	(cubical_dir / 'test-BBC-field_0.parmdb').write_bytes(b'trusted synthetic BBC database')
	(cubical_dir / 'test.stats.pickle').write_bytes(b'trusted synthetic statistics')

	def native_reader(path, kind, budget):
		"""Simulate independent native product availability."""
		if path.name == 'delaycal_test.parmdb':
			raise RuntimeError('Synthetic database reader failure')

		if kind == 'statistics':
			return {
				'status': 'COMPLETE',
				'projections': {},
				'chunks': {
					'chunk_count': 1,
					'fields': {},
					'convergence': {'status': 'UNAVAILABLE'},
					'initial_final_comparisons': {},
				},
			}

		return {
			'status': 'COMPLETE',
			'parameter_count': 1,
			'parameters': {},
		}

	report = generate_2gc_report(
		tmp_path,
		target='test',
		target_ms='test.ms',
		native_reader=native_reader,
		max_seconds=10,
	)

	calibration = report['summary']['calibration']

	assert report['status'] == 'PARTIAL'
	assert calibration['native_parameters']['status'] == 'UNAVAILABLE'
	assert calibration['solver_statistics']['status'] == 'COMPLETE'
	assert calibration['baseline_based_corrections']['status'] == 'COMPLETE'


def test_external_historical_primary_database(tmp_path):
	"""Support historical native products outside immutable result directories."""
	results = tmp_path / 'results'
	results.mkdir()

	primary = tmp_path / 'historical.parmdb'
	primary.write_bytes(b'trusted historical database')

	def native_reader(path, kind, budget):
		"""Verify the explicit historical native database input."""
		assert path == primary
		assert kind == 'database'

		return {
			'status': 'COMPLETE',
			'parameter_count': 1,
			'parameters': {},
		}

	report = generate_2gc_report(
		results,
		target='test',
		target_ms='test.ms',
		primary_db_path=primary,
		native_reader=native_reader,
		max_seconds=10,
	)

	assert report['summary']['calibration']['native_parameters']['status'] == 'COMPLETE'
	assert report['provenance']['primary_database']['external_standalone_input'] is True
	assert primary.read_bytes() == b'trusted historical database'

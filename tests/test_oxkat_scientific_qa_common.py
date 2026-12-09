"""Tests for common deterministic scientific QA infrastructure."""

import json
import math

import numpy as np
import pytest

import oxkat_scientific_qa_common as qa

from scientific_qa_test_support import (
	FakeTable,
	FakeTableFactory,
	measurement_set,
)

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
	
def test_compaction_preserves_provenance_and_coverage():
	"""Detailed diagnostic omission must preserve primary evidence."""
	report = {
		'status': 'COMPLETE',
		'summary': {
			'measurement_sets': [{
				'row_coverage': 1.0,
				'all_samples': {
					'total': 100,
					'flagged': 48,
					'unflagged': 52,
					'flagged_fraction': 0.48,
				},
			}],
		},
		'coverage': {
			'measurement_sets': 'COMPLETE',
		},
		'provenance': {
			'source_report': {
				'sha256': 'a' * 64,
			},
		},
		'diagnostic_errors': [],
		'limitations': [],
		'diagnostics': {
			'large_detail': 'x' * 10000,
		},
	}

	payload = qa.serialize_report(report, max_bytes=2048)
	document = json.loads(payload)

	assert len(payload) <= 2048

	assert document['status'] == 'PARTIAL'
	assert document['summary'] == report['summary']
	assert document['coverage'] == report['coverage']
	assert document['provenance'] == report['provenance']
	assert document['diagnostic_errors'] == []

	assert document['diagnostics']['details_omitted'] is True

	assert document['report_compaction']['omitted_sections'] == [
		'large_detail',
	]

	assert document['report_compaction']['original_report_size_bytes'] > 2048

	# Serialization must not mutate its input report.
	assert report['status'] == 'COMPLETE'
	assert report['limitations'] == []
	assert 'report_compaction' not in report
	assert 'large_detail' in report['diagnostics']


def test_stage_specific_compaction_precedes_common_fallback():
	"""A stage may preserve useful details through a custom policy."""
	report = {
		'status': 'COMPLETE',
		'summary': {'measurement': 0.48},
		'limitations': [],
		'diagnostics': {
			'useful_detail': {'count': 10},
			'verbose_examples': 'x' * 10000,
		},
	}

	def compact_details(document, original_size):
		"""Remove only the verbose stage-specific examples."""
		document['diagnostics'].pop('verbose_examples')
		document['status'] = 'PARTIAL'

		document['report_compaction'] = {
			'original_report_size_bytes': original_size,
			'omitted_examples': True,
		}

		return document

	document = json.loads(qa.serialize_report(
		report,
		max_bytes=1024,
		compact_details=compact_details,
	))

	assert document['summary'] == report['summary']
	assert document['diagnostics']['useful_detail'] == {'count': 10}
	assert 'verbose_examples' not in document['diagnostics']
	assert document['report_compaction']['omitted_examples'] is True

	assert 'verbose_examples' in report['diagnostics']


def test_common_fallback_preserves_original_envelope():
	"""An insufficient custom compaction must not damage the fallback."""
	report = {
		'status': 'COMPLETE',
		'summary': {'measurement': 0.48},
		'limitations': [],
		'diagnostics': {
			'detail_a': 'x' * 10000,
			'detail_b': 'y' * 10000,
		},
	}

	def compact_details(document, original_size):
		"""Remove some details but leave the document oversized."""
		document['diagnostics'].pop('detail_a')
		return document

	document = json.loads(qa.serialize_report(
		report,
		max_bytes=1024,
		compact_details=compact_details,
	))

	assert document['summary'] == report['summary']

	assert document['report_compaction']['omitted_sections'] == [
		'detail_a',
		'detail_b',
	]


def test_oversized_primary_summary_fails_closed():
	"""Never silently truncate scientifically important summary values."""
	report = {
		'status': 'COMPLETE',
		'summary': {'large_measurement': 'x' * 10000},
		'limitations': [],
		'diagnostics': {},
	}

	with pytest.raises(qa.QALimitError):
		qa.serialize_report(report, max_bytes=1024)


def test_atomic_writer_preserves_existing_report_on_failure(tmp_path):
	"""Failed serialization must not replace a previously published file."""
	destination = tmp_path / 'scientific_qa.json'
	destination.write_bytes(b'{"previous":true}\n')

	def failed_serializer(report):
		"""Simulate a scientific report exceeding its resource budget."""
		raise qa.QALimitError('Synthetic report size limit')

	with pytest.raises(qa.QALimitError):
		qa.write_report(
			{},
			destination,
			serializer=failed_serializer,
		)

	assert destination.read_bytes() == b'{"previous":true}\n'

	assert not list(tmp_path.glob('.scientific-qa-*.tmp'))	
	
	
def test_published_report_status_reflects_compaction(tmp_path):
	"""Read the actual serialized status rather than in-memory status."""
	report = {
		'status': 'COMPLETE',
		'summary': {'measurement': 0.48},
		'limitations': [],
		'diagnostics': {
			'large_detail': 'x' * 10000,
		},
	}

	destination = tmp_path / 'scientific_qa.json'

	def bounded_serializer(document):
		"""Force detailed diagnostic compaction for this test."""
		return qa.serialize_report(document, max_bytes=1024)

	size = qa.write_report(
		report,
		destination,
		serializer=bounded_serializer,
	)

	assert size <= 1024
	assert report['status'] == 'COMPLETE'
	assert qa.read_published_report_status(destination) == 'PARTIAL'


@pytest.mark.parametrize('status', [
	'COMPLETE',
	'PARTIAL',
	'UNAVAILABLE',
])
def test_read_valid_published_report_status(tmp_path, status):
	"""Accept all supported diagnostic report statuses."""
	destination = tmp_path / 'scientific_qa.json'

	destination.write_text(json.dumps({'status': status}))

	assert qa.read_published_report_status(destination) == status


@pytest.mark.parametrize('document', [
	{},
	{'status': None},
	{'status': 'SUCCESS'},
	{'status': 'ACCEPTABLE'},
])
def test_invalid_published_report_status(tmp_path, document):
	"""Reject missing or unsupported diagnostic report statuses."""
	destination = tmp_path / 'scientific_qa.json'

	destination.write_text(json.dumps(document))

	with pytest.raises(ValueError):
		qa.read_published_report_status(destination)	

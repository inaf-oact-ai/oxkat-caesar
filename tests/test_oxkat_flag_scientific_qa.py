"""Tests for deterministic FLAG scientific QA aggregation."""

import json
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

import oxkat_flag_scientific_qa as qa
import oxkat_scientific_qa_common as qa_common
from oxkat_scientific_qa_common import Budget


def make_image_product(kind, identifier):
	"""Build a synthetic imaging product with quantitative diagnostics."""
	return {
		'product_id': identifier,
		'source_name': identifier + '.fits',
		'product_kind': kind,
		'imaging_family': 'datablind',
		'is_mask': kind == 'initial_cleaning_mask',
		'image': {
			'width': 10240,
			'height': 10240,
			'sample_step': 10,
			'bunit': 'JY/BEAM',
		},
		'statistics': {
			'sampled_pixel_count': 1048576,
			'finite_sample_count': 1048576,
			'nan_fraction_sample': 0.0,
			'robust_rms_sample': 0.00002,
			'median_sample': 0.0,
		},
		'previews': [{
			'kind': 'overview',
			'file': 'all/preview_' + identifier + '__overview.png',
			'sample_bounds': [0, 0, 1024, 1024],
			'stretch': {'method': 'asinh_percentile'},
		}],
	}


def make_image_qa():
	"""Construct a representative imaging QA document."""
	restored = make_image_product('mfs_restored_image', 'restored')

	restored['source_finding'] = {
		'status': 'complete',
		'algorithm': 'BANE+AEGEAN',
		'rms': {
			**make_image_product('bane_rms_map', 'rms'),
			'statistics': {
				'median_sample': 0.000016,
				'robust_rms_sample': 0.000001,
			},
		},
		'sources': {
			'component_count': 100,
			'island_count': 80,
			'flux_unit_peak': 'Jy/beam',
			'flux_unit_integrated': 'Jy',
			'brightest_components': [
				{'peak_flux': float(i)}
				for i in range(10, 0, -1)
			],
		},
	}

	return {
		'schema': qa.IMAGE_QA_SCHEMA,
		'products': [
			restored,
			make_image_product('mfs_residual', 'residual'),
			make_image_product('initial_cleaning_mask', 'mask'),
			make_image_product('spectral_plane_or_other', 'spectral'),
		],
		'errors': [],
		'source_finding_summary': {
			'requested': True,
			'attempted': 1,
			'completed': 1,
			'unavailable': 0,
		},
		'preview_storage': {
			'retention_profile': 'selected',
			'generated_png_count': 20,
			'selected_files': [
				'selected/preview_restored__overview.png',
				'selected/preview_residual__overview.png',
				'selected/preview_mask__overview.png',
				'selected/preview_rms__overview.png',
			],
		},
	}


def write_tricolour_log(path):
	"""Write a complete synthetic Tricolour flagging summary."""
	path.write_text(
		'tricolour - timestamp INFO - BEGINNING OF FLAG SUMMARY\n'
		'tricolour - timestamp INFO - Per antenna:\n'
		'tricolour - timestamp INFO - m000: 80.285%, original 73.915%\n'
		'tricolour - timestamp INFO - m037: 100.000%, original 100.000%\n'
		'tricolour - timestamp INFO - Per scan:\n'
		'tricolour - timestamp INFO - 2: 48.302%, original 31.192%\n'
		'tricolour - timestamp INFO - Per field:\n'
		'tricolour - timestamp INFO - target-A: 48.302%, original 31.192%\n'
		'tricolour - timestamp INFO - Per baseline:\n'
		'tricolour - timestamp INFO - m000&m037: 100.0%, original 100.0%\n'
		'tricolour - timestamp INFO - END OF FLAG SUMMARY\n',
		encoding='utf-8'
	)


def write_flag_wsclean_log(path):
	"""Write a representative iteration-limited FLAG WSClean diagnostic."""

	path.write_text(
		'Stopped on peak 42.51 uJy, because the minor-loop threshold was reached. '
		'Continuing cleaning after inversion/prediction round.\n'
		'0 / 16 sub-images finished.\n'
		'Maximum number of major iterations was reached: not continuing deconvolution.\n'
		'20 major iterations were performed.\n'
		'Inversion: 00:05:20.726012, '
		'prediction: 00:03:10.110952, '
		'deconvolution: 02:30:15.619086\n',
		encoding='utf-8',
	)

def test_tricolour_flagging_summary(tmp_path):
	"""Preserve reported fractions and previously unavailable antennas."""
	path = tmp_path / 'tricolour.log'
	write_tricolour_log(path)

	diagnostics = qa.parse_tricolour_log(path, Budget(10))
	summary = qa.summarize_tricolour(diagnostics, 'target-A')

	assert diagnostics['status'] == 'COMPLETE'
	assert summary['status'] == 'COMPLETE'

	measurement = summary['target_measurements'][0]

	assert measurement['original_flagged_fraction'] == pytest.approx(0.31192)
	assert measurement['final_flagged_fraction'] == pytest.approx(0.48302)
	assert measurement['flagged_fraction_change'] == pytest.approx(0.17110)

	assert measurement['fraction_of_originally_unflagged_removed'] == pytest.approx(
		0.17110 / (1.0 - 0.31192)
	)

	antenna = summary['antenna_diagnostics'][0]

	assert antenna['originally_fully_flagged'] == ['m037']
	assert antenna['finally_fully_flagged'] == ['m037']


def test_tricolour_unphysical_fraction_is_not_accepted(tmp_path):
	"""Reject physically invalid diagnostic fractions."""
	path = tmp_path / 'tricolour.log'

	path.write_text(
		'BEGINNING OF FLAG SUMMARY\n'
		'Per field:\n'
		'target-A: 120.0%, original 20.0%\n'
		'END OF FLAG SUMMARY\n',
		encoding='utf-8'
	)

	result = qa.parse_tricolour_log(path, Budget(10))

	assert result['status'] == 'PARTIAL'
	assert result['invalid_record_count'] == 1
	assert result['summaries'][0]['fields'] == []


def test_tricolour_incomplete_summary(tmp_path):
	"""Do not classify an interrupted log summary as complete."""
	path = tmp_path / 'tricolour.log'

	path.write_text(
		'BEGINNING OF FLAG SUMMARY\n'
		'Per field:\n'
		'target-A: 40.0%, original 20.0%\n',
		encoding='utf-8'
	)

	result = qa.parse_tricolour_log(path, Budget(10))

	assert result['status'] == 'PARTIAL'
	assert result['complete_summary_count'] == 0


def test_imaging_scientific_summary():
	"""Retain principal measurements and associate selected PNGs."""
	result = qa.summarize_imaging(make_image_qa())

	assert result['status'] == 'COMPLETE'
	assert result['product_count'] == 4
	assert result['principal_product_count'] == 3
	assert result['other_product_count'] == 1

	assert result['missing_required_product_kinds'] == []

	source_finding = result['source_finding'][0]

	assert source_finding['rms']['statistics']['median_sample'] == 0.000016
	assert source_finding['rms']['statistics']['robust_rms_sample'] == 0.000001
	assert source_finding['sources']['component_count'] == 100
	assert len(source_finding['sources']['brightest_components']) == 3

	visual = result['visual_evidence']

	assert visual['selected_count'] == 4
	assert visual['associated_selected_count'] == 4
	assert visual['visual_contents_inspected'] is False

	assert any(
		record['relative_path'] == 'results/previews/selected/preview_rms__overview.png'
		for record in visual['selected_previews']
	)


def test_historical_image_qa_without_family_metadata():
	"""Accept the earlier v2 report without inventing imaging families."""
	document = make_image_qa()

	for product in document['products']:
		product.pop('imaging_family', None)

	result = qa.summarize_imaging(document)

	assert result['status'] == 'COMPLETE'
	assert result['imaging_families'] is None
	assert result['imaging_selection'] is None


def test_missing_residual_is_partial():
	"""An absent principal diagnostic must reduce coverage."""
	document = make_image_qa()

	document['products'] = [
		product for product in document['products']
		if product['product_kind'] != 'mfs_residual'
	]

	result = qa.summarize_imaging(document)

	assert result['status'] == 'PARTIAL'
	assert result['missing_required_product_kinds'] == ['mfs_residual']


def test_unknown_image_schema_rejected():
	"""Do not silently interpret an unsupported report schema."""
	document = make_image_qa()
	document['schema'] = 'unknown-schema'

	with pytest.raises(ValueError):
		qa.summarize_imaging(document)


def test_complete_flag_report(tmp_path, monkeypatch):
	"""Verify the integrated report without requiring a real MS scan."""
	results = tmp_path / 'results'
	results.mkdir()

	target_ms = 'science-target-A.ms'
	(results / target_ms).mkdir()

	(results / 'project_info.json').write_text(json.dumps({
		'band': 'L',
		'target_names': ['target-A'],
	}))

	write_tricolour_log(results / 'tricolour.log')

	write_flag_wsclean_log(results / 'oxk_WSDBL348.log')

	preview_dir = results / 'previews'
	preview_dir.mkdir()

	(preview_dir / 'image_qa.json').write_text(json.dumps(make_image_qa()))

	measurement = {
		'path': target_ms,
		'status': 'COMPLETE',
		'rows_total': 100,
		'rows_processed': 100,
		'row_coverage': 1.0,
		'all_samples': {
			'total': 1000,
			'flagged': 480,
			'unflagged': 520,
			'flagged_fraction': 0.48,
		},
		'cross_correlations': {
			'total': 900,
			'flagged': 380,
			'unflagged': 520,
			'flagged_fraction': 380 / 900,
		},
	}

	measure = Mock(return_value=(measurement, {}))

	monkeypatch.setattr(qa, 'measure_measurement_set', measure)

	report = qa.generate_flag_report(
		results,
		target='target-A',
		target_ms=target_ms,
		configuration=SimpleNamespace(
			WSC_GAIN=0.1,
			WSC_MULTISCALE=True,
			WSC_STOPNEGATIVE=False,
		),
		table_factory=Mock(),
		max_seconds=10,
	)

	assert report['producer']['stage'] == 'FLAG'
	assert report['status'] == 'COMPLETE'
	assert report['measurement_mode'] == 'FULL'
	assert report['diagnostic_errors'] == []

	assert report['configuration']['WSC_STOPNEGATIVE'] is False
	assert report['summary']['measurement_sets'][0]['all_samples']['flagged_fraction'] == 0.48

	assert report['summary']['flagging']['target_measurements'][0]['final_flagged_fraction'] == pytest.approx(0.48302)

	assert report['summary']['imaging']['status'] == 'COMPLETE'
	
	# Complete diagnostic coverage must not imply scientific convergence.
	termination = report['summary']['processing_termination']['datablind']

	assert termination['status'] == 'COMPLETE'
	assert termination['major_iterations'] == 20
	assert termination['parallel_subimages']['total'] == 16
	assert termination['parallel_subimages']['finished_at_last_reported_summary'] == 0

	assert termination['termination']['reason'] == 'MAJOR_ITERATION_LIMIT'
	assert termination['termination']['global_convergence_established'] is False

	assert report['coverage']['processing_termination'] == {
		'datablind': 'COMPLETE',
	}

	log_path = results / 'oxk_WSDBL348.log'

	assert report['provenance']['wsclean_datablind']['source'] == log_path.name
	assert report['provenance']['wsclean_datablind']['sha256'] == qa.hashlib.sha256(
		log_path.read_bytes()
	).hexdigest()
		
	assert report['provenance']['image_qa']['schema'] == qa.IMAGE_QA_SCHEMA

	assert report['provenance']['image_qa']['external_standalone_input'] is False

	# Verify the actual source JSON digest, rather than only testing
	# whether a provenance field was populated.
	import hashlib

	expected_digest = hashlib.sha256(
		(preview_dir / 'image_qa.json').read_bytes()
	).hexdigest()

	assert report['provenance']['image_qa']['sha256'] == expected_digest	

	assert report['coverage']['measurement_sets'] == 'COMPLETE'
	assert report['coverage']['visual_contents_inspected'] is False

	measure.assert_called_once()

	destination = tmp_path / 'scientific_qa.json'

	qa.write_report(report, destination)

	assert json.loads(destination.read_text()) == report


def test_missing_diagnostics_do_not_crash_report(tmp_path, monkeypatch):
	"""Unavailable diagnostics must remain explicit in the final report."""
	measure = Mock(side_effect=RuntimeError('Unavailable MS'))

	monkeypatch.setattr(qa, 'measure_measurement_set', measure)

	report = qa.generate_flag_report(
		tmp_path,
		target='target-A',
		target_ms='target-A.ms',
		table_factory=Mock(),
		max_seconds=10,
	)

	assert report['status'] == 'UNAVAILABLE'
	assert report['diagnostic_errors']
	assert report['summary']['measurement_sets'] == []
	assert report['summary']['imaging']['status'] == 'UNAVAILABLE'


@pytest.mark.parametrize('name', [
	'../target.ms',
	'/tmp/target.ms',
	'target.txt',
	'',
	None,
])
def test_invalid_target_ms_identity(name):
	"""Reject paths instead of explicit published MS identities."""
	with pytest.raises(ValueError):
		qa.validate_ms_name(name)
		
def test_visibility_group_summary_is_bounded():
	"""Retain the most flagged measured groups with omission accounting."""
	section = {
		'group_count': 10,
		'returned_group_count': 8,
		'omitted_group_count': 2,
		'groups': [
			{
				'id': index,
				'name': 'antenna-%d' % index,
				'total': 100,
				'flagged': index * 10,
				'unflagged': 100 - index * 10,
				'flagged_fraction': index / 10,
			}
			for index in range(8)
		],
	}

	summary = qa.summarize_visibility_groups(section)

	assert summary['group_count'] == 10
	assert summary['available_group_record_count'] == 8
	assert summary['returned_group_count'] == qa.MAX_SUMMARY_GROUPS
	assert summary['omitted_group_count'] == 5

	assert [item['id'] for item in summary['groups']] == [
		7, 6, 5, 4, 3,
	]

	assert len(section['groups']) == 8


def test_visibility_group_summary_excludes_unmeasured_groups():
	"""Do not rank groups without measured visibility denominators."""
	section = {
		'group_count': 2,
		'groups': [
			{
				'id': 0,
				'total': 0,
				'flagged_fraction': None,
			},
			{
				'id': 1,
				'total': 100,
				'flagged_fraction': 0.5,
			},
		],
	}

	summary = qa.summarize_visibility_groups(section)

	assert summary['group_count'] == 2
	assert summary['returned_group_count'] == 1
	assert summary['omitted_group_count'] == 1
	assert summary['groups'][0]['id'] == 1


def test_measurement_set_summary_preserves_spectral_coverage():
	"""Preserve measured spectral and polarization coverage after compaction."""
	channels = {
		'channel_count': 8,
		'observed_channel_count': 8,
		'fully_flagged_channel_count': 2,
		'fully_flagged_channel_ranges': [[0, 1]],
		'channel_width_sum_with_unflagged_samples_hz': 6.0e6,
		'flagged_fraction_quantiles': [0.1, 0.2, 0.3, 0.5, 1.0],
		'quantile_percentiles': [0, 25, 50, 75, 100],
	}

	polarizations = [{
		'correlation_index': 0,
		'casa_correlation_type': 9,
		'total': 100,
		'flagged': 40,
		'unflagged': 60,
		'flagged_fraction': 0.4,
	}]

	measurement = {
		'path': 'target-A.ms',
		'status': 'COMPLETE',
		'row_coverage': 1.0,
		'data_descriptions': [{
			'status': 'COMPLETE',
			'data_description_id': 0,
			'spectral_window_id': 1,
			'polarization_id': 0,
			'row_coverage': 1.0,
			'cross_correlation_channels': channels,
			'cross_correlation_polarizations': polarizations,
		}],
	}

	summary = qa.summarize_measurement_set(measurement)

	group = summary['data_descriptions'][0]

	assert group['spectral_window_id'] == 1
	assert group['cross_correlation_channels'] == channels
	assert group['cross_correlation_polarizations'] == polarizations
	assert group['row_coverage'] == 1.0


def test_flag_compaction_preserves_scientific_measurements():
	"""Keep independent FLAG measurements and provenance in a compact report."""
	report = {
		'producer': {
			'application': 'oxkat',
			'stage': 'FLAG',
		},
		'status': 'COMPLETE',
		'limitations': [],
		'diagnostic_errors': [],
		'coverage': {
			'measurement_sets': 'COMPLETE',
			'imaging': 'COMPLETE',
		},
		'provenance': {
			'image_qa': {
				'source': 'image_qa.json',
				'sha256': 'a' * 64,
			},
		},
		'summary': {
			'measurement_sets': [{
				'row_coverage': 1.0,
				'data_descriptions': [{
					'cross_correlation_channels': {
						'fully_flagged_channel_count': 10,
					},
				}],
			}],
			'imaging': {
				'status': 'COMPLETE',
			},
		},
		'diagnostics': {
			'tricolour': 'x' * 10000,
			'measurement_sets': 'y' * 10000,
		},
	}

	document = json.loads(
		qa_common.serialize_report(report, max_bytes=2048)
	)

	assert document['status'] == 'PARTIAL'
	assert document['coverage'] == report['coverage']
	assert document['summary'] == report['summary']
	assert document['provenance'] == report['provenance']

	assert document['report_compaction']['omitted_sections'] == [
		'measurement_sets',
		'tricolour',
	]		
	
def test_flag_imaging_termination_requires_unique_log(tmp_path):
	"""Do not select an arbitrary log from an ambiguous diagnostic inventory."""

	write_flag_wsclean_log(tmp_path / 'oxk_WSDBL001.log')
	write_flag_wsclean_log(tmp_path / 'oxk_WSDBL002.log')

	with pytest.raises(ValueError, match='exactly one'):
		qa.measure_flag_imaging_termination(tmp_path, Budget(10))


def test_flag_imaging_termination_rejects_missing_log(tmp_path):
	"""Missing imaging diagnostics must not establish termination."""

	with pytest.raises(ValueError, match='exactly one'):
		qa.measure_flag_imaging_termination(tmp_path, Budget(10))


def test_flag_imaging_termination_rejects_symlink(tmp_path):
	"""Never inspect a symlink as an authoritative published diagnostic."""

	source = tmp_path / 'external.log'
	write_flag_wsclean_log(source)

	(tmp_path / 'oxk_WSDBL001.log').symlink_to(source)

	with pytest.raises(ValueError):
		qa.measure_flag_imaging_termination(tmp_path, Budget(10))


def test_flag_imaging_termination_preserves_partial_measurement(tmp_path):
	"""An interrupted imaging log cannot establish global termination."""

	path = tmp_path / 'oxk_WSDBL348.log'

	path.write_text(
		'Stopped on peak 42.51 uJy, because the minor-loop threshold was reached.\n'
		'1 / 16 sub-images finished: Continue next major iteration.\n',
		encoding='utf-8',
	)

	measurement, provenance = qa.measure_flag_imaging_termination(
		tmp_path, Budget(10)
	)

	assert measurement['status'] == 'PARTIAL'
	assert measurement['termination']['reason'] == 'UNKNOWN'
	assert measurement['termination']['global_convergence_established'] is False
	assert measurement['minor_loop_threshold_events'] == 1

	assert provenance['source'] == path.name


def test_flag_imaging_termination_preserves_source_fingerprint(tmp_path):
	"""Bind the scientific termination measurement to its original bytes."""

	path = tmp_path / 'oxk_WSDBL348.log'
	write_flag_wsclean_log(path)

	measurement, provenance = qa.measure_flag_imaging_termination(
		tmp_path, Budget(10)
	)

	assert measurement['major_iterations'] == 20
	assert provenance['sha256'] == qa.hashlib.sha256(path.read_bytes()).hexdigest()
	assert provenance['external_standalone_input'] is False
		

"""Regression tests for family-specific scientific imaging diagnostics."""

import pytest

from oxkat_imaging_qa_common import (
	IMAGE_QA_SCHEMA,
	summarize_imaging_families,
	compare_imaging_families,
)


def make_product(family, kind, rms=1.0, width=1024):
	"""Construct a principal scientific image diagnostic."""
	return {
		'product_id': family + '-' + kind,
		'source_name': family + '-' + kind + '.fits',
		'product_kind': kind,
		'imaging_family': family,
		'image': {
			'width': width,
			'height': 1024,
			'bunit': 'JY/BEAM',
			'sample_step': 10,
		},
		'statistics': {
			'robust_rms_sample': rms,
		},
	}


def make_qa(products):
	"""Construct a compatible imaging QA report."""
	return {
		'schema': IMAGE_QA_SCHEMA,
		'products': products,
		'errors': [],
	}


def test_family_completeness_is_independent():
	"""A product from another image family cannot satisfy a missing role."""
	qa = make_qa([
		make_product('datamask', 'mfs_restored_image'),
		make_product('pcalmask', 'mfs_restored_image'),
		make_product('pcalmask', 'mfs_residual'),
	])

	required = {
		'datamask': ('mfs_restored_image', 'mfs_residual'),
		'pcalmask': ('mfs_restored_image', 'mfs_residual'),
	}

	result = summarize_imaging_families(qa, required)

	assert result['status'] == 'PARTIAL'
	assert result['families']['datamask']['status'] == 'PARTIAL'
	assert result['families']['pcalmask']['status'] == 'COMPLETE'

	assert result['families']['datamask']['missing_required_product_kinds'] == ['mfs_residual']


def test_descriptive_image_comparison():
	"""Compare matching image statistics without asserting equivalence."""
	qa = make_qa([
		make_product('datamask', 'mfs_restored_image', rms=2.0),
		make_product('pcalmask', 'mfs_restored_image', rms=1.5),
	])

	imaging = summarize_imaging_families(qa, {})

	result = compare_imaging_families(imaging, 'datamask', 'pcalmask')
	product = result['products']['mfs_restored_image']

	assert product['status'] == 'DESCRIPTIVE_COMPARISON'
	assert product['metrics']['robust_rms_sample']['relative_change'] == pytest.approx(-0.25)

	assert result['pixel_level_equivalence_established'] is False


def test_incompatible_image_dimensions():
	"""Do not establish comparison compatibility from product roles alone."""
	qa = make_qa([
		make_product('datamask', 'mfs_restored_image', width=1024),
		make_product('pcalmask', 'mfs_restored_image', width=2048),
	])

	imaging = summarize_imaging_families(qa, {})
	result = compare_imaging_families(imaging, 'datamask', 'pcalmask')

	assert result['products']['mfs_restored_image']['status'] == 'INCOMPATIBLE_OR_UNCONFIRMED'

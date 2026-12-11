"""Shared OXKAT imaging diagnostics and controlled image comparisons.

Summarize application-generated imaging QA without reading full FITS
arrays or independently establishing scientific acceptance.

Preserve image family identities and distinguish comparable scientific
measurements from quantities with incompatible image configurations.
"""

import math
from pathlib import Path


IMAGE_QA_SCHEMA = 'caesar.oxkat-image-previews.v2'
MAX_IMAGE_QA_BYTES = 16 * 1024 * 1024

REQUIRED_IMAGE_KINDS = (
	'mfs_restored_image',
	'mfs_residual',
	'initial_cleaning_mask',
)

SUMMARY_IMAGE_KINDS = (
	'mfs_dirty_image',
	'mfs_restored_image',
	'mfs_residual',
	'mfs_model',
	'mfs_point_spread_function',
	'mfs_primary_beam_corrected_image',
	'mfs_primary_beam_response',
	'mfs_weight_map',
	'initial_cleaning_mask',
	'refined_cleaning_mask',
)


def summarize_image_product(product):
	"""Preserve scientific measurements without copying preview arrays."""
	return {
		'product_id': product.get('product_id'),
		'source_name': product.get('source_name'),
		'product_kind': product.get('product_kind'),
		'imaging_family': product.get('imaging_family'),
		'is_mask': product.get('is_mask'),
		'image': product.get('image'),
		'statistics': product.get('statistics'),
	}

def summarize_source_finding(product):
	"""Retain quantitative BANE/Aegean measurements and their identity."""
	source_finding = product.get('source_finding')

	if not isinstance(source_finding, dict):
		return None

	result = {
		'product_id': product.get('product_id'),
		'source_name': product.get('source_name'),
		'imaging_family': product.get('imaging_family'),
		'status': source_finding.get('status'),
		'algorithm': source_finding.get('algorithm'),
		'duration_seconds': source_finding.get('duration_seconds'),
	}

	if result['status'] != 'complete':
		return result

	for name in ('background', 'rms'):
		diagnostic = source_finding.get(name)

		if isinstance(diagnostic, dict):
			result[name] = summarize_image_product(diagnostic)

	sources = source_finding.get('sources')

	if isinstance(sources, dict):
		result['sources'] = {
			key: sources.get(key)
			for key in (
				'component_count',
				'island_count',
				'flux_unit_peak',
				'flux_unit_integrated',
				'peak_flux',
				'integrated_flux',
			)
		}

		# The full brightest-component list remains in image_qa.json.
		result['sources']['brightest_components'] = sources.get('brightest_components', [])[:3]

	return result
	
	
def summarize_visual_evidence(image_qa):
	"""Associate selected PNGs with original scientific product roles.

	The catalog records available visual diagnostics, not visual inspection
	or verification of their actual retained artifact contents.
	"""
	storage = image_qa.get('preview_storage') or {}

	selected = {
		Path(name).name: name
		for name in storage.get('selected_files', [])
		if isinstance(name, str)
		and Path(name).parent.as_posix() == 'selected'
		and name.endswith('.png')
	}

	records = []

	def append_preview(product, preview, kind=None):
		"""Retain the scientific role of one individually selected preview."""
		filename = preview.get('file')

		if not isinstance(filename, str):
			return

		retained = selected.get(Path(filename).name)

		if retained is None:
			return

		records.append({
			'product_id': product.get('product_id'),
			'source_name': product.get('source_name'),
			'product_kind': product.get('product_kind'),
			'imaging_family': product.get('imaging_family'),
			'preview_kind': kind or preview.get('kind'),
			'relative_path': 'results/previews/' + retained,
			'sample_bounds': preview.get('sample_bounds'),
			'stretch': preview.get('stretch'),
		})

	for product in image_qa['products']:
		for preview in product.get('previews', []):
			append_preview(product, preview)

		source_finding = product.get('source_finding') or {}

		if source_finding.get('status') != 'complete':
			continue

		brightest = source_finding.get('brightest_source_preview') or {}

		if brightest.get('status') == 'complete':
			append_preview(product, brightest, kind='brightest_source')

		for name in ('background', 'rms'):
			diagnostic = source_finding.get(name) or {}

			# Associate derived BANE maps with the restored image family.
			diagnostic = dict(diagnostic)
			diagnostic['imaging_family'] = product.get('imaging_family')

			for preview in diagnostic.get('previews', []):
				append_preview(diagnostic, preview)

	return {
		'retention_profile': storage.get('retention_profile'),
		'generated_png_count': storage.get('generated_png_count'),
		'selected_count': len(selected),
		'associated_selected_count': len({
			record['relative_path'] for record in records
		}),
		'selected_previews': records,
		'visual_contents_inspected': False,
	}


def summarize_imaging(image_qa):
	"""Build a compact imaging summary from the existing imaging QA.

	Preserve all principal MFS products across imaging families.
	Detailed spectral products and preview arrays remain in image_qa.json.
	"""
	if image_qa.get('schema') != IMAGE_QA_SCHEMA:
		raise ValueError('Unsupported imaging QA schema')

	products = image_qa.get('products')

	if not isinstance(products, list) or not all(isinstance(item, dict) for item in products):
		raise ValueError('Invalid imaging QA product inventory')

	errors = image_qa.get('errors')

	if not isinstance(errors, list):
		raise ValueError('Invalid imaging QA error inventory')

	principal = [
		summarize_image_product(product)
		for product in products
		if product.get('product_kind') in SUMMARY_IMAGE_KINDS
	]

	available_kinds = {product['product_kind'] for product in principal}
	missing_kinds = sorted(set(REQUIRED_IMAGE_KINDS) - available_kinds)

	source_finding = []

	for product in products:
		summary = summarize_source_finding(product)

		if summary is not None:
			source_finding.append(summary)

	return {
		'status': (
			'COMPLETE' if not errors and not missing_kinds
			else 'PARTIAL' if principal else 'UNAVAILABLE'
		),
		'schema': image_qa['schema'],
		'product_count': len(products),
		'principal_product_count': len(principal),
		'other_product_count': len(products) - len(principal),
		'preview_error_count': len(errors),
		'missing_required_product_kinds': missing_kinds,
		'imaging_families': image_qa.get('imaging_families'),
		'imaging_selection': image_qa.get('imaging_selection'),
		'products': principal,
		'source_finding_summary': image_qa.get('source_finding_summary'),
		'source_finding': source_finding,
		'visual_evidence': summarize_visual_evidence(image_qa),
	}

def summarize_imaging_families(image_qa, required_families):
	"""Measure principal product availability independently for each family.

	The caller supplies the required product roles for its scientific
	stage. A product from another family cannot satisfy a missing role.
	"""
	# Reuse the existing schema and product inventory validation.
	imaging = summarize_imaging(image_qa)

	families = {}

	for product in imaging['products']:
		family = product.get('imaging_family')

		if not isinstance(family, str) or not family:
			continue

		record = families.setdefault(family, {
			'products': [],
			'product_count': 0,
		})

		record['products'].append(product)

	for product in image_qa['products']:
		family = product.get('imaging_family')

		if family in families:
			families[family]['product_count'] += 1

	for family, required in required_families.items():
		record = families.setdefault(family, {
			'products': [],
			'product_count': 0,
		})

		available = {product['product_kind'] for product in record['products']}

		record['required_product_kinds'] = sorted(required)
		record['missing_required_product_kinds'] = sorted(set(required) - available)

		record['status'] = (
			'UNAVAILABLE' if not record['products']
			else 'PARTIAL' if record['missing_required_product_kinds']
			else 'COMPLETE'
		)

	for record in families.values():
		record.setdefault('status', 'AVAILABLE')
		record['principal_product_count'] = len(record['products'])

	imaging['families'] = families

	# The original stage-wide missing-kind calculation is not sufficient
	# for a multi-family scientific stage.
	imaging.pop('missing_required_product_kinds', None)

	imaging['status'] = (
		'UNAVAILABLE' if not imaging['products']
		else 'PARTIAL' if imaging['preview_error_count']
			or any(families[name]['status'] != 'COMPLETE' for name in required_families)
		else 'COMPLETE'
	)

	return imaging


def find_unique_image_product(imaging, family, kind):
	"""Return a unique principal image product, or null if ambiguous."""
	record = imaging.get('families', {}).get(family, {})

	matches = [
		product for product in record.get('products', [])
		if product.get('product_kind') == kind
	]

	return matches[0] if len(matches) == 1 else None


def finite_number(value):
	"""Return a finite scientific scalar or null."""
	if isinstance(value, bool) or not isinstance(value, (int, float)):
		return None

	return float(value) if math.isfinite(value) else None


def compare_image_metric(before, after, metric):
	"""Compare one measured image statistic without assigning acceptance."""
	before = finite_number((before.get('statistics') or {}).get(metric))
	after = finite_number((after.get('statistics') or {}).get(metric))

	result = {
		'metric': metric,
		'before': before,
		'after': after,
		'absolute_change': None,
		'relative_change': None,
	}

	if before is not None and after is not None:
		result['absolute_change'] = after - before

		if before != 0:
			result['relative_change'] = (after - before) / abs(before)

	return result


def compare_imaging_families(imaging, before_family, after_family,
		before_command=None, after_command=None):
	"""Compare principal imaging diagnostics with explicit compatibility.

	Matching image dimensions and requested imaging settings are
	necessary but not sufficient for pixel-level scientific equivalence.

	The returned metric differences remain descriptive measurements
	unless the relevant beam and image support are independently verified.
	"""
	result = {
		'status': 'UNAVAILABLE',
		'before_family': before_family,
		'after_family': after_family,
		'configuration_comparison': {},
		'products': {},
		'pixel_level_equivalence_established': False,
		'limitations': [
			'Image statistics are sampled measurements.',
			'Matching image dimensions alone does not establish common sky coordinates.',
			'Identical requested imaging settings do not establish identical effective visibility support.',
			'Relative metric changes are descriptive and do not determine scientific acceptance.',
		],
	}

	if before_command is not None and after_command is not None:
		before = before_command.get('options', {})
		after = after_command.get('options', {})

		# Output names and data columns intentionally differ.
		ignored = {'name', 'data-column'}

		differences = {
			name: {'before': before.get(name), 'after': after.get(name)}
			for name in sorted(set(before) | set(after))
			if name not in ignored and before.get(name) != after.get(name)
		}

		switches_match = (
			set(before_command.get('switches', []))
			== set(after_command.get('switches', []))
		)

		result['configuration_comparison'] = {
			'status': 'MATCHING_RECOGNIZED_OPTIONS' if not differences and switches_match else 'DIFFERENT',
			'differences': differences,
			'recognized_switches_match': switches_match,
			'before_data_column': before_command.get('data_column'),
			'after_data_column': after_command.get('data_column'),
			'full_command_equivalence_established': False,
		}

	for kind in (
		'mfs_restored_image',
		'mfs_residual',
		'mfs_primary_beam_corrected_image',
	):
		before = find_unique_image_product(imaging, before_family, kind)
		after = find_unique_image_product(imaging, after_family, kind)

		if before is None or after is None:
			result['products'][kind] = {'status': 'UNAVAILABLE'}
			continue

		before_image = before.get('image') or {}
		after_image = after.get('image') or {}

		metadata_comparison = {}

		for name in ('width', 'height', 'bunit', 'sample_step'):
			left = before_image.get(name)
			right = after_image.get(name)

			metadata_comparison[name] = (
				None if left is None or right is None else left == right
			)

		compatible = all(value is True for value in metadata_comparison.values())

		result['products'][kind] = {
			'status': 'DESCRIPTIVE_COMPARISON' if compatible else 'INCOMPATIBLE_OR_UNCONFIRMED',
			'before_product_id': before.get('product_id'),
			'after_product_id': after.get('product_id'),
			'metadata_comparison': metadata_comparison,
			'metrics': {
				name: compare_image_metric(before, after, name)
				for name in ('robust_rms_sample', 'median_sample', 'nan_fraction_sample')
			},
		}

	if any(record['status'] == 'DESCRIPTIVE_COMPARISON' for record in result['products'].values()):
		result['status'] = 'PARTIAL'

	return result		

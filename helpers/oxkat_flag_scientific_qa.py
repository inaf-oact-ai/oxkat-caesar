"""Deterministic read-only scientific diagnostics for OXKAT FLAG.

Aggregate measured visibility flagging, Tricolour diagnostics and
application-generated imaging QA into a compact scientific report.

Scientific acceptance, preferred run selection and downstream
execution remain outside the application diagnostic layer.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import sys

from oxkat_scientific_qa_common import (
	Budget,
	DEFAULT_MAX_SECONDS,
	QALimitError,
	json_safe,
	measure_measurement_set,
	read_project_info,
	write_report,
	_diagnostic_error as diagnostic_error,
	read_published_report_status,	
)


SCHEMA_VERSION = '1.0'
DIAGNOSTIC_VERSION = '1.1'

IMAGE_QA_SCHEMA = 'caesar.oxkat-image-previews.v2'

MAX_IMAGE_QA_BYTES = 16 * 1024 * 1024
MAX_TRICOLOUR_LOG_BYTES = 32 * 1024 * 1024
MAX_TRICOLOUR_RECORDS = 100000

# Retain a small deterministic selection of poorly covered scientific
# groups in the primary summary, independently of detailed diagnostics.
MAX_SUMMARY_GROUPS = 5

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

TRICOLOUR_RECORD = re.compile(
	r'^\s*(?P<name>[^:]+):\s*'
	r'(?P<final>[0-9]+(?:\.[0-9]+)?)%,\s*'
	r'original\s+(?P<original>[0-9]+(?:\.[0-9]+)?)%\s*$'
)

TRICOLOUR_SCOPES = {
	'Per antenna:': 'antennas',
	'Per scan:': 'scans',
	'Per field:': 'fields',
	'Per baseline:': 'baselines',
}



def read_json_artifact(path, max_bytes):
	"""Read a bounded JSON object from an ordinary scientific artifact."""
	path = Path(path)

	if not path.is_file() or path.is_symlink():
		raise ValueError('Scientific JSON artifact is unavailable')

	if path.stat().st_size > max_bytes:
		raise QALimitError('Scientific JSON artifact exceeds supported size')

	with path.open('rb') as stream:
		payload = stream.read(max_bytes + 1)

	if len(payload) > max_bytes:
		raise QALimitError('Scientific JSON artifact exceeds supported size')

	document = json.loads(payload)

	if not isinstance(document, dict):
		raise ValueError('Scientific JSON artifact must contain an object')

	return document, hashlib.sha256(payload).hexdigest()


def read_flag_configuration(configuration):
	"""Capture effective imaging and FLAG-related scientific settings.

	Configuration values come from the active run-local OXKAT module,
	not from inferred defaults or requested parameter values alone.
	"""
	if configuration is None:
		return {}

	result = {}

	for name in sorted(vars(configuration)):
		if name != 'BAND' and not name.startswith(('WSC_', 'FLAG_', 'TRICOLOUR_', 'MASK_', 'CAL_1GC_')):
			continue

		value = getattr(configuration, name)

		try:
			value = json_safe(value)
		except TypeError:
			continue

		# Do not publish run-local filesystem paths in the QA report.
		if isinstance(value, str) and value.startswith('/'):
			continue

		result[name] = value

	return result


def validate_ms_name(name):
	"""Validate an explicit published Measurement Set identity."""
	if not isinstance(name, str) or Path(name).name != name or not name.endswith('.ms'):
		raise ValueError('Invalid target Measurement Set identity')

	return name


def summarize_visibility_groups(section):
	"""Preserve bounded representative scientific group coverage.

	Group records are selected by measured flagged fraction, not by
	assumed antenna quality or scientific importance.

	The number of omitted records includes omissions already made by
	the underlying Measurement Set diagnostic implementation.
	"""
	if not isinstance(section, dict):
		return None

	groups = section.get('groups', [])

	if not isinstance(groups, list):
		raise ValueError('Invalid visibility group inventory')

	observed = [
		item for item in groups
		if item.get('total', 0) > 0
		and item.get('flagged_fraction') is not None
	]

	selected = sorted(
		observed,
		key=lambda item: (-item['flagged_fraction'], item['id'])
	)[:MAX_SUMMARY_GROUPS]

	group_count = section.get('group_count', len(groups))

	return {
		'group_count': group_count,
		'available_group_record_count': len(groups),
		'returned_group_count': len(selected),
		'omitted_group_count': group_count - len(selected),
		'selection_method': 'highest_measured_flagged_fraction',
		'groups': selected,
	}


def summarize_data_description(measurement):
	"""Retain compact spectral and subgroup flagging measurements.

	Data-description identities are preserved so distinct spectral
	windows and polarization configurations are not combined.
	"""
	return {
		'status': measurement.get('status'),
		'data_description_id': measurement.get('data_description_id'),
		'spectral_window_id': measurement.get('spectral_window_id'),
		'polarization_id': measurement.get('polarization_id'),
		'rows_total': measurement.get('rows_total'),
		'rows_processed': measurement.get('rows_processed'),
		'row_coverage': measurement.get('row_coverage'),
		'flag_row_true_count': measurement.get('flag_row_true_count'),
		'all_samples': measurement.get('all_samples'),
		'cross_correlations': measurement.get('cross_correlations'),
		'cross_correlation_channels': measurement.get('cross_correlation_channels'),
		'cross_correlation_polarizations': measurement.get(
			'cross_correlation_polarizations', []
		),
		'cross_correlation_fields': summarize_visibility_groups(
			measurement.get('cross_correlation_fields')
		),
		'cross_correlation_antennas': summarize_visibility_groups(
			measurement.get('cross_correlation_antennas')
		),
		'cross_correlation_scans': summarize_visibility_groups(
			measurement.get('cross_correlation_scans')
		),
	}


def summarize_measurement_set(measurement):
	"""Retain independent final visibility and spectral coverage diagnostics."""
	return {
		'path': measurement['path'],
		'status': measurement['status'],
		'method': measurement.get('method'),
		'rows_total': measurement.get('rows_total'),
		'rows_processed': measurement.get('rows_processed'),
		'row_coverage': measurement.get('row_coverage'),
		'fields': measurement.get('fields'),
		'antenna_count': measurement.get('antenna_count'),
		'spectral_windows': measurement.get('spectral_windows', []),
		'all_samples': measurement.get('all_samples'),
		'cross_correlations': measurement.get('cross_correlations'),
		'data_descriptions': [
			summarize_data_description(item)
			for item in measurement.get('data_descriptions', [])
		],
	}


def parse_tricolour_log(path, budget):
	"""Extract explicitly reported before/after Tricolour flagging.

	The percentages are diagnostic quantities reported by Tricolour.
	They are not independent counts from the published Measurement Set.
	"""
	path = Path(path)

	if not path.is_file() or path.is_symlink():
		raise ValueError('Tricolour log is unavailable')

	if path.stat().st_size > MAX_TRICOLOUR_LOG_BYTES:
		raise QALimitError('Tricolour log exceeds supported size')

	summaries = []
	current = None
	scope = None
	record_count = 0
	invalid_record_count = 0
	bytes_read = 0

	with path.open('rb') as stream:
		for raw_line in stream:
			budget.check()

			bytes_read += len(raw_line)

			if bytes_read > MAX_TRICOLOUR_LOG_BYTES:
				raise QALimitError('Tricolour log exceeds supported size')

			line = raw_line.decode('utf-8', errors='replace').strip()

			# Remove the standard logging prefix without changing the
			# scientific entity name or reported numerical values.
			if ' INFO - ' in line:
				line = line.split(' INFO - ', 1)[1].strip()

			if line == 'BEGINNING OF FLAG SUMMARY':
				current = {
					'antennas': [],
					'scans': [],
					'fields': [],
					'baselines': [],
					'complete': False,
				}

				summaries.append(current)
				scope = None
				continue

			if line == 'END OF FLAG SUMMARY':
				if current is not None:
					current['complete'] = True

				current = None
				scope = None
				continue

			if current is None:
				continue

			if line in TRICOLOUR_SCOPES:
				scope = TRICOLOUR_SCOPES[line]
				continue

			if scope is None:
				continue

			match = TRICOLOUR_RECORD.fullmatch(line)

			if match is None:
				continue

			record_count += 1

			if record_count > MAX_TRICOLOUR_RECORDS:
				raise QALimitError('Too many Tricolour diagnostic records')

			original = float(match.group('original')) / 100.0
			final = float(match.group('final')) / 100.0

			if not 0 <= original <= 1 or not 0 <= final <= 1:
				invalid_record_count += 1
				continue

			current[scope].append({
				'name': match.group('name').strip(),
				'original_flagged_fraction': original,
				'final_flagged_fraction': final,
				'flagged_fraction_change': final - original,
				'fraction_of_originally_unflagged_removed': (
					(final - original) / (1.0 - original)
					if original < 1 and final >= original else None
				),
			})

	complete = [item for item in summaries if item['complete']]

	return {
		'status': (
			'COMPLETE'
			if summaries and len(complete) == len(summaries) and not invalid_record_count
			else 'PARTIAL' if summaries else 'UNAVAILABLE'
		),
		'source': path.name,
		'method': 'Tricolour-reported flagging summaries',
		'record_count': record_count,
		'invalid_record_count': invalid_record_count,
		'summary_count': len(summaries),
		'complete_summary_count': len(complete),
		'summaries': summaries,
	}


def summarize_tricolour(diagnostics, target):
	"""Retain target flagging and representative antenna diagnostics.

	Do not average antenna or baseline percentages into a dataset-wide
	flagging fraction: their denominators may differ.
	"""
	if not diagnostics:
		return {'status': 'UNAVAILABLE'}

	summaries = diagnostics.get('summaries', [])

	result = {
		'status': diagnostics['status'],
		'source': diagnostics['source'],
		'method': diagnostics['method'],
		'summary_count': len(summaries),
		'invalid_record_count': diagnostics['invalid_record_count'],
		'target': target,
		'target_measurements': [],
		'antenna_diagnostics': [],
	}

	for index, summary in enumerate(summaries):
		fields = [item for item in summary['fields'] if item['name'] == target]

		for item in fields:
			result['target_measurements'].append({
				'summary_index': index,
				'summary_complete': summary['complete'],
				**item,
			})

		antennas = summary['antennas']

		if antennas:
			result['antenna_diagnostics'].append({
				'summary_index': index,
				'antenna_count': len(antennas),
				'originally_fully_flagged': [
					item['name'] for item in antennas
					if item['original_flagged_fraction'] == 1
				],
				'finally_fully_flagged': [
					item['name'] for item in antennas
					if item['final_flagged_fraction'] == 1
				],
				'largest_flagging_increases': sorted(
					antennas,
					key=lambda item: (-item['flagged_fraction_change'], item['name'])
				)[:5],
				'highest_final_flagging': sorted(
					antennas,
					key=lambda item: (-item['final_flagged_fraction'], item['name'])
				)[:5],
			})

	if not result['target_measurements']:
		result['status'] = 'PARTIAL' if summaries else 'UNAVAILABLE'

	return result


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


def generate_flag_report(results, target, target_ms, configuration=None,
		image_qa_path=None, table_factory=None, max_seconds=DEFAULT_MAX_SECONDS):
	"""Generate the deterministic FLAG scientific QA report.

	The target and published MS identity are explicit. Standalone imaging
	QA may be supplied separately from immutable historical results.

	Independent diagnostic failures do not invalidate successfully
	published scientific processing products.
	"""
	results = Path(results)

	if not results.is_dir() or results.is_symlink():
		raise ValueError('Invalid scientific results directory')

	if not isinstance(target, str) or not target.strip():
		raise ValueError('Invalid science target identity')

	target_ms = validate_ms_name(target_ms)
	budget = Budget(max_seconds)

	errors = []
	limitations = [
		'Tricolour-reported fractions are distinct from independently measured FLAG OR FLAG_ROW counts.',
		'Partial Measurement Set measurements are not representative random samples.',
		'Imaging statistics are derived from strided pixel samples, not all original FITS pixels.',
		'Sampled extrema are not necessarily full-resolution image extrema.',
		'Robust RMS of a noise map measures spatial dispersion, not the typical local noise.',
		'Primary-beam correction can intentionally exclude regions and increase local noise.',
		'Mask coverage fraction is not established by mask extrema alone.',
		'Diagnostic preview availability does not establish visual inspection.',
		'Detailed spectral image products remain in the original imaging QA report. ',
		'Representative visibility group records are selected by highest measured flagged fraction and are not a representative statistical sample.',
		'Channel-width sums with unflagged samples describe nominal spectral coverage, not effective sensitivity.',		
	]

	report = {
		'schema_version': SCHEMA_VERSION,
		'producer': {
			'application': 'oxkat',
			'stage': 'FLAG',
			'diagnostic_name': 'scientific-qa',
			'diagnostic_version': DIAGNOSTIC_VERSION,
		},
		'status': 'COMPLETE',
		'measurement_mode': 'FULL',
		'configuration': read_flag_configuration(configuration),
		'observation': {
			'target': target,
			'target_ms': target_ms,
		},
		'coverage': {},
		'limitations': limitations,
		'diagnostic_errors': errors,
		'provenance': {},		
		'summary': {
			'measurement_sets': [],
			'flagging': {'status': 'UNAVAILABLE'},
			'imaging': {'status': 'UNAVAILABLE'},
			'source_finding': {},
			'visual_evidence': {},
		},
		'diagnostics': {},
	}

	summary = report['summary']
	diagnostics = report['diagnostics']

	# Collect inexpensive metadata, logs and previously generated
	# imaging measurements before the potentially expensive MS scan.
	try:
		project = read_project_info(results)
		report['observation']['band'] = project.get('band')
		report['observation']['target_names'] = project.get('target_names')
	except Exception as exc:
		errors.append(diagnostic_error('project_info.json', exc))

	if not report['configuration']:
		limitations.append('Effective scientific configuration is unavailable.')

	try:
		budget.check()

		tricolour = parse_tricolour_log(results / 'tricolour.log', budget)

		diagnostics['tricolour'] = tricolour
		summary['flagging'] = summarize_tricolour(tricolour, target)

	except Exception as exc:
		errors.append(diagnostic_error('tricolour.log', exc))

	try:
		budget.check()

		path = Path(image_qa_path) if image_qa_path is not None else results / 'previews' / 'image_qa.json'
		image_qa, digest = read_json_artifact(path, MAX_IMAGE_QA_BYTES)

		imaging = summarize_imaging(image_qa)

		summary['source_finding'] = {
			'execution_summary': imaging.pop('source_finding_summary'),
			'measurements': imaging.pop('source_finding'),
		}

		summary['visual_evidence'] = imaging.pop('visual_evidence')
		summary['imaging'] = imaging

		# Preserve compact source provenance independently of verbose
		# diagnostics, including when report compaction is necessary.
		report['provenance']['image_qa'] = {
			'source': 'image_qa.json',
			'sha256': digest,
			'schema': image_qa['schema'],
			'external_standalone_input': image_qa_path is not None,
		}

		diagnostics['image_qa'] = {
			**report['provenance']['image_qa'],
			'preview_errors': image_qa['errors'],
		}

	except Exception as exc:
		errors.append(diagnostic_error('image_qa.json', exc))

	try:
		budget.check()

		if table_factory is None:
			from pyrap.tables import table as table_factory

		print('INFO: FLAG scientific QA: measuring target MS ' + target_ms, file=sys.stderr, flush=True)

		measurement, _ = measure_measurement_set(
			results / target_ms, table_factory, budget
		)

		diagnostics['measurement_sets'] = [measurement]
		summary['measurement_sets'] = [summarize_measurement_set(measurement)]

	except Exception as exc:
		errors.append(diagnostic_error(target_ms, exc))

	# Diagnostic coverage is independent of scientific acceptance.
	ms_status = (
		summary['measurement_sets'][0]['status']
		if summary['measurement_sets'] else 'UNAVAILABLE'
	)

	report['coverage'] = {
		'measurement_sets': ms_status,
		'flagging_logs': summary['flagging']['status'],
		'imaging': summary['imaging']['status'],
		'source_finding': summary['source_finding'].get('execution_summary'),
		'effective_configuration_available': bool(report['configuration']),
		'visual_contents_inspected': False,
	}

	primary_statuses = (
		ms_status,
		summary['flagging']['status'],
		summary['imaging']['status'],
	)

	if all(status == 'UNAVAILABLE' for status in primary_statuses):
		report['status'] = 'UNAVAILABLE'
	elif errors or any(status != 'COMPLETE' for status in primary_statuses):
		report['status'] = 'PARTIAL'

	return report


def main():
	"""Run standalone or production FLAG scientific QA."""
	parser = argparse.ArgumentParser(description=__doc__)

	parser.add_argument('--results', required=True)
	parser.add_argument('--target', required=True)
	parser.add_argument('--target-ms', required=True)
	parser.add_argument('--output', required=True)
	parser.add_argument('--image-qa')
	parser.add_argument('--effective-config', action='store_true')
	parser.add_argument('--max-seconds', type=int, default=DEFAULT_MAX_SECONDS)

	args = parser.parse_args()
	configuration = None

	if args.effective_config:
		from oxkat import config as configuration

	report = generate_flag_report(
		args.results,
		target=args.target,
		target_ms=args.target_ms,
		configuration=configuration,
		image_qa_path=args.image_qa,
		max_seconds=args.max_seconds,
	)

	size = write_report(report, args.output)

	# Report the actual published status, including report compaction.
	published_status = read_published_report_status(args.output)

	print(
		'INFO: OXKAT FLAG scientific QA generated_status=%s, published_status=%s, bytes=%d'
		% (report['status'], published_status, size)
	)

if __name__ == '__main__':
	main()

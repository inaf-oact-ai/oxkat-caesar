"""Deterministic scientific QA for OXKAT second-generation calibration.

Aggregate effective configuration, native calibration measurements,
solver statistics, independently measured visibility flagging and
application-generated imaging diagnostics.

Diagnostic coverage is independent of scientific acceptance.
"""

import argparse
from pathlib import Path
import sys

from oxkat_scientific_qa_common import (
	Budget,
	DEFAULT_MAX_SECONDS,
	json_safe,
	measure_measurement_set,
	read_json_artifact,
	read_text_artifact,
	read_project_info,
	summarize_measurement_set,
	validate_ms_name,
	write_report,
	read_published_report_status,
	_diagnostic_error as diagnostic_error,
)

from oxkat_cubical_qa import (
	parse_cubical_parset,
	parse_cubical_log,
	run_native_measurement,
)

from oxkat_imaging_qa_common import (
	MAX_IMAGE_QA_BYTES,
	summarize_imaging_families,
	compare_imaging_families,
)

from oxkat_wsclean_qa import (
	parse_wsclean_commands,
	parse_wsclean_log,
)


SCHEMA_VERSION = '1.0'
DIAGNOSTIC_VERSION = '1.0'

MAX_LOG_BYTES = 32 * 1024 * 1024
MAX_CONFIG_BYTES = 1024 * 1024

REQUIRED_FAMILIES = {
	'datablind': (
		'mfs_restored_image',
		'initial_cleaning_mask',
	),
	'datamask': (
		'mfs_restored_image',
		'mfs_residual',
	),
	'pcalmask': (
		'mfs_restored_image',
		'mfs_residual',
		'refined_cleaning_mask',
	),
}


def require_unique_product(directory, pattern, directory_product=False):
	"""Resolve one unambiguous ordinary scientific product."""
	directory = Path(directory)

	if not directory.is_dir() or directory.is_symlink():
		raise ValueError('Invalid scientific product directory')

	matches = sorted(directory.glob(pattern))

	if len(matches) != 1:
		raise ValueError('Expected exactly one matching scientific product')

	product = matches[0]

	if product.is_symlink():
		raise ValueError('Unexpected scientific product symlink')

	valid = product.is_dir() if directory_product else product.is_file()

	if not valid:
		raise ValueError('Invalid scientific product type')

	return product


def read_effective_configuration(configuration):
	"""Preserve actual OXKAT scientific configuration where available."""
	if configuration is None:
		return {}

	result = {}

	for name in sorted(vars(configuration)):
		if name != 'BAND' and not name.startswith(('CAL_2GC_', 'WSC_', 'MAKEMASK_', 'MASK_')):
			continue

		try:
			value = json_safe(getattr(configuration, name))
		except TypeError:
			continue

		if isinstance(value, str) and value.startswith('/'):
			continue

		result[name] = value

	return result


def summarize_native_database(measurement):
	"""Preserve compact native calibration diagnostics independently of detail."""
	parameters = {}

	for name, parameter in measurement.get('parameters', {}).items():
		parameters[name] = {
			key: parameter.get(key)
			for key in (
				'dtype', 'shape', 'axes', 'grid', 'measurement',
				'populations', 'axis_coverage', 'antenna_coverage',
				'quantiles', 'unit', 'physical_unit_verified',
			)
		}

	return {
		'status': measurement['status'],
		'method': measurement.get('method'),
		'parameter_count': measurement.get('parameter_count'),
		'parameters': parameters,
		'diagnostic_errors': measurement.get('diagnostic_errors', []),
	}


def summarize_solver_statistics(measurement):
	"""Retain scientific solver summaries without complete chunk inventories."""
	chunks = measurement['chunks']

	return {
		'status': measurement['status'],
		'method': measurement.get('method'),
		'projections': measurement.get('projections'),
		'chunks': {
			'chunk_count': chunks['chunk_count'],
			'fields': chunks['fields'],
			'convergence': chunks['convergence'],
			'initial_final_comparisons': chunks['initial_final_comparisons'],
		},
	}


def choose_imaging_command(commands, family):
	"""Resolve the unique generated imaging command for one image family."""
	matches = [
		command for command in commands
		if isinstance(command.get('output_name'), str)
		and Path(command['output_name']).name.endswith('_' + family)
	]

	return matches[0] if len(matches) == 1 else None


def generate_2gc_report(results, target, target_ms, configuration=None,
		image_qa_path=None, primary_db_path=None, table_factory=None,
		max_seconds=DEFAULT_MAX_SECONDS, native_reader=run_native_measurement):
	"""Generate a bounded scientific 2GC report from trusted local products.

	The optional standalone inputs support immutable historical products
	with native calibration files retained outside the published directory.
	Production execution resolves its primary database from GAINTABLES.
	"""
	results = Path(results)

	if not results.is_dir() or results.is_symlink():
		raise ValueError('Invalid scientific results directory')

	if not isinstance(target, str) or not target.strip():
		raise ValueError('Invalid target identity')

	target_ms = validate_ms_name(target_ms)
	budget = Budget(max_seconds)

	errors = []

	report = {
		'schema_version': SCHEMA_VERSION,
		'producer': {
			'application': 'oxkat',
			'stage': '2GC',
			'diagnostic_name': 'scientific-qa',
			'diagnostic_version': DIAGNOSTIC_VERSION,
		},
		'status': 'COMPLETE',
		'measurement_mode': 'FULL',
		'observation': {
			'target': target,
			'target_ms': target_ms,
		},
		'configuration': {
			'oxkat': read_effective_configuration(configuration),
			'cubical': {'status': 'UNAVAILABLE'},
		},
		'coverage': {},
		'provenance': {},
		'limitations': [
			'Native parameter availability is not equivalent to solver convergence.',
			'Expanded complex gains are not independent fitted phase and delay parameters.',
			'Diagonal and off-diagonal complex gain populations have distinct scientific meanings.',
			'Native delay values use normalized frequency coordinates; physical conversion is unverified.',
			'Reported solver statistics are preserved without renormalization.',
			'Inconsistent reported convergence counters do not establish verified convergence.',
			'BBC suggestions are not necessarily applied corrections.',
			'Native visibility flagging categories are distinct from independent MS FLAG OR FLAG_ROW counts.',
			'Imaging statistics are derived from sampled pixels.',
			'Image comparisons do not independently establish identical effective visibility support.',
			'Iteration-limited deconvolution does not establish scientific threshold convergence.',
			'Visual evidence availability does not establish visual inspection.',
		],
		'diagnostic_errors': errors,
		'summary': {
			'measurement_sets': [],
			'calibration': {
				'processing': {'status': 'UNAVAILABLE'},
				'native_parameters': {'status': 'UNAVAILABLE'},
				'solver_statistics': {'status': 'UNAVAILABLE'},
				'baseline_based_corrections': {'status': 'UNAVAILABLE'},
			},
			'flagging': {'status': 'UNAVAILABLE'},
			'imaging': {'status': 'UNAVAILABLE'},
			'imaging_comparison': {'status': 'UNAVAILABLE'},
			'processing_termination': {},
			'source_finding': {},
			'visual_evidence': {},
		},
		'diagnostics': {},
	}

	summary = report['summary']
	calibration = summary['calibration']
	diagnostics = report['diagnostics']
	provenance = report['provenance']

	def read_text(path, key, max_bytes):
		"""Read and record provenance for a bounded diagnostic source."""
		budget.check()
		text, digest = read_text_artifact(path, max_bytes)

		provenance[key] = {
			'source': Path(path).name,
			'sha256': digest,
		}

		return text

	def measure_native(path, kind, key, external=False):
		"""Measure a trusted native product and retain its source identity."""
		budget.check()

		provenance[key] = {
			'source': path.name,
			'size_bytes': path.stat().st_size,
			'external_standalone_input': external,
		}

		return native_reader(path, kind, budget)

	# Observation metadata and inexpensive structured evidence first.
	try:
		project = read_project_info(results)

		report['observation']['band'] = project.get('band')
		report['observation']['target_names'] = project.get('target_names')

		if target not in project.get('target_names', []):
			raise ValueError('Requested target is absent from project metadata')

	except Exception as exc:
		errors.append(diagnostic_error('project_info.json', exc))

	gain_dir = results / 'GAINTABLES'
	cubical_dir = None

	try:
		cubical_dir = require_unique_product(gain_dir, 'delaycal_*.cc', directory_product=True)
	except Exception as exc:
		errors.append(diagnostic_error('CubiCal diagnostic directory', exc))

	if cubical_dir is not None:
		try:
			path = require_unique_product(cubical_dir, '*.parset')

			report['configuration']['cubical'] = parse_cubical_parset(
				read_text(path, 'cubical_parset', MAX_CONFIG_BYTES)
			)

		except Exception as exc:
			errors.append(diagnostic_error('CubiCal effective parset', exc))

		try:
			path = require_unique_product(cubical_dir, '*.log')

			processing = parse_cubical_log(read_text(path, 'cubical_log', MAX_LOG_BYTES))

			calibration['processing'] = processing
			summary['flagging'] = processing.get('flagging') or {'status': 'UNAVAILABLE'}

		except Exception as exc:
			errors.append(diagnostic_error('CubiCal processing log', exc))

	# Preserve generated imaging command options independently of the
	# actual image measurements and terminal processing conditions.
	commands = []

	try:
		commands = parse_wsclean_commands(read_text(
			results / 'submit_2GC_jobs.sh',
			'generated_execution_script',
			MAX_LOG_BYTES
		))

		diagnostics['imaging_commands'] = commands

	except Exception as exc:
		errors.append(diagnostic_error('submit_2GC_jobs.sh', exc))

	for family, pattern in (
		('datamask', 'oxk_WSDMA*.log'),
		('pcalmask', 'oxk_WSCMA*.log'),
	):
		try:
			path = require_unique_product(results, pattern)

			summary['processing_termination'][family] = parse_wsclean_log(
				read_text(path, 'wsclean_' + family, MAX_LOG_BYTES)
			)

		except Exception as exc:
			errors.append(diagnostic_error('WSClean ' + family, exc))
			summary['processing_termination'][family] = {'status': 'UNAVAILABLE'}

	try:
		budget.check()

		path = Path(image_qa_path) if image_qa_path is not None else results / 'previews' / 'image_qa.json'

		image_qa, digest = read_json_artifact(path, MAX_IMAGE_QA_BYTES)

		imaging = summarize_imaging_families(image_qa, REQUIRED_FAMILIES)

		summary['source_finding'] = {
			'execution_summary': imaging.pop('source_finding_summary'),
			'measurements': imaging.pop('source_finding'),
		}

		summary['visual_evidence'] = imaging.pop('visual_evidence')

		summary['imaging_comparison'] = compare_imaging_families(
			imaging, 'datamask', 'pcalmask',
			before_command=choose_imaging_command(commands, 'datamask'),
			after_command=choose_imaging_command(commands, 'pcalmask'),
		)

		# Avoid repeating the complete principal product list in the
		# report; each product is already represented in its family.
		imaging.pop('products', None)

		summary['imaging'] = imaging

		provenance['image_qa'] = {
			'source': path.name,
			'sha256': digest,
			'schema': image_qa['schema'],
			'external_standalone_input': image_qa_path is not None,
		}

	except Exception as exc:
		errors.append(diagnostic_error('image_qa.json', exc))

	# Native calibration products are independently measured through
	# isolated subprocesses. A failed product does not suppress others.
	try:
		path = Path(primary_db_path) if primary_db_path is not None else require_unique_product(gain_dir, 'delaycal_*.parmdb')

		measurement = measure_native(path, 'database', 'primary_database', external=primary_db_path is not None)

		calibration['native_parameters'] = summarize_native_database(measurement)

		diagnostics['native_parameters'] = measurement

	except Exception as exc:
		errors.append(diagnostic_error('Primary native calibration database', exc))

	if cubical_dir is not None:
		try:
			path = require_unique_product(cubical_dir, '*.stats.pickle')
			measurement = measure_native(path, 'statistics', 'solver_statistics')

			calibration['solver_statistics'] = summarize_solver_statistics(measurement)
			diagnostics['solver_statistics'] = measurement

		except Exception as exc:
			errors.append(diagnostic_error('Native solver statistics', exc))

		try:
			path = require_unique_product(cubical_dir, '*-BBC-*.parmdb')
			measurement = measure_native(path, 'database', 'bbc_database')

			calibration['baseline_based_corrections'] = summarize_native_database(measurement)

			bbc = report['configuration']['cubical'].get('bbc', {})

			calibration['baseline_based_corrections']['configuration'] = {
				'load_from': bbc.get('load-from'),
				'save_to': bbc.get('save-to'),
				'compute_2x2': bbc.get('compute-2x2'),
				'apply_2x2': bbc.get('apply-2x2'),
			}

			diagnostics['bbc_database'] = measurement

		except Exception as exc:
			errors.append(diagnostic_error('Native BBC database', exc))

	# Independently measure final visibility coverage using the
	# shared read-only Measurement Set implementation.
	try:
		budget.check()

		if table_factory is None:
			from pyrap.tables import table as table_factory

		print('INFO: 2GC scientific QA: measuring target MS ' + target_ms, file=sys.stderr, flush=True)

		measurement, _ = measure_measurement_set(
			results / target_ms, table_factory, budget
		)

		summary['measurement_sets'] = [summarize_measurement_set(measurement)]
		diagnostics['measurement_sets'] = [measurement]

	except Exception as exc:
		errors.append(diagnostic_error(target_ms, exc))

	ms_status = summary['measurement_sets'][0]['status'] if summary['measurement_sets'] else 'UNAVAILABLE'

	report['coverage'] = {
		'measurement_sets': ms_status,
		'calibration_processing': calibration['processing']['status'],
		'native_parameters': calibration['native_parameters']['status'],
		'solver_statistics': calibration['solver_statistics']['status'],
		'baseline_based_corrections': calibration['baseline_based_corrections']['status'],
		'flagging_logs': summary['flagging']['status'],
		'imaging': summary['imaging']['status'],
		'imaging_comparison': summary['imaging_comparison']['status'],
		'processing_termination': {
			name: value['status']
			for name, value in summary['processing_termination'].items()
		},
		'effective_configuration_available': bool(report['configuration']['oxkat']),
		'cubical_configuration': report['configuration']['cubical']['status'],
		'source_finding': summary['source_finding'].get('execution_summary'),
		'visual_contents_inspected': False,
	}

	primary_statuses = (
		ms_status,
		calibration['processing']['status'],
		calibration['native_parameters']['status'],
		calibration['solver_statistics']['status'],
		summary['imaging']['status'],
	)

	if all(status == 'UNAVAILABLE' for status in primary_statuses):
		report['status'] = 'UNAVAILABLE'
	elif errors or any(status != 'COMPLETE' for status in primary_statuses):
		report['status'] = 'PARTIAL'

	return report


def main():
	"""Run standalone or production deterministic 2GC scientific QA."""
	parser = argparse.ArgumentParser(description=__doc__)

	parser.add_argument('--results', required=True)
	parser.add_argument('--target', required=True)
	parser.add_argument('--target-ms', required=True)
	parser.add_argument('--output', required=True)
	parser.add_argument('--image-qa')
	parser.add_argument('--primary-db')
	parser.add_argument('--effective-config', action='store_true')
	parser.add_argument('--max-seconds', type=int, default=DEFAULT_MAX_SECONDS)

	args = parser.parse_args()
	configuration = None

	if args.effective_config:
		from oxkat import config as configuration

	report = generate_2gc_report(
		args.results,
		target=args.target,
		target_ms=args.target_ms,
		configuration=configuration,
		image_qa_path=args.image_qa,
		primary_db_path=args.primary_db,
		max_seconds=args.max_seconds,
	)

	size = write_report(report, args.output)
	published_status = read_published_report_status(args.output)

	print(
		'INFO: OXKAT 2GC scientific QA generated_status=%s, published_status=%s, bytes=%d'
		% (report['status'], published_status, size)
	)


if __name__ == '__main__':
	main()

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
	MAX_SUMMARY_GROUPS,
	read_json_artifact,
	validate_ms_name,
	summarize_visibility_groups,
	summarize_data_description,
	summarize_measurement_set,	
	read_text_artifact,	
)
from oxkat_imaging_qa_common import (
	IMAGE_QA_SCHEMA,
	MAX_IMAGE_QA_BYTES,
	REQUIRED_IMAGE_KINDS,
	SUMMARY_IMAGE_KINDS,
	summarize_image_product,
	summarize_source_finding,
	summarize_visual_evidence,
	summarize_imaging,
)
from oxkat_wsclean_qa import parse_wsclean_log

SCHEMA_VERSION = '1.0'
DIAGNOSTIC_VERSION = '1.2'

MAX_TRICOLOUR_LOG_BYTES = 32 * 1024 * 1024
MAX_TRICOLOUR_RECORDS = 100000
MAX_WSCLEAN_LOG_BYTES = 32 * 1024 * 1024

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

def measure_flag_imaging_termination(results, budget):
	"""Measure initial FLAG imaging termination from one verified WSClean log.

	The published FLAG results contain the dedicated datablind WSClean
	log. Do not select an arbitrary log from an ambiguous inventory or
	use aggregate execution logs containing multiple processing operations.

	Return the deterministic termination diagnostics together with the
	original log identity and content fingerprint.
	"""

	results = Path(results)
	budget.check()

	# Resolve exactly one dedicated FLAG imaging diagnostic.
	matches = sorted(results.glob('oxk_WSDBL*.log'))

	if len(matches) != 1:
		raise ValueError('Expected exactly one FLAG WSClean datablind log')

	path = matches[0]

	# The shared artifact reader enforces ordinary-file and byte limits.
	text, digest = read_text_artifact(path, MAX_WSCLEAN_LOG_BYTES)

	budget.check()

	# Use the same termination semantics as the 2GC imaging diagnostics.
	measurement = parse_wsclean_log(text)

	budget.check()

	provenance = {
		'source': path.name,
		'sha256': digest,
		'external_standalone_input': False,
	}

	return measurement, provenance
	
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
		'Successful imaging completion and iteration-limited termination do not independently establish global deconvolution convergence.',
		'Reported subimage progress is distinct from explicitly reported terminal subimage completion.',		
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
			'processing_termination': {
				'datablind': {'status': 'UNAVAILABLE'},
			},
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

	# Measure initial imaging termination independently of image quality
	# statistics and the presence of successfully published FITS products.
	try:
		termination, provenance = measure_flag_imaging_termination(results, budget)

		summary['processing_termination']['datablind'] = termination
		report['provenance']['wsclean_datablind'] = provenance

	except Exception as exc:
		errors.append(diagnostic_error('WSClean datablind', exc))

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
		'processing_termination': {
			name: value['status']
			for name, value in summary['processing_termination'].items()
		},		
		'source_finding': summary['source_finding'].get('execution_summary'),
		'effective_configuration_available': bool(report['configuration']),
		'visual_contents_inspected': False,
	}

	primary_statuses = (
		ms_status,
		summary['flagging']['status'],
		summary['imaging']['status'],
	)

	termination_status = summary['processing_termination']['datablind']['status']

	if all(status == 'UNAVAILABLE' for status in primary_statuses):
		report['status'] = 'UNAVAILABLE'
	elif (
		errors
		or any(status != 'COMPLETE' for status in primary_statuses)
		or termination_status != 'COMPLETE'
	):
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

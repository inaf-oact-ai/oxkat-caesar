"""Regression tests for packaged and runner-integrated scientific QA."""

import json
import os
from pathlib import Path
import subprocess
import re
import pytest


ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / 'run_oxkat.sh'
DEFINITION = ROOT / 'oxkat-caesar.def'


def load_runner_function(name):
	"""Extract a Bash function while preserving embedded heredoc bodies.

	The runner contains Python heredocs whose closing braces must not
	be confused with the closing brace of the surrounding Bash function.
	This extractor supports the runner's top-level function definitions
	and quoted or unquoted heredoc delimiters.
	"""
	lines = RUNNER.read_text(encoding='utf-8').splitlines(keepends=True)
	header = name + '() {'

	start = next(
		(index for index, line in enumerate(lines) if line.strip() == header),
		None
	)

	if start is None:
		raise ValueError('Runner function not found: ' + name)

	heredoc_delimiter = None
	strip_tabs = False

	for index in range(start + 1, len(lines)):
		line = lines[index].rstrip('\r\n')

		# Ignore shell-looking syntax inside an embedded heredoc.
		if heredoc_delimiter is not None:
			candidate = line.lstrip('\t') if strip_tabs else line

			if candidate == heredoc_delimiter:
				heredoc_delimiter = None
				strip_tabs = False

			continue

		# Recognize the heredoc syntax used by the scientific runner.
		match = re.search(
			r"""(?<!<)<<(-?)[ \t]*(['"]?)([A-Za-z_][A-Za-z0-9_]*)\2""",
			line
		)

		if match and not line.lstrip().startswith('#'):
			strip_tabs = match.group(1) == '-'
			heredoc_delimiter = match.group(3)
			continue

		# Runner functions terminate with an unindented closing brace.
		if line == '}':
			return ''.join(lines[start:index + 1])

	raise ValueError('Unterminated runner function: ' + name)
	
def test_runner_function_extraction_preserves_heredoc():
	"""Do not truncate Bash functions at embedded Python dictionary braces."""
	function = load_runner_function('write_manifest')

	assert '<<\'PYMANIFEST\'' in function
	assert '\nPYMANIFEST\n' in function
	assert 'oxkat_manifest.json' in function
	assert function.rstrip().endswith('}')

	# Validate the complete extracted function without executing it.
	result = subprocess.run(
		['bash', '-n'],
		input=function,
		capture_output=True,
		text=True,
		check=False,
	)

	assert result.returncode == 0, result.stderr	

def run_functions(functions, command, env):
	"""Execute selected runner functions under production shell options."""
	script = (
		'set -Eeuo pipefail\n'
		+ '\n'.join(load_runner_function(name) for name in functions)
		+ '\n' + command + '\n'
	)

	return subprocess.run(
		['bash', '-c', script],
		env=env,
		capture_output=True,
		text=True,
		timeout=30,
		check=False,
	)


@pytest.fixture
def qa_workspace(tmp_path):
	"""Create minimal published metadata and a stub diagnostic executable."""
	results = tmp_path / 'results'
	results.mkdir()

	ms_name = 'measurement_set_target-A.ms'

	(results / 'project_info.json').write_text(
		json.dumps({
			'target_names': ['target-A'],
			'target_ms': [ms_name],
		}),
		encoding='utf-8',
	)

	bin_dir = tmp_path / 'bin'
	bin_dir.mkdir()

	invocation = tmp_path / 'qa-invocation.txt'

	# Intercept timeout so the real runner function can be tested
	# without invoking the packaged scientific executable.
	timeout = bin_dir / 'timeout'

	timeout.write_text(
		'#!/bin/bash\n'
		'set -eu\n'
		'printf "%s\\n" "$@" > "$QA_INVOCATION"\n'
		'exit "${QA_RETURN_CODE:-0}"\n',
		encoding='utf-8',
	)

	timeout.chmod(0o755)

	env = dict(os.environ)

	env.update({
		'OUT_DIR': str(results),
		'INPUT_MS': str(tmp_path / 'input' / 'target_ms'),
		'MS_NAME': ms_name,
		'TARGET_NAME': '',
		'STAGE': '2GC',
		'RUN': 'true',
		'STATUS': 'completed',
		'QA_INVOCATION': str(invocation),
		'QA_RETURN_CODE': '0',
		'PATH': str(bin_dir) + os.pathsep + env['PATH'],
	})

	return results, invocation, env


def test_all_scientific_qa_modules_are_packaged():
	"""Install every stage producer and its shared scientific dependencies."""
	text = DEFINITION.read_text(encoding='utf-8')

	files = text.split('%files', 1)[1].split('%post', 1)[0]

	modules = (
		'oxkat_scientific_qa_common',
		'oxkat_imaging_qa_common',
		'oxkat_cubical_qa',
		'oxkat_wsclean_qa',
		'oxkat_1gc_scientific_qa',
		'oxkat_flag_scientific_qa',
		'oxkat_2gc_scientific_qa',
	)

	for module in modules:
		assert (ROOT / 'helpers' / (module + '.py')).is_file()

		expected = [
			'helpers/' + module + '.py',
			'/opt/caesar/' + module + '.py',
		]

		assert any(line.split() == expected for line in files.splitlines())


@pytest.mark.parametrize('target', ['', 'target-A'])
def test_resolve_scientific_qa_target(qa_workspace, target):
	"""Support explicit and previously optional implicit target selection."""
	_, _, env = qa_workspace

	env['TARGET_NAME'] = target

	result = run_functions(
		['resolve_scientific_qa_target'],
		'resolve_scientific_qa_target',
		env,
	)

	assert result.returncode == 0, result.stderr
	assert result.stdout.strip() == 'target-A'


@pytest.mark.parametrize('metadata', [
	{
		'target_names': ['target-A', 'target-B'],
		'target_ms': ['measurement_set_target-A.ms', 'other.ms'],
	},
	{
		'target_names': ['target-A'],
		'target_ms': ['other.ms'],
	},
	{
		'target_names': [''],
		'target_ms': ['measurement_set_target-A.ms'],
	},
])
def test_reject_inconsistent_implicit_target(qa_workspace, metadata):
	"""Never infer a target from inconsistent observation metadata."""
	results, _, env = qa_workspace

	(results / 'project_info.json').write_text(
		json.dumps(metadata),
		encoding='utf-8',
	)

	result = run_functions(
		['resolve_scientific_qa_target'],
		'resolve_scientific_qa_target',
		env,
	)

	assert result.returncode != 0


@pytest.mark.parametrize('target', ['', 'target-A'])
def test_2gc_qa_invocation(qa_workspace, target):
	"""Invoke the packaged producer using the published scientific products."""
	results, invocation, env = qa_workspace

	env['TARGET_NAME'] = target

	result = run_functions(
		['resolve_scientific_qa_target', 'generate_2gc_scientific_qa'],
		'generate_2gc_scientific_qa',
		env,
	)

	assert result.returncode == 0, result.stderr

	assert invocation.read_text().splitlines() == [
		'--kill-after=30s',
		'960s',
		'/usr/bin/python3',
		'/opt/caesar/oxkat_2gc_scientific_qa.py',
		'--results',
		str(results),
		'--target',
		'target-A',
		'--target-ms',
		env['MS_NAME'],
		'--output',
		str(results / 'scientific_qa.json'),
		'--effective-config',
		'--max-seconds',
		'900',
	]


@pytest.mark.parametrize('return_code', ['1', '124', '137'])
def test_2gc_qa_failure_is_nonfatal(qa_workspace, return_code):
	"""Diagnostic failures and timeouts must not invalidate 2GC execution."""
	_, invocation, env = qa_workspace

	env['QA_RETURN_CODE'] = return_code

	result = run_functions(
		['resolve_scientific_qa_target', 'generate_2gc_scientific_qa'],
		'generate_2gc_scientific_qa\nprintf "%s\\n" "$STATUS"',
		env,
	)

	assert result.returncode == 0
	assert invocation.is_file()
	assert 'WARNING:' in result.stderr
	assert 'Published scientific products remain available' in result.stderr
	assert result.stdout.splitlines()[-1] == 'completed'


@pytest.mark.parametrize('run,status', [
	('false', 'prepared'),
	('true', 'failed'),
	('false', 'completed'),
])
def test_skip_qa_without_successful_execution(qa_workspace, run, status):
	"""Do not generate scientific QA for an unexecuted or failed stage."""
	_, invocation, env = qa_workspace

	env.update({'RUN': run, 'STATUS': status})

	result = run_functions(
		['resolve_scientific_qa_target', 'generate_2gc_scientific_qa'],
		'generate_2gc_scientific_qa',
		env,
	)

	assert result.returncode == 0
	assert not invocation.exists()


def test_target_resolution_failure_is_nonfatal(qa_workspace):
	"""Unavailable target diagnostics must preserve published results."""
	results, invocation, env = qa_workspace

	(results / 'project_info.json').write_text('{}', encoding='utf-8')

	result = run_functions(
		['resolve_scientific_qa_target', 'generate_2gc_scientific_qa'],
		'generate_2gc_scientific_qa\nprintf "%s\\n" "$STATUS"',
		env,
	)

	assert result.returncode == 0
	assert not invocation.exists()
	assert 'Cannot resolve the 2GC scientific QA target' in result.stderr
	assert result.stdout.splitlines()[-1] == 'completed'


@pytest.mark.parametrize('stage', ['GET_INFO', '1GC', 'FLAG', '2GC'])
@pytest.mark.parametrize('report_available', [True, False])
def test_manifest_scientific_qa_contract(qa_workspace, stage, report_available):
	"""Advertise optional QA only for supported scientific stages."""
	results, _, env = qa_workspace

	env['STAGE'] = stage

	if report_available:
		(results / 'scientific_qa.json').write_text(
			json.dumps({'status': 'PARTIAL'}),
			encoding='utf-8',
		)

	result = run_functions(
		['write_manifest'],
		'write_manifest completed 0',
		env,
	)

	assert result.returncode == 0, result.stderr

	manifest = json.loads(
		(results / 'oxkat_manifest.json').read_text(encoding='utf-8')
	)

	expected = (
		'scientific_qa.json'
		if report_available and stage in ('1GC', 'FLAG', '2GC')
		else None
	)

	assert manifest['artifacts']['scientific_qa'] == expected
	assert manifest['status'] == 'completed'
	assert manifest['exit_code'] == 0


def test_2gc_runner_publication_order():
	"""Invoke QA only after publishing scientific products and previews."""
	text = RUNNER.read_text(encoding='utf-8')

	section = text.split(
		'# Generate and execute second-generation calibration',
		1,
	)[1].split(
		"# Generate oxkat's GET_INFO local execution script",
		1,
	)[0]

	# Ignore indentation, trailing whitespace, comments and blank lines.
	commands = [
		line.strip()
		for line in section.splitlines()
		if line.strip() and not line.lstrip().startswith('#')
	]

	operations = (
		'publish_2gc_products',
		'copy_outputs',
		'generate_image_previews',
		'generate_2gc_scientific_qa',
		'write_manifest "$STATUS" 0',
	)

	positions = []

	# Require each operation exactly once and provide an actionable
	# diagnostic if an expected production operation is missing.
	for operation in operations:
		matches = [
			index for index, command in enumerate(commands)
			if command == operation
		]

		assert len(matches) == 1, (
			'Expected exactly one 2GC runner operation %r, found %d'
			% (operation, len(matches))
		)

		positions.append(matches[0])

	assert positions == sorted(positions), (
		'Incorrect 2GC scientific publication and QA execution order'
	)

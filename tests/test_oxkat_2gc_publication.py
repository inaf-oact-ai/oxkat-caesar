"""Regression tests for private 2GC scientific product publication."""

import os
from pathlib import Path
import subprocess

import pytest


ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / 'run_oxkat.sh'


def load_publication_function():
	"""Extract the actual Bash publication function without running the script."""
	text = RUNNER.read_text(encoding='utf-8')
	start = text.index('publish_2gc_products() {')
	end = text.index('\n}\n', start) + len('\n}\n')

	return text[start:end]


@pytest.fixture
def workspace(tmp_path):
	"""Construct a private staged single-target 2GC workspace."""
	root = tmp_path / 'job'
	execution = root / 'execution'
	results = root / 'results'
	input_dir = root / 'input'

	source_ms = input_dir / 'target_ms'
	source_images = input_dir / 'flag_images'

	gain_dir = execution / 'GAINTABLES'
	diagnostic_dir = gain_dir / 'delaycal_test_timestamp.cc'

	for directory in (
		execution, results, source_ms, source_images,
		gain_dir, diagnostic_dir,
	):
		directory.mkdir(parents=True, exist_ok=True)

	ms_name = 'measurement_set_test.ms'

	(source_ms / 'table.dat').write_bytes(b'synthetic measurement set')

	(source_images / 'test_pcalmask-MFS-image.fits').write_bytes(b'image')
	(source_images / 'test_pcalmask-MFS-image.mask1.fits').write_bytes(b'mask')

	(execution / ms_name).symlink_to(source_ms, target_is_directory=True)
	(execution / 'IMAGES').symlink_to(source_images, target_is_directory=True)

	primary_db = execution / 'delaycal_test.parmdb'
	skeleton = execution / 'delaycal_test.parmdb.skel'

	primary_db.write_bytes(b'primary native calibration database')
	skeleton.write_bytes(b'primary parameter skeleton')

	(diagnostic_dir / 'test-BBC.parmdb').write_bytes(b'baseline corrections')
	(diagnostic_dir / 'test.parset').write_text('[sol]\njones = K\n')

	return {
		'execution': execution,
		'results': results,
		'source_ms': source_ms,
		'source_images': source_images,
		'gain_dir': gain_dir,
		'diagnostic_dir': diagnostic_dir,
		'primary_db': primary_db,
		'skeleton': skeleton,
		'ms_name': ms_name,
	}


def publish(workspace):
	"""Execute the current publication function under the runner shell options."""
	env = dict(os.environ)

	env.update({
		'JOB_DIR': str(workspace['execution']),
		'OUT_DIR': str(workspace['results']),
		'INPUT_MS': str(workspace['source_ms']),
		'FLAG_IMAGES': str(workspace['source_images']),
		'MS_NAME': workspace['ms_name'],
	})

	script = (
		'set -Eeuo pipefail\n'
		+ load_publication_function()
		+ '\npublish_2gc_products\n'
	)

	return subprocess.run(
		['bash', '-c', script],
		env=env,
		capture_output=True,
		text=True,
		timeout=30,
		check=False,
	)


def assert_not_published(workspace):
	"""Verify validation failures did not move the scientific directories."""
	assert workspace['source_ms'].is_dir()
	assert workspace['source_images'].is_dir()
	assert workspace['gain_dir'].is_dir()
	assert not list(workspace['results'].iterdir())


def test_publish_primary_database_and_diagnostics(workspace):
	"""Publish primary calibration solutions alongside BBC diagnostics."""
	db = workspace['primary_db']
	skeleton = workspace['skeleton']

	db_bytes = db.read_bytes()
	skeleton_bytes = skeleton.read_bytes()

	result = publish(workspace)

	assert result.returncode == 0, result.stderr

	results = workspace['results']
	gain_dir = results / 'GAINTABLES'

	assert (gain_dir / db.name).read_bytes() == db_bytes
	assert (gain_dir / skeleton.name).read_bytes() == skeleton_bytes

	assert (
		gain_dir / 'delaycal_test_timestamp.cc' / 'test-BBC.parmdb'
	).is_file()

	assert (results / workspace['ms_name']).is_dir()
	assert (results / 'IMAGES').is_dir()

	assert not db.exists()
	assert not skeleton.exists()
	assert not workspace['source_ms'].exists()
	assert not workspace['source_images'].exists()
	assert not (workspace['execution'] / workspace['ms_name']).is_symlink()
	assert not (workspace['execution'] / 'IMAGES').is_symlink()


@pytest.mark.parametrize('product', ['primary_db', 'skeleton'])
def test_reject_missing_primary_products(workspace, product):
	"""Reject diagnostic-only output before publishing scientific directories."""
	workspace[product].unlink()

	result = publish(workspace)

	assert result.returncode != 0
	assert 'ERROR:' in result.stderr

	assert_not_published(workspace)


@pytest.mark.parametrize('product', ['primary_db', 'skeleton'])
def test_reject_empty_primary_products(workspace, product):
	"""Reject empty calibration products."""
	workspace[product].write_bytes(b'')

	result = publish(workspace)

	assert result.returncode != 0
	assert_not_published(workspace)


@pytest.mark.parametrize('product', ['primary_db', 'skeleton'])
def test_reject_primary_product_symlinks(workspace, product, tmp_path):
	"""Prevent publication through a link to another scientific product."""
	external = tmp_path / 'external-product'
	external.write_bytes(b'original retained scientific product')

	workspace[product].unlink()
	workspace[product].symlink_to(external)

	result = publish(workspace)

	assert result.returncode != 0
	assert external.read_bytes() == b'original retained scientific product'
	assert_not_published(workspace)


def test_reject_ambiguous_primary_database(workspace):
	"""Never silently select between multiple primary calibration products."""
	other = workspace['execution'] / 'delaycal_other.parmdb'
	other.write_bytes(b'ambiguous calibration')

	result = publish(workspace)

	assert result.returncode != 0
	assert 'exactly one primary' in result.stderr
	assert_not_published(workspace)


@pytest.mark.parametrize('product', ['primary_db', 'skeleton'])
def test_reject_existing_calibration_destination(workspace, product):
	"""Reject calibration destination collisions before relocating products."""
	destination = workspace['gain_dir'] / workspace[product].name
	destination.write_bytes(b'existing product')

	result = publish(workspace)

	assert result.returncode != 0
	assert destination.read_bytes() == b'existing product'
	assert workspace['primary_db'].is_file()
	assert workspace['skeleton'].is_file()
	assert_not_published(workspace)


def test_reject_missing_diagnostic_directory(workspace):
	"""Require the CubiCal diagnostic directory independently of the database."""
	diagnostic_dir = workspace['diagnostic_dir']

	for path in diagnostic_dir.iterdir():
		path.unlink()

	diagnostic_dir.rmdir()

	result = publish(workspace)

	assert result.returncode != 0
	assert_not_published(workspace)


def test_reject_multiple_diagnostic_directories(workspace):
	"""Reject ambiguous scientific diagnostic directories."""
	(workspace['gain_dir'] / 'delaycal_other.cc').mkdir()

	result = publish(workspace)

	assert result.returncode != 0
	assert_not_published(workspace)


def test_publish_optional_flagversions(workspace):
	"""Preserve the existing optional flag history publication behavior."""
	history = workspace['execution'] / (workspace['ms_name'] + '.flagversions')
	history.mkdir()

	(history / 'FLAG_VERSION_LIST').write_bytes(b'flag history')

	result = publish(workspace)

	assert result.returncode == 0, result.stderr

	published = workspace['results'] / history.name

	assert (published / 'FLAG_VERSION_LIST').read_bytes() == b'flag history'
	assert not history.exists()

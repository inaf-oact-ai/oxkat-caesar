"""Reusable synthetic scientific table fixtures for OXKAT QA tests."""

from pathlib import Path

import numpy as np
import pytest

class FakeTable:
	"""Synthetic pyrap-compatible table with bounded read instrumentation."""

	def __init__(self, columns, keywords=None):
		self.columns = {
			name: np.asarray(values)
			for name, values in columns.items()
		}
		self.keywords = keywords or {}
		self.closed = False
		self.reads = []

	def nrows(self):
		"""Return the synthetic row count."""
		return len(next(iter(self.columns.values()))) if self.columns else 0

	def colnames(self):
		"""Return available column names."""
		return list(self.columns)

	def getcol(self, name, startrow=0, nrow=-1):
		"""Return a requested row range without scientific data access."""
		assert name not in ('DATA', 'CORRECTED_DATA', 'MODEL_DATA')

		self.reads.append((name, startrow, nrow))

		values = self.columns[name]

		if nrow == -1:
			return values[startrow:].copy()

		return values[startrow:startrow + nrow].copy()

	def getcell(self, name, row):
		"""Return one cell."""
		return self.columns[name][row]

	def getcolkeywords(self, name):
		"""Return declared column metadata."""
		return self.keywords.get(name, {})

	def query(self, expression):
		"""Support the exact equality selections used by the QA helper."""
		name, value = expression.split(' == ')
		mask = self.columns[name] == int(value)

		return FakeTable(
			{
				key: values[mask]
				for key, values in self.columns.items()
			},
			self.keywords
		)

	def close(self):
		"""Record closure of the scientific table."""
		self.closed = True
		
class FakeTableFactory:
	"""Resolve synthetic tables while enforcing read-only access."""

	def __init__(self):
		self.tables = {}
		self.opened = []

	def add(self, path, columns, keywords=None):
		"""Register a synthetic scientific table at a real directory."""
		path = Path(path)
		path.mkdir(parents=True, exist_ok=True)

		self.tables[str(path)] = (columns, keywords)

	def __call__(self, path, readonly, ack):
		"""Open an independent synthetic read-only table handle."""
		assert readonly is True
		assert ack is False

		columns, keywords = self.tables[str(path)]
		table = FakeTable(columns, keywords)

		self.opened.append(table)

		return table


@pytest.fixture
def measurement_set(tmp_path):
	"""Construct a small two-channel, two-correlation synthetic MS."""
	ms = tmp_path / 'working.ms'
	factory = FakeTableFactory()

	# Rows:
	# 0: cross-correlation with one flagged sample.
	# 1: cross-correlation excluded by FLAG_ROW.
	# 2: fully flagged autocorrelation.
	# 3: unflagged cross-correlation.
	flags = [
		[[True, False], [False, False]],
		[[False, False], [False, False]],
		[[True, True], [True, True]],
		[[False, False], [False, False]]
	]

	factory.add(ms, {
		'FLAG': flags,
		'FLAG_ROW': [False, True, False, False],
		'ANTENNA1': [0, 0, 1, 1],
		'ANTENNA2': [1, 2, 1, 2],
		'FIELD_ID': [0, 0, 0, 1],
		'SCAN_NUMBER': [1, 2, 2, 3],
		'DATA_DESC_ID': [0, 0, 0, 0]
	})

	factory.add(ms / 'FIELD', {
		'NAME': ['calibrator', 'science_target']
	})

	factory.add(ms / 'ANTENNA', {
		'NAME': ['antenna0', 'antenna1', 'antenna2']
	})

	factory.add(ms / 'DATA_DESCRIPTION', {
		'SPECTRAL_WINDOW_ID': [0],
		'POLARIZATION_ID': [0]
	})

	factory.add(ms / 'POLARIZATION', {
		'CORR_TYPE': [[9, 12]]
	})

	factory.add(ms / 'SPECTRAL_WINDOW', {
		'CHAN_FREQ': [[1.0e9, 1.1e9]],
		'CHAN_WIDTH': [[1.0e8, 1.0e8]]
	})

	return ms, factory

"""Recompute the paired comparisons from the second core's raw measurements."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import io
import json
import shutil
import scores

source = scores.HERE
first = json.loads((source / 'inputs.json').read_text())
second = json.loads((source / 'replica-inputs.json').read_text())
assert first.pop('cpu') != second.pop('cpu')
assert first == second
with TemporaryDirectory() as directory:
    target = Path(directory)
    for name in ('timings.csv', 'follow.csv'):
        shutil.copyfile(source / ('replica-' + name), target / name)
    shutil.copyfile(source / 'counts.csv', target / 'counts.csv')
    scores.HERE = target
    stream = io.StringIO()
    csv.writer(stream, lineterminator='\n').writerows(scores.report())
    assert stream.getvalue() == (source / 'replica-scores.csv').read_text()

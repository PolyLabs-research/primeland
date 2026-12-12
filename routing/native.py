"""Temporary build of the same shifted implementation as in the previous study."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from forecast import HERE,WIDTHS
import collect


def load(directory,folder):
    global old
    directory=Path(directory).resolve()
    sys.path.insert(0,str(directory))
    import scale_config as old
    collect.archive=old
    files=json.loads((HERE.parent/'decision/legacy.json').read_text())
    for f,h in files.items():
        if f.endswith('.gz'):
            continue
        assert hashlib.sha256((directory/f).read_bytes()).hexdigest()==h
    for b in WIDTHS:
        old.policy(b)
    cpp=Path(folder)/'shift.cpp'
    so=cpp.with_suffix('.so')
    cpp.write_text(collect.legacy.source(directory/'cross_width.cpp',1))
    subprocess.run([*old.OLD.FLAGS,'-I'+str(old.OLD.HEADER),str(cpp),str(old.OLD.LIB),
                    '-l:libgmp.so.10','-o',so],check=True)
    return so

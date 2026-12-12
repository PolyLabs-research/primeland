"""Regenerate the finite verification and compare with the archived witnesses."""
import csv
import gzip
import hashlib
from math import gcd
import os
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
DIGEST = '660706a78f7198cee5204f0e9f447e291fed488119d0f90b48c14f3f911f2f99'


def summarise(data):
    bins = [[10**i, 10**(i+1)-1, 0, 0, 0, 0, 0, 0] for i in range(10)]
    previous = (0, 0)
    seen = set()
    for line in data.splitlines():
        h, q, retry, length, markers = map(int, line.split())
        assert previous < (h, q) and h % q == 0 and retry in (0, 1)
        previous = (h, q)
        seen.add(h)
        b = bins[len(str(h))-1]
        b[2 + int(q > 1)] += 1
        b[4] += retry
        b[5] += h
        b[6] += h if gcd(length, markers) > 1 else 0
        b[7] += length
    with (HERE/'map.csv').open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['min_H', 'max_H', 'square', 'mixed', 'retries', 'sum_H',
                         'raw_positions_first_scan', 'sum_L'])
        writer.writerows(bins)
    print('Distinct H', len(seen), 'largest (H,Q)', previous)
    print('Totals', [sum(col) for col in list(zip(*bins))[2:]])


def main():
    assert __debug__
    os.chdir(HERE)
    run([sys.executable, '-B', 'local.py'], check=True)
    os.environ.setdefault('OMP_NUM_THREADS', '8')
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name in ('map', 'witness', 'replay', 'audit'):
            run(['g++', '-O3', '-std=c++17', '-march=native', '-fopenmp', '-Wall',
                 '-Wextra', name+'.cpp', '-o', folder/name], check=True)
        keys = run([folder/'map'], check=True, stdout=-1).stdout
        run([folder/'audit'], input=keys, check=True)
        data = run([folder/'witness'], input=keys, check=True, stdout=-1).stdout
        assert hashlib.sha256(data).hexdigest() == DIGEST
        assert gzip.decompress((HERE/'witnesses.txt.gz').read_bytes()) == data
        run([folder/'replay'], input=data, check=True)
        summarise(data)
        run([sys.executable, "-B", "retries.py"], check=True)


if __name__ == '__main__':
    main()

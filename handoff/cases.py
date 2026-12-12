"""Deterministic synthetic workloads and independent factor labels."""
from math import isqrt
from pathlib import Path
from random import Random
from hashlib import sha256
import json
from flint import fmpz

HERE = Path(__file__).resolve().parent
SEED = 'Primeland fallback dilution / 12 Dec 2026 / v1'
WIDTHS = (24,28,32,36,40,42,44,46,48,50,52,54,56,58,60,62,64,68,72,76,80,88,96,112,128)
CONTROL = (48,56,64,80,96,128)
SOURCES = ('ordinary','close','mixed')


def layout(bits, source):
    blocks, size = (128,64) if bits <= 60 else (128,32) if bits == 64 else (
        (96,16) if bits <= 80 else (64,16) if bits <= 96 else (32,8))
    if source != 'ordinary':
        blocks = min(blocks,64)
    return blocks, size


def prime(rng, lo, hi):
    while True:
        p = rng.randrange(lo | 1, hi, 2)
        if fmpz(p).is_prime():
            return p


def start(n):
    x = isqrt(n-1) + 1
    return x + ((x & 1) != (n % 4 == 1))


def draw(rng, bits, close, used):
    top = 1 << (bits//2)
    while True:
        if close:
            p = prime(rng, 3*top//4, 7*top//8)
            pos = rng.randrange(32,12000)
            q = (p + 4*isqrt(p*pos)) | 1
            while not fmpz(q).is_prime():
                q += 2
            if q >= top or not 0 <= (p+q)//2 - start(p*q) < 2*12032:
                continue
        else:
            p,q = sorted(prime(rng, top//2, top) for _ in range(2))
        n = p*q
        if p != q and n.bit_length() == bits and n not in used:
            used.add(n)
            return p,q


def groups(bits):
    used = set()
    for source in SOURCES if bits in CONTROL else SOURCES[:1]:
        blocks,size = layout(bits,source)
        rng = Random(f'{SEED} {bits} {source}')
        for j in range(blocks):
            ordinary = {'ordinary':size,'close':0,'mixed':size//8}[source]
            pairs = [draw(rng,bits,i>=ordinary,used) for i in range(size)]
            rng.shuffle(pairs)
            yield source,bits,j,pairs


def fingerprint(data):
    return sha256(json.dumps(data,separators=(',',':')).encode()).hexdigest()

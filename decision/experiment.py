"""Fresh small integer products, local interaction features and scan bindings."""
import ctypes as ct
import hashlib
import itertools
import json
import os
from pathlib import Path
from random import Random
from functools import lru_cache
from math import isqrt, gcd
from time import thread_time_ns as now
import subprocess
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'interaction'))
from model import weights, factor
from check import contrasts, direct_rays

PRIMES=(23,29,31,37,41,43,47,53)
PAIRS=list(itertools.combinations(PRIMES,2))
MODES=('fixed','density','ratio','exact','trained','all')
WIDTHS=(40,48)
DEPTH=12032
BATCH=256
SEED='Primeland individual choices 12 Dec 2026 v1'
PTR=ct.c_void_p


def fingerprint(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def save(path,data):
    encoded=(json.dumps(data,indent=1,sort_keys=True)+'\n').encode()
    if path.exists():
        assert path.read_bytes()==encoded
    else:
        with path.open('xb') as f:
            f.write(encoded)


@lru_cache(None)
def pool(bits):
    n=1<<(bits//2)
    f=bytearray([1])*n
    for p in range(2,isqrt(n)+1):
        if f[p]:
            f[p*p::p]=bytes((n-1-p*p)//p+1)
    a=np.flatnonzero(np.frombuffer(f,dtype=np.uint8)[n//2:])+n//2
    values=a.tolist()
    Random(f'{SEED} pool {bits}').shuffle(values)
    return values


def products(bits,tag,count=None):
    values=pool(bits)
    cut=len(values)//4
    lo,hi={'fit':(0,2*cut),'A':(2*cut,3*cut),'B':(3*cut,len(values))}[tag]
    rng=Random(f'{SEED} draw {bits} {tag}')
    if count is None:
        count=65536 if tag=='fit' else 32768
    rows={}
    while len(rows)<count:
        a,b=values[rng.randrange(lo,hi)],values[rng.randrange(lo,hi)]
        n=a*b
        if a!=b and n.bit_length()==bits:
            rows[n]=min(a,b)
    return np.array(list(rows),dtype=np.uint64),np.array(list(rows.values()),dtype=np.uint32)


def compile_engine(folder):
    so=Path(folder)/'scan.so'
    subprocess.run(['g++','-std=c++17','-Wall','-Wextra','-O3','-march=native','-fPIC','-shared',
                    HERE/'scan.cpp','-o',so],check=True)
    return so


class Engine:
    def __init__(self,path):
        lib=ct.CDLL(str(path))
        lib.setup.argtypes=[]
        lib.scan.argtypes=[PTR,ct.c_uint,ct.c_int,PTR,PTR]
        lib.audit.argtypes=[PTR,ct.c_uint,PTR]
        lib.setup.restype=lib.scan.restype=lib.audit.restype=None
        self.lib=lib
        t=now()
        lib.setup()
        self.setup_ns=now()-t

    def audit(self,nums):
        assert nums.dtype==np.uint64 and nums.flags.c_contiguous
        out=np.empty((len(nums),5+len(PAIRS)),dtype=np.uint32)
        self.lib.audit(nums.ctypes.data,len(nums),out.ctypes.data)
        return out

    def run(self,nums,mode,policy):
        assert nums.dtype==np.uint64 and nums.flags.c_contiguous
        assert policy.dtype==np.uint8 and policy.flags.c_contiguous and policy.size==256
        out=np.empty((len(nums),4),dtype=np.uint32)
        self.lib.scan(nums.ctypes.data,len(nums),mode,policy.ctypes.data,out.ctypes.data)
        return out


def status():
    s=np.array([[1 if c>>k&1 else -1 for k in range(8)] for c in range(256)])
    a,b=np.array(list(itertools.combinations(range(8),2))).T
    d=(np.array(PRIMES)+s)/(2*np.array(PRIMES))
    return d[:,a]*d[:,b],s[:,a]*s[:,b]


def grids():
    data={}
    local={r:contrasts(r) for r in PRIMES}
    for p,q in PAIRS:
        cumul=dict(weights(p,p-1))
        cut=next(k for k in cumul if 5*cumul[k]>=4*cumul[p-1])
        parts=[0]*p
        for b in range(1,p):
            n=(p-1)//b
            for a in range(1,b+1):
                if gcd(a,b)!=1:
                    continue
                w=sum((p-u*a)*(p-u*b) for u in range(1,n+1))*(1 if a==b else 2)
                parts[b]+=w*local[p][a*pow(b,-1,p)%p]*local[q][a*pow(b,-1,q)%q]
        data[f'{p},{q}']=[cut,sum(parts[:cut+1]),sum(parts)]
    return data


def grid_vectors(g):
    return np.array([[float(factor(p,q)*g[f'{p},{q}'][k]) for p,q in PAIRS] for k in (1,2)])


def choose(feature,density,cost):
    # Explicit ties resolve first by the order of beta, then by pair order.
    trials=[0.]+[sgn*2.**i for i in range(-24,9) for sgn in (1,-1)]
    candidates=np.array([np.argmin(density+beta*feature,axis=1) for beta in trials])
    losses=cost[np.arange(256),candidates].sum(axis=1)
    j=int(losses.argmin())
    return candidates[j],trials[j],int(losses[j])


def fit(obs,grids_data):
    density,signs=status()
    small,full=grid_vectors(grids_data)
    cost=np.zeros((256,28),dtype=np.int64)
    np.add.at(cost,obs[:,0],obs[:,5:].astype(np.int64))
    assert (np.bincount(obs[:,0],minlength=256)>0).all()
    short,beta,a=choose(signs*small,density,cost)
    exact,gamma,b=choose(signs*full,density,cost)
    empirical=np.argmin(np.where(cost==cost.min(axis=1,keepdims=True),density,np.inf),axis=1)
    mean=density.argmin(axis=1)
    fixed=np.zeros(256,dtype=np.int64)
    rules=np.array([fixed,mean,short,exact,empirical,fixed],dtype=np.uint8)
    losses=cost[np.arange(256),rules].sum(axis=1)
    losses[-1]=obs[:,4].sum()
    assert a==losses[2] and b==losses[3]
    return dict(ratio_beta=beta,exact_beta=gamma,rules=rules.tolist(),training_tests=losses.tolist(),
                density_differences=np.sum(rules!=mean,axis=1).tolist())


def frozen(bits):
    model=json.loads((HERE/'fitted.json').read_text())[str(bits)]
    return np.array(model['rules'],dtype=np.uint8)


def integrity(fitted=True):
    hashes=['plan.sha256']+(['frozen.sha256'] if fitted else [])
    subprocess.run(['sha256sum','--quiet','-c',*hashes],cwd=HERE,check=True)

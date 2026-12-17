"""Compute the independent length increments in weight 22.

Run this optional, memory-intensive verification from a source checkout
next to mev-bounds, passing the path to a fresh working directory. Each
checkpoint is portable JSON. Numerical data are never input to the solver.
"""
from pathlib import Path
from hashlib import sha256
import sys
import gzip
import json
import resource
from time import perf_counter

from build_tables import ROOT
sys.path.insert(0,str(ROOT))
from sage.all import QQ
from mev._kernels import equations as eq
from mev.reduction import _table_at, _presented_word
from mev.linear import Echelon
from mev.algebra import weight


def solve(cache):
    cache.mkdir(parents=True,exist_ok=True)
    t = perf_counter()
    def status(msg):
        print(msg,round(perf_counter()-t,1),"s",
              resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,"MiB peak",flush=True)

    eq.initialize(240)
    def load(n):
        f = cache/("mzv-%02d.json.gz"%n)
        if not f.is_file():
            return False
        with gzip.open(f) as stream:
            tab = json.load(stream)
        for tag,v in tab["symbols"]:
            eq.atom((tag,tuple(v)))
        for v,row in tab["rows"]:
            y = eq.zero
            for mon,b in row:
                x = eq.one*QQ(b)
                for i,e in mon:
                    x *= eq.R.gen(i)**e
                y += x
            eq.Z[tuple(v)] = y
        return True

    def save(n):
        indices = {v:i for i,v in enumerate(eq.symbols.values())}
        data = []
        for v,y in eq.Z.items():
            if sum(v)==n:
                terms = [([(indices[x],int(m.degree(x))) for x in m.variables()],str(b))
                         for m,b in zip(y.monomials(),y.coefficients())]
                data.append((v,terms))
        tab = {"symbols":list(eq.symbols),"rows":data}
        (cache/("mzv-%02d.json.gz"%n)).write_bytes(
            gzip.compress(json.dumps(tab,separators=(",",":")).encode(),mtime=0))
        status("completed %d"%n)

    for n in range(2,22):
        if not load(n):
            break
    eq.prepare(22,checkpoint=save)
    status("all coefficients available")
    known = {}
    for w in (16,18,20):
        known.update((u,eq.from_real(u,_presented_word(u))) for u in _table_at(w))
    status("lower weights")
    probes=(ROOT.parent/"mev-bounds"/"results"/"probes-22.txt").read_text().split()
    # A checkpoint is reusable only with the identical coefficient section,
    # lower comparison and transport conventions.
    fingerprint=sha256()
    for source in ([Path(eq.__file__),Path(__file__)]
                   +sorted(cache.glob("mzv-*.json.gz"))
                   +sorted((ROOT/"mev"/"data").glob("*.json.gz"))):
        if source.name.startswith("double-"):
            continue
        fingerprint.update(source.read_bytes())
    folder=cache/("transport-"+fingerprint.hexdigest()[:20])
    folder.mkdir(exist_ok=True)
    def constant(v,known):
        f=folder/(v+".json.gz")
        if f.is_file():
            with gzip.open(f) as stream:
                saved=json.load(stream)
            y=eq.zero
            for mon,b in saved:
                x=eq.one*QQ(b)
                for tag,indices,e in mon:
                    a=tuple(map(tuple,indices)) if tag=="E" else tuple(indices)
                    x*=eq.atom((tag,a))**e
                y+=x
            return y
        y=eq.remainder(v,known)
        labels={x:k for k,x in eq.symbols.items()}
        saved=[([(*labels[x],int(m.degree(x))) for x in m.variables()],str(b))
               for m,b in zip(y.monomials(),y.coefficients())]
        tmp=f.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(json.dumps(saved,separators=(",",":")).encode(),mtime=0))
        tmp.replace(f)
        return y
    extra = []
    eq.higher(22,known,probes,extra=extra,constant=constant)
    status("verified comparison")
    periods={u:y for u,y in known.items() if weight(u)==22}
    with gzip.GzipFile(cache/"comparison22.json.gz",mode="wb",mtime=0) as f:
        f.write(b"[")
        for i,pair in enumerate(eq.real_rows(periods)):
            if i: f.write(b",")
            f.write(json.dumps(pair,separators=(",",":")).encode())
        f.write(b"]")
    status("exported %d rows with %d residuals"%(len(periods),len(extra)))
    piv = Echelon()
    for r in range(6):
        before = len(piv)
        for u,y in known.items():
            if len(u)==r:
                row = {tuple(exp.sparse_iter()):b for exp,b in y.dict().items()}
                piv.insert(row,len(piv))
        status("length %d joint upper %d increment %d"%(r,len(piv),len(piv)-before))


if __name__=="__main__":
    solve(Path(sys.argv[1]))

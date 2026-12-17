"""Store each orbit of a double under reversal and reflection only once.

The residual after reversal is the (sparse) product of two single
values. No coefficient is discarded. Conversion and verification use
only standard Python rational arithmetic and the original exact rows.
"""
from fractions import Fraction
from pathlib import Path
from time import perf_counter
import gzip
import json
import sys


def _word(seq):
    return tuple(map(tuple,seq))


def _orbit(u):
    yield u,1
    if len(u)==2:
        reflected=tuple((k,k-s) for k,s in u[::-1])
        sign=(-1)**(sum(k for k,s in u)//2)
        yield reflected,sign
        yield u[::-1],-1
        yield reflected[::-1],-sign


def _signed(c,sign):
    if sign==1:
        return c
    return c[1:] if c.startswith("-") else "-"+c


def fold(basis,rows):
    original={_word(u):dict(row) for u,row in rows}
    compact={}
    shared=[]
    for u,row in original.items():
        v,s=min(_orbit(u),key=lambda item:item[0])
        if u==v:
            compact[u]=list(row.items())
            continue
        ref=original[v]
        diff=[]
        for i in sorted(row.keys()|ref.keys()):
            x,y=row.get(i,"0"),ref.get(i,"0")
            if x==_signed(y,s):
                continue
            z=Fraction(x)-s*Fraction(y)
            if z:
                diff.append((i,str(z)))
        shared.append((u,v,s,diff))
    assert len(shared)+len(compact)==len(rows)
    assert all(v in compact for _,v,s,_ in shared)
    return {"basis":basis,"rows":list(compact.items()),"shared":shared}


def verify(data,original):
    # Reconstruct even those rows that have no shuffle correction.
    assert data["basis"]==original["basis"]
    expected={_word(u):dict(r) for u,r in original["rows"]}
    direct={_word(u):dict(r) for u,r in data["rows"]}
    for u,row in direct.items():
        assert row==expected.pop(u)
    for u,v,s,diff in data["shared"]:
        row={i:_signed(b,s) for i,b in direct[_word(v)].items()}
        for i,b in diff:
            z=Fraction(row.get(i,"0"))+Fraction(b)
            if z:
                row[i]=str(z)
            else:
                row.pop(i)
        assert row==expected.pop(_word(u))
    assert not expected


def convert(source,target):
    t=perf_counter()
    with gzip.open(source) as stream:
        tab=json.load(stream)
    if "shared" in tab:
        raise ValueError("the source table is already folded")
    folded=fold(tab["basis"],tab["rows"])
    with gzip.GzipFile(target,mode="wb",mtime=0) as f:
        f.write(json.dumps(folded,separators=(",",":")).encode())
    del folded
    with gzip.open(target) as stream:
        check=json.load(stream)
    verify(check,tab)
    print(source.name,len(tab["rows"]),len(check["rows"]),source.stat().st_size,
          target.stat().st_size,round(perf_counter()-t,2),flush=True)


if __name__=="__main__":
    folder=Path(sys.argv[1])
    folder.mkdir(exist_ok=True,parents=True)
    for source in sorted((Path(__file__).resolve().parents[1]/"mev"/"data").glob("double-*.json.gz")):
        target=folder/source.name
        if target.resolve()==source.resolve():
            raise ValueError("choose a separate output directory")
        convert(source,target)

"""Regenerate the packaged reductions from the companion mev-bounds sources.

Run under Sage's Python. No period approximation enters either table.
"""
import argparse
import gzip
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "mev" / "data"


def write(name, obj):
    raw = json.dumps(obj, ensure_ascii=True, separators=(",", ":")).encode()
    (DATA / (name + ".json.gz")).write_bytes(gzip.compress(raw, mtime=0))


def comparison():
    from paths import Periods, dual_endpoint
    from mzv import Z, z, sym, prepare
    prepare()
    Z[(15,)] = z(15)
    p = Periods()
    for w in range(4, 17, 2):
        p.weight(w)
    p.reduce([dual_endpoint((10, 4, 12), p.val)])
    names = {str(x): u for x, u in p.free.items()}
    assert len(names) == 2 and all(len(u) == 2 for u in names.values())

    def convert(name):
        if name.startswith("z"):
            v = tuple(map(int, name[1:].split("_")))
            return ("Z", v), -sum(v), 1
        if name.startswith("M"):
            j = {"M12": 0, "M121": 1}[name]
            return ("L", (12, j, 1)), 1, 2**(j+1)
        u = names[name]
        return ("E", u), sum(s for k, s in u), 1

    def real(u, value):
        for m, c in zip(value.monomials(), value.coefficients()):
            a = -sum(s for k, s in u)
            factors = []
            for x in m.variables():
                atom, power, scale = convert(str(x))
                n = int(m.degree(x))
                factors.extend([atom]*n)
                a += n*power
                c *= scale**n
            assert a % 2 == 0
            yield sorted(factors), str(c if a % 4 == 0 else -c)

    rows = [(u, list(real(u, v))) for u, v in sorted(p.val.items())]
    print("Real Lambda rows through 16", len(rows), flush=True)
    write("comparison16", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path,
                        default=ROOT.parent / "mev-bounds")
    parser.add_argument("--rebuild-double", action="store_true")
    args = parser.parse_args()
    sys.path.insert(0, str(args.source / "verify"))
    DATA.mkdir(exist_ok=True)
    if args.rebuild_double:
        from double import all_rows, reduction, export
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "double.json"
            export(f, *reduction(all_rows(26)))
            write("double26", json.loads(f.read_text()))
    else:
        write("double26", json.loads((args.source / "results" / "double.json").read_text()))
    comparison()

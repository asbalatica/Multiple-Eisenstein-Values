"""Cross-check against the optional sibling MEV/data. Read numerical columns only."""
from pathlib import Path
import sys
import csv
import json
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import RealField
from mev import MEV, reduce_double
from mev.algebra import word, weight
from mev.reduction import _table_at, _DATA
from mev.numeric import _value

DATA = Path(sys.argv[1])/"data"
R = RealField(320)
tests = Counter()
worst = {}

def compare(u, text, digits):
    if any(k<4 for k,s in u):
        return
    w=weight(u)
    b = R(text)
    x = [("Fourier",MEV(u))]
    if w<=20:
        x.append(("reduction",_table_at(max(16,w))[u]))
    if len(u)==2 and (w<=26 or (_DATA/("double-%d.json.gz"%w)).exists()):
        x.append(("double",reduce_double(u)))
    for which, expr in x:
        # Some weight-44 changes of basis lose more than 36 decimal digits.
        # Keep a common cutoff so repeated basis elements use the same cache.
        delta = abs(_value(expr,500,104)-b)
        tests[len(u),which] += 1
        worst[len(u),which] = max(delta,worst.get((len(u),which),0))
        assert delta < R(10)**(-digits), (which,u,delta,text)
    if tests[len(u),"Fourier"]%500==0:
        print("processed",u,dict(tests),flush=True)

with (DATA/"depth2"/"values.jsonl").open() as f:
    for line in f:
        v = json.loads(line)
        if min(v["key"][:2])>=4:
            compare(word(v["key"]), v["value"], 73)
print(dict(tests),flush=True)
with (DATA/"depth3"/"raw.jsonl").open() as f:
    for line in f:
        v = json.loads(line)
        if all(k>=4 for k,s in v["word"]):
            compare(word(v["word"]), v["value"], 53)
with (DATA/"depth3_weight16"/"all_holomorphic_values.csv").open() as f:
    for v in csv.DictReader(f):
        k = tuple((int(v["k"+str(i)]),int(v["s"+str(i)])) for i in range(1,4))
        compare(k,v["value"],67)
print(dict(tests), {k:float(c) for k,c in worst.items()},flush=True)

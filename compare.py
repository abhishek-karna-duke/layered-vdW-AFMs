"""Compare a rebuilt sheet with a reference sheet, row by row on the formula, and print every difference.

    python compare.py REFERENCE.csv [results/inplane_FM_interlayer_AFM_candidates.csv]
"""
import sys

import pandas as pd

ref = pd.read_csv(sys.argv[1], dtype=str).fillna("")
new = pd.read_csv(sys.argv[2] if len(sys.argv) > 2 else "results/inplane_FM_interlayer_AFM_candidates.csv",
                  dtype=str).fillna("")
print(f"reference {len(ref)} rows, rebuilt {len(new)} rows")
print("only in reference:", sorted(set(ref.formula) - set(new.formula)))
print("only in rebuilt:", sorted(set(new.formula) - set(ref.formula)))


def same(a, b):
    try:
        return abs(float(a) - float(b)) < 1e-6
    except ValueError:
        return a == b


r, n = ref.set_index("formula"), new.set_index("formula")
diffs = 0
for col in ref.columns.drop("formula"):
    bad = [(f, r.at[f, col], n.at[f, col]) for f in r.index.intersection(n.index)
           if col in n.columns and not same(r.at[f, col], n.at[f, col])]
    for f, a, b in bad:
        print(f"{col:17s} {f:14s} reference={a!r}  rebuilt={b!r}")
    diffs += len(bad)
print(f"{diffs} differing cells")

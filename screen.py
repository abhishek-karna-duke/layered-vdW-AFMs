"""Run the three checks over every MAGNDATA entry or every antiparallel BiDB bilayer.

    python screen.py magndata [--workers N]   ->  results/magndata_screen.csv
    python screen.py bidb [--workers N]       ->  results/bidb_screen.csv

One row per entry with the stage it reached (checks.STAGES, or 'unparsed' with the error).
Finished entries are kept in results/<db>_screen.jsonl, so a rerun only does what is missing.
"""
import argparse
import json
import re
import warnings
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

from checks import STAGES, check

warnings.filterwarnings("ignore")  # pymatgen warns on every structure without oxidation states

ROOT = Path(__file__).parent
DATA, RESULTS = ROOT / "data", ROOT / "results"


def mcif_field(text, key):
    m = re.search(rf"^{re.escape(key)}\s+(.+)$", text, flags=re.M)
    return m.group(1).strip().strip("'\"") if m else ""


def one_magndata(path):
    from pymatgen.electronic_structure.core import Magmom
    from pymatgen.io.cif import CifParser
    text = path.read_text()
    row = {"label": path.stem,
           "TN_K": mcif_field(text, "_transition_temperature"),
           # the DOI from its "10." on (the CrCl3 file, 1.244, has "p10.1002/...")
           "doi": (re.findall(r"10\.\d+/\S+", mcif_field(text, "_citation_DOI")) or [""])[0],
           "parent_sg": f"{mcif_field(text, '_parent_space_group.name_H-M_alt').replace(' ', '')} "
                        f"({mcif_field(text, '_parent_space_group.IT_number')})"
                        + ("(standard)" if mcif_field(text, "_parent_space_group.transform_Pp_abc") == "a,b,c;0,0,0" else "")}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            s = CifParser(str(path)).parse_structures(primitive=False)[0]
        if not s.is_ordered:
            raise ValueError("partially occupied sites")
        moments = [Magmom(m).global_moment for m in s.site_properties["magmom"]]
        s.remove_site_property("magmom")
        row["formula"] = s.composition.reduced_formula
        row.update(check(s, moments))
    except Exception as e:
        row.update(stage="unparsed", error=f"{type(e).__name__}: {e}"[:200])
    return row


def one_bidb(uid):
    from ase.db import connect
    from pymatgen.io.ase import AseAtomsAdaptor
    r = connect(DATA / "bidb.db").get(uid=uid)
    atoms = r.toatoms()
    atoms.pbc = True  # the cell has vacuum along z; periodic copies across it are far apart
    s = AseAtomsAdaptor.get_structure(atoms)
    row = {"uid": uid, "monolayer_uid": r.monolayer_uid, "formula": s.composition.reduced_formula,
           "space_group": r.space_group, "Eb_meV_A2": r.get("binding_energy_zscan"),
           "slide_stability": r.get("slide_stability"), "interlayer_exchange": r.interlayer_magnetic_exchange}
    try:
        # two bilayers (ReBr3, MnPS3) store only the starting moments of the calculation
        row.update(check(s, r.get("magmoms", r.initial_magmoms)))
    except Exception as e:
        row.update(stage="unparsed", error=f"{type(e).__name__}: {e}"[:200])
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db", choices=["magndata", "bidb"])
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--fresh", action="store_true", help="ignore and rewrite the cache")
    a = ap.parse_args()
    RESULTS.mkdir(exist_ok=True)
    cache = RESULTS / f"{a.db}_screen.jsonl"
    done = {}
    if cache.exists() and not a.fresh:
        for line in cache.read_text().splitlines():
            d = json.loads(line)
            done[d.get("label", d.get("uid"))] = d
    if a.db == "magndata":
        jobs = [p for p in sorted((DATA / "magndata").glob("*.mcif")) if p.stem not in done]
        fn = one_magndata
    else:
        from ase.db import connect
        jobs = [r.uid for r in connect(DATA / "bidb.db").select(interlayer_magnetic_state="AFM")
                if r.uid not in done]
        fn = one_bidb
    print(f"{len(done)} cached, {len(jobs)} to run", flush=True)
    with open(cache, "w" if a.fresh else "a") as f, Pool(a.workers, maxtasksperchild=20) as pool:
        for k, row in enumerate(pool.imap_unordered(fn, jobs), 1):
            row = {key: (float(v) if hasattr(v, "dtype") else v) for key, v in row.items()}
            f.write(json.dumps(row) + "\n")
            f.flush()
            done[row.get("label", row.get("uid"))] = row
            if k % 50 == 0:
                print(f"{k}/{len(jobs)}", flush=True)
    df = pd.DataFrame(list(done.values()))
    df["passed"] = df.stage == "passed"
    df.to_csv(RESULTS / f"{a.db}_screen.csv", index=False)
    reached = df.stage.map({s: i for i, s in enumerate(STAGES)}).fillna(-1)
    print(f"entries {len(df)}")
    for i, s in enumerate(STAGES):
        print(f"reached {s}: {(reached >= i).sum()}")


if __name__ == "__main__":
    main()

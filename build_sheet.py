"""Merge the screens into the candidate sheet.

    python build_sheet.py [--nemad DIR]   ->  results/inplane_FM_interlayer_AFM_candidates.csv

Needs results/magndata_screen.csv and results/bidb_screen.csv (screen.py), data/c2db/ (fetch.py c2db)
and the NEMAD tables of the ML for Magnets project (--nemad, the folder holding [2]-clean/ and
[3]-processed/).
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from pymatgen.core import Composition

import literature as lit

ROOT = Path(__file__).parent
RESULTS = ROOT / "results"
NEMAD_DEFAULT = "/scratch/gpfs/BERNEVIG/ak9089/2026 - ML for Magnets/[1]-data"
BORDERLINE = 0.95  # gap ratios from 0.90 up to here are flagged
Q_ZERO = 0.05     # a spiral wave vector up to this length counts as ferromagnetic (ScCl2 has 0.050)
NEMAD_EXCLUDE = {"Ga2NiS4": "its one experimental entry, 0.08 K, is not a Neel temperature"}


def reduced(formula):
    try:
        return Composition(formula).reduced_formula
    except Exception:
        return None


def nemad_tn(folder):
    """Measured Neel temperature per reduced formula: the median of the experimental entries of the
    cleaned NEMAD tables, for formulas the curated classifier set labels antiferromagnetic from a
    Neel temperature (formulas with conflicting FM and AFM reports are not in that set)."""
    folder = Path(folder)
    cls = pd.read_csv(folder / "[3]-processed/classifier/classifier_dataset.csv")
    afm = set(cls[cls.label_source == "neel_temp"].formula.map(reduced))
    tab = pd.concat([pd.read_csv(folder / f"[2]-clean/{f}_cleaned.csv") for f in ("f1", "f2")])
    tab = tab[tab.neel_K.notna() & (tab.experimental == True)]  # noqa: E712, the column holds booleans
    tab["red"] = tab.formula.map(reduced)
    med = tab[tab.red.isin(afm)].groupby("red").neel_K.median()
    return med.drop([f for f in NEMAD_EXCLUDE if f in med.index])


def c2db_parent(uid):
    """Evidence on one monolayer: ('Q', |Qmin|) from a spin-spiral calculation, ('J', J) from the
    nearest-neighbour exchange only, or ('none', None)."""
    f = ROOT / "data/c2db" / f"{uid}.txt"
    vals = dict((line.split(" ", 1) + [""])[:2] for line in f.read_text().splitlines()) if f.exists() else {}
    if vals.get("Qmin", "").strip():
        return "Q", float(np.linalg.norm([float(x) for x in vals["Qmin"].split()]))
    if vals.get("J_meV", "").strip():
        return "J", float(vals["J_meV"])
    return "none", None


def c2db_verdict(uids, rep):
    """C2DB evidence for a composition. A spin spiral beats an exchange constant beats nothing; the
    parent of the representative stacking (rep) is used when it carries the strongest kind, otherwise
    the first parent that does. Returns (text for the sheet, 'confirmed' | 'contradicted' | 'undetermined')."""
    rank = {"Q": 2, "J": 1, "none": 0}
    ev = {u: c2db_parent(u) for u in uids}
    best = max(rank[k] for k, _ in ev.values())
    kind, v = ev[rep] if rank[ev[rep][0]] == best else next(e for e in ev.values() if rank[e[0]] == best)
    if kind == "Q":
        return ("Q=0", "confirmed") if v <= Q_ZERO else (f"Q={v:.3f}", "contradicted")
    if kind == "J":
        return f"J={v:.1f} (no spiral calc)", ("undetermined" if v > 0 else "contradicted")
    return "no data", "undetermined"


def confidence(eb):
    if pd.isna(eb):
        return ""
    return "high (Eb<=30)" if eb <= 30 else "moderate (30-100)" if eb <= 100 else "low (Eb>100, likely chemically bound)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nemad", default=NEMAD_DEFAULT)
    a = ap.parse_args()

    mag = pd.read_csv(RESULTS / "magndata_screen.csv")
    mag = mag[mag.passed].copy()
    mag["TN_K"] = pd.to_numeric(mag.TN_K, errors="coerce")
    mag["red"] = mag.formula.map(reduced)
    # one row per material: the determination with the highest ordering temperature
    mag = mag.sort_values(["TN_K", "label"], ascending=[False, True]).drop_duplicates("red")

    bidb = pd.read_csv(RESULTS / "bidb_screen.csv")
    bidb = bidb[bidb.passed].copy()
    bidb["red"] = bidb.formula.map(reduced)
    tn = nemad_tn(a.nemad)

    rows = []
    for red, g in bidb.groupby("red"):
        rep = g.loc[g.Eb_meV_A2.idxmin()]  # the stacking with the lowest binding energy represents it
        text, verdict = c2db_verdict(sorted(set(g.monolayer_uid)), rep.monolayer_uid)
        rows.append({"red": red, "formula": rep.formula, "source": "BiDB", "evidence": "DFT bilayer",
                     "TN_K": tn.get(red, np.nan), "TN_source": "NEMAD" if red in tn.index else "",
                     "in_plane_C2DB": text, "c2db": verdict, "gap_ratio": rep.gap_ratio, "contact": rep.contact,
                     "Eb_meV_A2": rep.Eb_meV_A2, "slide_stability": rep.slide_stability,
                     "n_AFM_stackings": len(g), "space_group": rep.space_group, "source_id": rep.monolayer_uid,
                     "doi": lit.SPIN_DOI.get(rep.formula, "")})
    pred = pd.DataFrame(rows).set_index("red")

    out = []
    for _, m in mag.iterrows():
        row = {"formula": m.formula, "source": "MAGNDATA", "evidence": "experimental structure",
               "TN_K": m.TN_K, "TN_source": "MAGNDATA", "in_plane_C2DB": "measured structure", "c2db": "",
               "gap_ratio": m.gap_ratio, "contact": m.contact, "space_group": m.parent_sg,
               "source_id": f"MAGNDATA-{m.label}", "doi": m.doi}
        if m.red in pred.index:  # also predicted: keep the measured structure, add the BiDB columns
            p = pred.loc[m.red]
            row.update(source="both", in_plane_C2DB=p.in_plane_C2DB, c2db=p.c2db, Eb_meV_A2=p.Eb_meV_A2,
                       slide_stability=p.slide_stability, n_AFM_stackings=p.n_AFM_stackings)
            pred = pred.drop(m.red)
        out.append(row)
    measured = pd.DataFrame(out).sort_values("TN_K", ascending=False)
    pred = pred.reset_index(drop=True).sort_values(["TN_K", "formula"], ascending=[False, True], na_position="last")
    added = pd.DataFrame([{**r, "source": "literature", "evidence": "experimental (added manually)",
                           "TN_source": "literature", "in_plane_C2DB": "not in C2DB", "source_id": r["doi"],
                           "flags": "absent from MAGNDATA and BiDB; added from literature"} for r in lit.ADDED])
    sheet = pd.concat([measured, pred, added], ignore_index=True)

    def flags(r):
        f = [r["flags"]] if isinstance(r.get("flags"), str) and r["flags"] else []  # r.flags is pandas' own attribute
        if r.formula in lit.NOTES:
            f.append(lit.NOTES[r.formula])
        if r.c2db == "contradicted":
            f.append("C2DB: layer not FM in plane")
        if pd.notna(r.gap_ratio) and round(r.gap_ratio, 2) < BORDERLINE:
            f.append("gap ratio borderline")
        return "; ".join(f)

    sheet["flags"] = sheet.apply(flags, axis=1)
    sheet["vdW_confidence"] = sheet.Eb_meV_A2.map(confidence)
    sheet["spin_orientation"] = [r.get("spin_orientation") if isinstance(r.get("spin_orientation"), str)
                                 else lit.SPIN.get(r.formula, "") for _, r in sheet.iterrows()]
    sheet["literature_name"] = [r.literature_name if isinstance(r.get("literature_name"), str)
                                else lit.LITERATURE_NAME.get(r.formula, "") for _, r in sheet.iterrows()]
    sheet["TN_K"] = sheet.TN_K.round(1)  # the NEMAD median of MnI2 is 3.95
    sheet["gap_ratio"] = sheet.gap_ratio.round(2)
    sheet["Eb_meV_A2"] = sheet.Eb_meV_A2.round(1)
    sheet["n_AFM_stackings"] = sheet.n_AFM_stackings.astype("Int64")
    cols = ["formula", "source", "evidence", "TN_K", "TN_source", "in_plane_C2DB", "gap_ratio", "contact",
            "Eb_meV_A2", "vdW_confidence", "slide_stability", "n_AFM_stackings", "space_group", "source_id",
            "flags", "spin_orientation", "doi", "literature_name"]
    sheet[cols].to_csv(RESULTS / "inplane_FM_interlayer_AFM_candidates.csv", index=False)

    n_pred = (sheet.source == "BiDB").sum()
    v = sheet[sheet.source.isin(["BiDB", "both"])].c2db.value_counts()
    print(f"{len(sheet)} candidates: {(sheet.source != 'BiDB').sum()} measured "
          f"({sheet.source.isin(['MAGNDATA', 'both']).sum()} MAGNDATA, {(sheet.source == 'literature').sum()} literature), "
          f"{n_pred} predicted only; {(sheet.source == 'both').sum()} in both databases")
    print(f"C2DB on the {sheet.source.isin(['BiDB', 'both']).sum()} BiDB compositions: {v.to_dict()}; "
          f"contradicted among predicted only: {((sheet.source == 'BiDB') & (sheet.c2db == 'contradicted')).sum()}")
    print(f"measured TN: {sheet.TN_source.value_counts().to_dict()}")


if __name__ == "__main__":
    main()

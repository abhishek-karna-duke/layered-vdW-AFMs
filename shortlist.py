"""The clean candidate list for Stuart Parkin's group: colour-coded sections, plain columns, one PDF.

    python shortlist.py [--tn CSV]   ->  results/shortlist/{shortlist.csv, fits.csv, shortlist.pdf}

Needs the candidate sheet (build_sheet.py), results/bidb_screen.csv, data/bidb.db, data/c2db and
data/c2db_measured (fetch.py c2db, fetch.py c2db_measured), the MAGNDATA mcifs and the Neel
predictions of the ML for Magnets models (--tn, a csv with material_id and xgb_tn_mean).

Measured rows are the MAGNDATA and literature rows of the sheet plus literature.METALS. Predicted
rows are BiDB-only rows whose parent monolayer is dynamically stable and at most EHULL_MAX above the
hull, and whose most strongly bound slide-stable stacking has antiparallel layers, not tied with a
parallel one. Rows with C2DB's spin spiral at Q=0 form the predicted sections; rows C2DB contradicts
form their own last section. literature.CHECKS drops rows whose measured order or bulk structure
rules them out. Metal or insulator comes from C2DB: an HSE gap means insulator; with no HSE gap, a
zero gap in both the C2DB monolayer (PBE) and the BiDB bilayer (PBE+U) means metal; otherwise
insulator with no gap shown. Every in-plane lattice is a C2DB single layer, and the lattice fits use
pymatgen's ZSL matcher.
"""
import argparse
import gzip
import re
import sqlite3
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from ase.db import connect
from pymatgen.analysis.interfaces.zsl import ZSLGenerator
from pymatgen.core import Composition
from pymatgen.io.cif import CifParser

import fetch
import literature as lit

warnings.filterwarnings("ignore")
ROOT = Path(__file__).parent
RES = ROOT / "results"
OUT = RES / "shortlist"
TN_DEFAULT = ("/scratch/gpfs/BERNEVIG/ak9089/2026 - ML for Magnets/[5]-results/"
              "predictions_inference-magnets_20261130_164946_formulas_20261130.csv")
EXPT_GAP = Path("/scratch/gpfs/BERNEVIG/ak9089/bandgap-model/01_data/expt_gap")
EHULL_MAX = 0.1   # eV/atom above the hull for a predicted monolayer
MAG_MIN = 0.3     # muB, as in the screen
ONE_AXIS = 0.1    # in-plane energy split, as a fraction of the out-of-plane cost, that counts as one axis
TIE = 0.05        # meV/A^2: stackings closer than this in binding energy are tied
STRETCH = 0.02    # largest strain for a lattice fit
MAX_AREA = 300    # A^2, largest supercell area searched
PARTNERS = {"graphite": "C", "hBN": "BN", "WSe2": "WSe2", "CrSBr": "CrSBr", "Fe3GeTe2": "Fe3GeTe2",
            "Cr2Ge2Te6": "CrGeTe3"}
OLSEN_DOI = "10.1038/s41524-024-01318-2"
SECTIONS = [  # key, title, line under the title, colour
    ("meas_metal", "Measured metals", "", "#1f7a6d"),
    ("pred_metal", "Predicted metals", "", "#6fae9f"),
    ("meas_ins", "Measured insulators", "CrSBr is the reference: semiconductor, one in-plane spin axis, TN 132 to 140 K.", "#2d5b8a"),
    ("pred_ins", "Predicted insulators", "", "#86a6c9"),
    ("conflict", "Predicted, theory conflict",
     "Theory conflict: spin-spiral calculations by Thomas Olsen's group at DTU (C2DB) find the single layer is not "
     f"ferromagnetic (<a href=\"https://doi.org/{OLSEN_DOI}\">Sødequist and Olsen, npj Comput. Mater. 10, 170 (2024)</a>). "
     "We list these as potentially problematic; the single-layer result may not hold in the bulk crystal.", "#b07a3c"),
]


def red(f):
    return Composition(f).reduced_formula


@lru_cache(None)
def c2db_page(path):
    """Numbers from one saved C2DB page, plus its uid, cell and number of magnetic atoms."""
    path = Path(path)
    page = gzip.decompress(path.read_bytes()).decode()
    v = {k: x.strip() for k, x in (line.split(" ", 1) for line in fetch.page_numbers(page).splitlines())}
    v = {k: (float(x) if re.fullmatch(r"-?[\d.]+", x) else (x or None)) for k, x in v.items()}
    v["c2db_uid"] = path.with_name(path.name[:-8] + ".txt").read_text().split("\n", 1)[0].split(" ")[1]
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", re.sub(r"<script.*?</script>", " ", page, flags=re.S)))
    m = re.search(r"Lengths \[Å\] ([\d.]+) ([\d.]+) [\d.]+ Angles \[°\] [\d.]+ [\d.]+ ([\d.]+)", t)
    v["a"], v["b"], v["gamma"] = (float(x) for x in m.groups()) if m else (np.nan,) * 3
    tab = t[t.find("Local magnetic moment"):]
    tab = tab[:tab.find("E i =")]
    v["n_mag"] = sum(abs(float(x)) > MAG_MIN for x in re.findall(r"\d+ [A-Z][a-z]? (-?[\d.]+) -?[\d.]+", tab))
    return v


def spin(v):
    """Easy direction from C2DB (it lists E_z - E_x and E_z - E_y) and how firmly the spins hold it:
    the energy to turn them to the next easiest of x, y, z, in micro-eV per magnetic atom."""
    if v.get("mae_xz_meV") is None or not v.get("n_mag"):
        return None, np.nan
    ex, ey = -v["mae_xz_meV"], -v["mae_yz_meV"]
    e = sorted([ex, ey, 0.0])
    firm = 1000 * (e[1] - e[0]) / v["n_mag"]
    if e[0] == 0.0:
        return "out of plane", firm
    one = abs(ex - ey) >= ONE_AXIS * (0.0 - min(ex, ey))  # in-plane split against the out-of-plane cost
    return ("in plane, one axis" if one else "in plane, no preferred axis"), firm


def spin_text(t):
    """A measured direction in the sheet's words, in the three categories of the list."""
    t = str(t).lower() if isinstance(t, str) else ""
    if not t:
        return None
    if "out-of-plane" in t or "out of plane" in t:
        return "out of plane"
    if "easy plane" in t or "inferred" in t:
        return "in plane, no preferred axis"
    return "in plane, one axis" if "axis" in t else "in plane, no preferred axis"


def spin_mcif(label):
    """Measured direction from a MAGNDATA file: the largest moment against the stacking axis c. The
    halides it is used for have trigonal layers, so an in-plane moment has no strongly preferred axis."""
    st = CifParser(ROOT / f"data/magndata/{label}.mcif").parse_structures(primitive=False)[0]
    mm = [np.array(m.global_moment) for m in st.site_properties["magmom"]]
    m = max(mm, key=np.linalg.norm)
    c = st.lattice.matrix[2]
    cos = abs(m @ c) / np.linalg.norm(m) / np.linalg.norm(c)
    return "out of plane" if cos > 0.7 else "in plane, no preferred axis"


def expt_gaps():
    """Measured band gaps per reduced formula from the local sets: SpringerMaterials, Zhuo 2018 and
    the Borlido benchmark."""
    out = {}
    s = pd.read_csv(EXPT_GAP / "springer_gap/processed/springer_gap_by_formula.csv")
    m = pd.read_json(EXPT_GAP / "matminer/expt_gap.json.gz", orient="split")
    b = pd.read_csv(EXPT_GAP / "borlido_revised/revised_bandgap_benchmark.csv")
    for f, g in list(zip(s.reduced_formula, s.gap_expt)) + list(zip(m.formula, m["gap expt"])) + list(zip(b.Composition, b.Experimental)):
        try:
            out.setdefault(red(f), []).append(float(g))
        except Exception:
            pass
    return out


def vecs(a, b, g):
    g = np.radians(g)
    return np.array([[a, 0, 0], [b * np.cos(g), b * np.sin(g), 0]])


def fit(cand, partner):
    """Smallest-area ZSL match of two in-plane lattices (a, b, gamma) and its largest principal strain."""
    best = None
    gen = ZSLGenerator(max_area=MAX_AREA, max_length_tol=STRETCH, max_angle_tol=0.01)
    for m in gen(vecs(*cand), vecs(*partner)):
        f, s = np.array(m.film_sl_vectors)[:, :2].T, np.array(m.substrate_sl_vectors)[:, :2].T
        F = s @ np.linalg.inv(f)
        strain = np.abs(np.linalg.eigvalsh((F.T @ F - np.eye(2)) / 2)).max()
        if strain <= STRETCH and (best is None or m.match_area < best[0]):
            best = (m.match_area, strain)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tn", default=TN_DEFAULT)
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)

    sheet = pd.read_csv(RES / "inplane_FM_interlayer_AFM_candidates.csv")
    tn = pd.read_csv(a.tn).set_index("material_id").xgb_tn_mean
    gaps = expt_gaps()

    # C2DB monolayers: by BiDB old uid, and the lowest-hull one per formula for measured compounds
    c2 = {p.name[:-8]: p for d in ("c2db", "c2db_measured") for p in (ROOT / "data" / d).glob("*.html.gz")}
    by_formula = {}
    for p in (ROOT / "data/c2db_measured").glob("*.html.gz"):
        v = c2db_page(p)
        f = red(re.sub(r"^\d+|-\d+$", "", v["c2db_uid"]))
        if v.get("ehull_eV_atom") is not None and (f not in by_formula or v["ehull_eV_atom"] < by_formula[f]["ehull_eV_atom"]):
            by_formula[f] = v

    # BiDB bilayers and monolayer cells
    db = sqlite3.connect(ROOT / "data/bidb.db")
    txt = pd.read_sql("select id, key, value from text_key_values where key in ('uid', 'monolayer_uid', "
                      "'interlayer_magnetic_state', 'slide_stability')", db).pivot(index="id", columns="key", values="value")
    num = pd.read_sql("select id, key, value from number_key_values where key in ('binding_energy_gs', "
                      "'interlayer_magnetic_exchange', 'gap_pbe', 'icsd_id', 'cod_id')", db).pivot(index="id", columns="key", values="value")
    bil = txt.join(num).dropna(subset=["monolayer_uid"])
    cells = {r.uid: tuple(r.toatoms().cell.cellpar()[[0, 1, 5]]) for r in connect(ROOT / "data/bidb.db").select("ehull")}
    mono_f = {}
    for r in connect(ROOT / "data/bidb.db").select("ehull"):
        mono_f.setdefault(red(r.formula), []).append((r.ehull, r.uid))
    partners = {n: cells[min(mono_f[f])[1]] for n, f in PARTNERS.items()}
    scr = pd.read_csv(RES / "bidb_screen.csv").query("passed")
    scr["red"] = scr.formula.map(red)

    rows, dropped = [], []
    for _, r in sheet.iterrows():
        f, measured = red(r.formula), r.source != "BiDB"
        row = {"formula": r.literature_name if isinstance(r.literature_name, str) else lit.LITERATURE_NAME.get(r.formula, plain(r.formula)), "key": r.formula, "measured": measured,
               "tn_meas": r.TN_K, "tn_pred": tn.get(r.formula, np.nan), "doi": r.doi if isinstance(r.doi, str) else ""}
        if measured:
            v = by_formula.get(f, {})
            row.update(c2db=v, cell=(v["a"], v["b"], v["gamma"]) if v else None, coupling="opposite (measured)",
                       spin_dir=spin_text(r.spin_orientation) or (spin_mcif(r.source_id[9:]) if str(r.source_id).startswith("MAGNDATA-") else None),
                       spin_src="measured", bulk_known=True, bilayer_gap=None,
                       check=f"MAGNDATA neutron structure: ferromagnetic layers stacked antiparallel" if str(r.source_id).startswith("MAGNDATA-") else "")
        else:
            if r.in_plane_C2DB == "Q=0":
                group = "pred"
            elif "not FM in plane" in str(r["flags"]):
                group = "conflict"
            else:
                continue  # undetermined: listed in the report only
            g = bil[bil.monolayer_uid.isin(set(scr[scr.red == f].monolayer_uid)) & (bil.slide_stability == "Stable")]
            if g.empty:
                dropped.append((r.formula, "no slide-stable stacking in BiDB"))
                continue
            g = g.sort_values("binding_energy_gs", ascending=False)
            top = g.iloc[0]
            if top.interlayer_magnetic_state != "AFM" or ((g.binding_energy_gs > top.binding_energy_gs - TIE) & (g.interlayer_magnetic_state != "AFM")).any():
                dropped.append((r.formula, "most strongly bound stacking has parallel layers, or ties with one"))
                continue
            v = c2db_page(c2[top.monolayer_uid])
            if v.get("dyn_stable") != "Yes" or v.get("ehull_eV_atom") is None or v["ehull_eV_atom"] > EHULL_MAX:
                dropped.append((r.formula, f"single layer unstable (dynamically stable {v.get('dyn_stable')}, {v.get('ehull_eV_atom')} eV/atom above hull)"))
                continue
            d, s = spin(v)
            n2 = 2 * v["n_mag"] if v.get("n_mag") else np.nan
            row.update(group=group, c2db=v, cell=cells.get(top.monolayer_uid), spin_dir=d, spin_src="DFT",
                       coupling=1e6 * top.interlayer_magnetic_exchange / n2, bilayer_gap=top.gap_pbe,
                       bulk_known=pd.notna(top.get("icsd_id")) or pd.notna(top.get("cod_id")), check="")
        rows.append(row)
    for m in lit.METALS:
        rows.append({"formula": m["formula"], "key": m["formula"], "measured": True, "tn_meas": m["TN_K"],
                     "tn_pred": tn.get(m["formula"], np.nan), "doi": m["doi"], "c2db": {}, "cell": None,
                     "coupling": "opposite (measured)", "spin_dir": spin_text(m["spin"]), "spin_src": "measured",
                     "bulk_known": True, "metal_measured": True, "check": m["note"]})

    out = []
    for row in rows:
        ck = getattr(lit, "CHECKS", {}).get(row["key"])
        if ck:
            row["check"], row["check_doi"] = ck[1], ck[2]
            if ck[0] == "drop":
                dropped.append((row["formula"], ck[1]))
                continue
        v = row["c2db"]
        hse, pbe = v.get("gap_hse_eV"), v.get("gap_pbe_eV")
        if row.get("metal_measured"):
            row["kind"], row["gap"] = "metal", None
        elif hse is not None:
            row["kind"], row["gap"] = "insulator", hse
        elif pbe == 0 and (row.get("bilayer_gap") in (None, 0) or row["bilayer_gap"] == 0):
            row["kind"], row["gap"] = "metal", None
        else:
            row["kind"], row["gap"] = "insulator", None
        eg = gaps.get(red(row["key"])) if not row["formula"].startswith("(") else None
        row["expt_gap"] = float(np.median(eg)) if eg else None
        if row["measured"] and eg is not None and (np.median(eg) > 0) != (row["kind"] == "insulator"):
            row["kind"] = "insulator" if np.median(eg) > 0 else "metal"
            row["check"] += "; metal or insulator set by the measured gap"
        d, s = spin(v) if v else (None, np.nan)
        if row["spin_src"] == "DFT" or not row.get("spin_dir"):
            row["spin_dir"] = row.get("spin_dir") or d
        row["firm"] = s
        row["mirror"] = {"Yes": "yes", "No": "no"}.get(v.get("inversion"), "")
        row["fits"] = {n: (fit(row["cell"], p) if row["cell"] else None) for n, p in partners.items()}
        if row["measured"]:
            row["section"] = "meas_metal" if row["kind"] == "metal" else "meas_ins"
        else:
            row["section"] = "conflict" if row["group"] == "conflict" else ("pred_metal" if row["kind"] == "metal" else "pred_ins")
        out.append(row)

    df = pd.DataFrame(out)
    order = {k: i for i, (k, *_) in enumerate(SECTIONS)}
    df["o1"] = df.section.map(order)
    df["o2"] = ~df.bulk_known.astype(bool)
    df["o3"] = df.spin_dir != "in plane, one axis"
    df["o4"] = -df.tn_meas.fillna(-1)
    df = df.sort_values(["o1", "o3", "o2", "o4", "formula"]).reset_index(drop=True)
    write(df, partners)
    return df, dropped, sheet


def fmt(x, nd=0):
    return "" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:.{nd}f}"


def plain(f):
    """CrCuP2S6 rather than CrCu(PS3)2."""
    return re.sub(r"(?<=[A-Za-z])1(?![\d.])", "", Composition(f).formula.replace(" ", "")) if "(" in f and not f.startswith("(") else f


def write(df, partners):
    fits_rows = []
    for _, r in df.iterrows():
        for n, ft in r.fits.items():
            fits_rows.append({"material": r.formula, "partner": n, "area_A2": fmt(ft[0], 1) if ft else "",
                              "strain_pct": fmt(100 * ft[1], 2) if ft else ""})
    pd.DataFrame(fits_rows).to_csv(OUT / "fits.csv", index=False)
    df["fits_on"] = df.fits.map(lambda d: ", ".join(n for n, ft in d.items() if ft))
    df["a_b"] = df.cell.map(lambda c: f"{c[0]:.2f}, {c[1]:.2f}" if c else "")
    cols = {"section": "section", "formula": "material", "kind": "metal_or_insulator", "gap": "band_gap_HSE_eV",
            "expt_gap": "measured_gap_eV", "tn_meas": "TN_measured_K", "tn_pred": "TN_predicted_K", "spin_dir": "spin_direction",
            "spin_src": "spin_direction_source", "firm": "spin_hold_ueV_per_magnetic_atom",
            "coupling": "layer_coupling_ueV_per_magnetic_atom", "mirror": "mirror_symmetric_layer", "a_b": "a_b_A",
            "fits_on": "fits_on_under_2pct", "bulk_known": "bulk_crystal_known", "doi": "reference_doi",
            "check": "literature_check", "check_doi": "literature_check_doi"}
    csv = df.reindex(columns=list(cols)).rename(columns=cols)
    csv["layer_coupling_ueV_per_magnetic_atom"] = csv["layer_coupling_ueV_per_magnetic_atom"].map(
        lambda x: x if isinstance(x, str) else fmt(x))
    csv.to_csv(OUT / "shortlist.csv", index=False)
    pdf(df)


def pdf(df):
    """The list as an A4 landscape PDF drawn with matplotlib: a coloured band per section."""
    import textwrap
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.patches import Rectangle

    W, H, M = 11.69, 8.27, 0.4                     # page and margin, inches
    heads = [("Material", "", 1.05), ("Metal or\ninsulator,\ngap (eV)", "C2DB single\nlayer, HSE", 0.85),
             ("TN\nmeasured\n(K)", "MAGNDATA,\nNEMAD, paper", 0.62), ("TN\npredicted\n(K)", "our model, not\nvery good yet", 0.62),
             ("Spin direction", "measured if known,\nelse C2DB", 1.3), ("Spin hold", "μeV per\nmagnetic atom\nC2DB single layer", 0.66),
             ("Layer coupling", "μeV per magnetic atom\nBiDB two layers", 1.0), ("Mirror-\nsymmetric\nlayer", "C2DB", 0.55),
             ("a, b (Å)", "C2DB single\nlayer", 0.7), ("Fits on\n(stretch under 2%)", "ZSL match on\nC2DB lattices", 1.8),
             ("Reference", "", 1.7)]
    scale = (W - 2 * M) / sum(w for *_, w in heads)
    xs = np.cumsum([0] + [w * scale for *_, w in heads])[:-1] + M
    RH, HH, SH = 0.155, 0.72, 0.21                 # row, header and section-band heights, inches
    items = []
    for key, title, line, col in SECTIONS:
        g = df[df.section == key]
        sub = textwrap.wrap(re.sub(r"<[^>]+>", "", line), 190) if line else []
        items.append(("sec", f"{title} ({len(g)})", sub, col))
        if g.empty:
            items.append(("none", col))
        for _, r in g.iterrows():
            name = r.formula + (" †" if r.formula in ("EuSn2As2", "EuSn2P2") else "") + (" ◆" if (not r.measured and r.bulk_known) else "")
            kind = r.kind + (f", {r.gap:.2f}" if r.gap is not None and not pd.isna(r.gap) else "")
            coup = r.coupling if isinstance(r.coupling, str) else fmt(r.coupling)
            fits = "all six" if r.fits_on.count(",") == len(PARTNERS) - 1 else r.fits_on
            items.append(("row", [name, kind, fmt(r.tn_meas), fmt(r.tn_pred), r.spin_dir or "", fmt(r.firm), coup,
                                  r.mirror, r.a_b, fits, r.doi], col, r.doi))
    notes = ["A positive layer coupling means neighbouring layers prefer opposite spins (BiDB energy of parallel minus "
             "antiparallel layers, most strongly bound stacking). Spin hold is the energy to turn the spins to the next easiest direction.",
             "† In EuSn2As2 and EuSn2P2 the layers are bonded more tightly than van der Waals (gap ratio 0.77 and 0.76, below the 0.90 cut)."]
    if (~df.measured & df.bulk_known.astype(bool)).any():
        notes.append("◆ The bulk crystal has been made (ICSD or COD); its magnetic order has not been measured.")

    def height(it):
        return SH + 0.14 * len(it[2]) + (0.05 if it[2] else 0) if it[0] == "sec" else RH

    pages, cur, room = [], [], H - 2 * M - 0.9 - HH
    for it in items:
        h = height(it)
        if room - h < (0.55 if it is items[-1] else 0.05) or (it[0] == "sec" and (room - h - 3 * RH < 0.05 or "conflict" in it[1])):
            pages.append(cur)
            cur, room = [], H - 2 * M - 0.2 - HH
        cur.append(it)
        room -= h
    pages.append(cur)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.3})
    with PdfPages(OUT / "shortlist.pdf") as pp:
        for pi, page in enumerate(pages):
            fig = plt.figure(figsize=(W, H))
            ax = fig.add_axes([0, 0, 1, 1])
            ax.set_xlim(0, W)
            ax.set_ylim(H, 0)
            ax.axis("off")
            y = M
            if pi == 0:
                ax.text(M, y + 0.18, "Layered van der Waals magnets with ferromagnetic layers stacked antiparallel",
                        fontsize=13, weight="bold", color="#1d3557")
                ax.text(M, y + 0.42, "Candidates from measured magnetic structures (MAGNDATA), DFT bilayers (BiDB) and papers. "
                        "Metals first; within each section, one in-plane spin axis first.", fontsize=7.6, color="#4a5866")
                ax.text(M, y + 0.58, "Fits on lists the layers a candidate matches with under 2% stretch; all six means graphite, hBN, "
                        "WSe2, CrSBr, Fe3GeTe2 and Cr2Ge2Te6.", fontsize=7.6, color="#4a5866")
                y += 0.75
            for (h, s, _), x in zip(heads, xs):
                ax.text(x + 0.03, y + 0.34, h, fontsize=6.4, weight="bold", va="bottom", color="#1d2733", linespacing=1.05)
                if s:
                    ax.text(x + 0.03, y + 0.38, s, fontsize=5.3, va="top", color="#7a8794", linespacing=1.0)
            y += HH
            ax.plot([M, W - M], [y - 0.02, y - 0.02], color="#1d3557", lw=0.9)
            for it in page:
                if it[0] == "sec":
                    h = height(it)
                    ax.add_patch(Rectangle((M, y), W - 2 * M, h - 0.02, color=it[3], lw=0))
                    ax.text(M + 0.07, y + 0.13, it[1], color="white", weight="bold", fontsize=7.8, va="center")
                    for k, ln in enumerate(it[2]):
                        t = ax.text(M + 0.07, y + 0.27 + 0.13 * k, ln, color="white", fontsize=6.3, va="center")
                        if "Olsen" in ln:
                            t.set_url(f"https://doi.org/{OLSEN_DOI}")
                    y += h
                elif it[0] == "none":
                    ax.add_patch(Rectangle((M, y), 0.05, RH - 0.02, color=it[1], lw=0))
                    ax.text(xs[0] + 0.08, y + RH / 2, "None passed the checks.", style="italic", color="#7a8794", va="center")
                    y += RH
                else:
                    ax.add_patch(Rectangle((M, y), 0.05, RH - 0.02, color=it[2], lw=0))
                    for c, x in zip(it[1], xs):
                        t = ax.text(x + 0.08 if x == xs[0] else x + 0.03, y + RH / 2, c, va="center", color="#1d2733")
                        if c and c == it[3]:
                            t.set_url(f"https://doi.org/{c}")
                            t.set_color("#2d5b8a")
                    ax.plot([M, W - M], [y + RH - 0.01, y + RH - 0.01], color="#dfe4ea", lw=0.4)
                    y += RH
            if pi == len(pages) - 1:
                for k, n in enumerate(notes):
                    ax.text(M, y + 0.15 + 0.14 * k, n, fontsize=6.3, color="#4a5866", va="center")
            ax.text(W - M, H - 0.22, f"page {pi + 1} of {len(pages)}", fontsize=6, color="#7a8794", ha="right")
            pp.savefig(fig)
            plt.close(fig)


if __name__ == "__main__":
    df, dropped, sheet = main()
    print(df.groupby("section", sort=False).size().to_dict())
    for f, why in dropped:
        print(f"dropped {f}: {why}")
    und = sheet[(sheet.source == "BiDB") & (sheet.in_plane_C2DB != "Q=0") & ~sheet["flags"].fillna("").str.contains("not FM in plane")]
    print("undetermined, not listed:", ", ".join(und.formula))

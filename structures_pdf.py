"""One crystal render per page for the candidates kept in results/shortlist/shortlist.csv.

    python structures_pdf.py prep      ->  structures/cif, structures/specs, structures/info.json
    (render: crystal-render prep.py + render.py on every spec, see run_renders.sh written by prep)
    python structures_pdf.py tex       ->  structures/structures.tex, structures/structures.pdf

Measured rows use the measured structure (MAGNDATA parent cell, ICSD 74024 for CuCrP2S6); predicted
rows use the BiDB bilayer of the representative stacking (lowest binding energy among the passing
stackings), with the vacuum cut to 6 A for the drawing.
"""
import json
import re
import sqlite3
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from pymatgen.core import Composition, Lattice, Structure
from pymatgen.core.operations import SymmOp
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.io.cif import CifParser
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

warnings.filterwarnings("ignore")
ROOT = Path(__file__).parent
OUT = ROOT / "results/shortlist/structures"
SKILL = Path.home() / ".claude/skills/crystal-render/scripts"
ORB = "/scratch/gpfs/BERNEVIG/ak9089/envs/orb/bin/python"
VIZ = "/scratch/gpfs/BERNEVIG/ak9089/envs/viz/bin/python"
ICSD = {"CuCrP2S6": ("/scratch/gpfs/BERNEVIG/ak9089/claude_tmp/correlated_icsd/d/MyBaseFileNameCollCode74024.cif", 74024)}
MAJORITY = {"MnBi4Te7": "1.310"}  # mixed Mn/Bi sites: majority atom on each site
EU = {"EuSn2P2": "1.624", "EuSn2As2": "1.644"}
SECTIONS = {"meas_metal": ("Measured metals", "D3E8E1"), "pred_metal": ("Predicted metals", "D3E8E1"),
            "meas_ins": ("Measured insulators", "D6E2F1"), "pred_ins": ("Predicted insulators", "E3E0F0"),
            "conflict": ("Predicted, potentially problematic", "F3E1C7")}


def red(f):
    return Composition(f).reduced_formula


def mcif_majority(path):
    """Expand an mcif with partly occupied sites, keeping the majority species on each site."""
    t = Path(path).read_text()
    cell = [float(re.search(rf"_cell_{k}\s+([\d.]+)", t)[1]) for k in
            ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")]
    block = lambda key: t.split(key, 1)[1].split("loop_", 1)[0]
    ops = re.findall(r"^\s*\d+\s+(\S+?),[+-]1\s*$", block("_space_group_symop_magn_operation.xyz"), re.M)
    cen = re.findall(r"^\s*\d+\s+(\S+?),[+-]1\s*$", block("_space_group_symop_magn_centering.xyz"), re.M)
    sites = {}
    for lab, el, x, y, z, occ in re.findall(r"^(\S+)\s+([A-Z][a-z]?)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([\d.]+)\s*$",
                                            block("_atom_site_occupancy"), re.M):
        key = (float(x), float(y), float(z))
        if float(occ) > sites.get(key, ("", 0))[1]:
            sites[key] = (el, float(occ))
    species, coords = [], []
    for (p, (el, _)) in sites.items():
        for o in ops:
            for c in cen:
                q = SymmOp.from_xyz_str(c).operate(SymmOp.from_xyz_str(o).operate(p)) % 1.0
                if not any(np.allclose(np.minimum(abs(q - r), 1 - abs(q - r)), 0, atol=1e-3) for r in coords):
                    species.append(el)
                    coords.append(q)
    return Structure(Lattice.from_parameters(*cell), species, coords)


def info(s, measured):
    sga = SpacegroupAnalyzer(s, symprec=0.1)
    a, b, c = s.lattice.abc
    al, be, ga = s.lattice.angles
    return {"sg": sga.get_space_group_symbol(), "sgn": sga.get_space_group_number(), "abc": [a, b, c],
            "angles": [al, be, ga], "natoms": len(s), "measured": measured}


def prep():
    d = pd.read_csv(ROOT / "results/shortlist/shortlist.csv")
    d = d[d.lit_status != "drop"] if "lit_status" in d else d
    order = list(SECTIONS)  # the table PDF numbers the kept rows 1 to N in this section order
    d = d.assign(k=d.section.map(order.index)).sort_values("k", kind="stable").reset_index(drop=True)
    sheet = pd.read_csv(ROOT / "results/inplane_FM_interlayer_AFM_candidates.csv")
    labels = {red(r.formula): r.source_id.split("-", 1)[1] for r in sheet.itertuples()
              if str(r.source_id).startswith("MAGNDATA-")}
    labels.update({red(k): v for k, v in EU.items()})
    scr = pd.read_csv(ROOT / "results/bidb_screen.csv")
    scr["red"] = scr.formula.map(red)
    st = scr[scr.slide_stability.str.startswith("Stable")]  # most strongly bound stacking, as in the table
    rep = st.loc[st.groupby("red").Eb_meV_A2.idxmax()].set_index("red")
    from ase.db import connect
    db = connect(ROOT / "data/bidb.db")
    for sub in ("cif", "specs", "png", "npz"):
        (OUT / sub).mkdir(parents=True, exist_ok=True)
    meta, cmds = [], []
    cj = OUT / "icsd_choice.json"
    choice = json.load(open(cj)) if cj.exists() else {}
    for i, r in d.iterrows():
        f, stem = red(r.material), f"{i:02d}_{r.material.replace('(', '').replace(')', '')}"
        m = {"i": i, "no": i + 1, "material": r.material, "section": r.section, "stem": stem,
             "TN_measured": None if pd.isna(r.TN_measured_K) else float(r.TN_measured_K),
             "TN_predicted": None if pd.isna(r.TN_predicted_K) else float(r.TN_predicted_K)}
        if r.material in ICSD:
            path, code = ICSD[r.material]
            s = CifParser(path).parse_structures(primitive=False)[0]
            m["source"] = (f"ICSD {code}", "")
        elif r.material in MAJORITY:
            lab = MAJORITY[r.material]
            s = mcif_majority(ROOT / "data/magndata" / f"{lab}.mcif")
            m["source"] = (f"MAGNDATA {lab}", f"https://www.cryst.ehu.es/magndata/index.php?index={lab}")
            m["note"] = "Mn and Bi share sites; the majority atom is drawn on each."
        elif f in labels and r.section.startswith("meas"):
            lab = labels[f]
            s = CifParser(ROOT / "data/magndata" / f"{lab}.mcif").parse_structures(primitive=False)[0]
            s.remove_site_property("magmom")
            m["source"] = (f"MAGNDATA {lab}", f"https://www.cryst.ehu.es/magndata/index.php?index={lab}")
        elif "path" in choice.get(r.material, {}):
            ch = choice[r.material]
            s = CifParser(ICSD_DIR / ch["path"]).parse_structures(primitive=False)[0]
            if not s.is_ordered:
                s = ordered_majority(s)
                m["note"] = "The ICSD entry has mixed or partly occupied sites; the majority atom is drawn on each."
            s.remove_oxidation_states()
            m["source"] = (f"ICSD {ch['code']}", "")
            if r.material == ALLOY:
                m["note"] = (f"Drawn: {chem(ch['formula'])}, ICSD {ch['code']}, the closest ordered relative; "
                             "the measured compound (Fe$_{0.6}$Co$_{0.4}$)$_5$GeTe$_2$ has Fe and Co on shared sites.")
        elif f in rep.index:
            b = rep.loc[f]
            atoms = db.get(uid=b.uid).toatoms()
            z = atoms.positions[:, 2]
            atoms.positions[:, 2] -= z.min() - 3.0
            cell = atoms.cell.array.copy()
            cell[2] = [0, 0, z.max() - z.min() + 6.0]
            atoms.set_cell(cell)
            s = AseAtomsAdaptor.get_structure(atoms)
            t = ROOT / "data/c2db" / f"{b.monolayer_uid}.txt"
            c2 = t.read_text().split("\n", 1)[0].split(" ", 1)[1].strip() if t.exists() else ""
            m["source"] = (f"BiDB {b.uid}", f"https://c2db.fysik.dtu.dk/material/{c2}" if c2 else "")
            m["note"] = "Bilayer from BiDB in its most strongly bound stacking; c includes vacuum."
        else:
            m["missing"] = "No ordered structure is available; Fe and Co share the metal sites."
            meta.append(m)
            continue
        measured = "BiDB" not in m["source"][0]
        if measured:
            s = SpacegroupAnalyzer(s, symprec=0.1).get_conventional_standard_structure()
        m.update(info(s, measured))
        draw = s.copy()
        if measured and s.lattice.c < 10:  # one layer per cell: draw two cells so the stacking shows
            draw.make_supercell([1, 1, 2])
            m["note"] = (m.get("note", "") + " Drawn as two cells along $c$ to show the stacking; "
                         "the numbers are for one cell.").strip()
        draw.to(filename=str(OUT / "cif" / f"{stem}.cif"))
        spec = {"width_in": 4.2, "dpi": 300, "px_per_A": 150, "turn_deg": 0, "tilt": 0.0,
                "groups": [{"panels": [{"file": str(OUT / "cif" / f"{stem}.cif"), "up": "c"}]}]}
        json.dump(spec, open(OUT / "specs" / f"{stem}.json", "w"), indent=1)
        cmds.append(f"{ORB} {SKILL}/prep.py {OUT}/specs/{stem}.json {OUT}/npz/{stem}.npz && "
                    f"{VIZ} {SKILL}/render.py {OUT}/npz/{stem}.npz {OUT}/png/{stem}.png && echo done {stem}")
        meta.append(m)
    json.dump(meta, open(OUT / "info.json", "w"), indent=1)
    (OUT / "renders.txt").write_text("\n".join(cmds) + "\n")
    print(f"{len(meta)} pages, {len(cmds)} renders queued in {OUT}/renders.txt")


ICSD_DIR = Path("/scratch/gpfs/BERNEVIG/ak9089/2026 - ML for Disorder/data/icsd_cifs/data")
ALLOY = "(Fe0.6Co0.4)5GeTe2"


def ordered_majority(st):
    """Majority species on each site; sites closer than 0.8 A after that are merged."""
    st = st.copy()
    for i, site in enumerate(st):
        sp = max(site.species.items(), key=lambda kv: kv[1])[0]
        st.replace(i, sp.element if hasattr(sp, "element") else sp)
    st.merge_sites(tol=0.8, mode="delete")
    return st


def in_plane(st, hkl):
    """Lengths of the two shortest lattice vectors lying in the layer plane (normal = reciprocal of hkl)."""
    n = st.lattice.reciprocal_lattice.get_cartesian_coords(hkl)
    n = n / np.linalg.norm(n)
    rng = range(-3, 4)
    vs = [st.lattice.get_cartesian_coords([i, j, k]) for i in rng for j in rng for k in rng if (i, j, k) != (0, 0, 0)]
    vs = sorted((v for v in vs if abs(v @ n) < 1e-3), key=np.linalg.norm)
    a = vs[0]
    b = next(v for v in vs if np.linalg.norm(np.cross(a, v)) > 1e-3 * np.linalg.norm(a) * np.linalg.norm(v))
    return sorted([np.linalg.norm(a), np.linalg.norm(b)])


def icsd():
    """For each candidate, the layered ICSD entry with its reduced composition (see the module doc)."""
    import checks
    from pymatgen.core import Element
    d = pd.read_csv(OUT.parent / "numbering.csv")
    table = pd.read_csv(OUT.parent / "shortlist.csv").set_index("material")
    idx = []
    for line in (OUT / "icsd_formula.txt").read_text().splitlines():
        path, f = line.split(":_chemical_formula_sum", 1)
        try:
            idx.append((path, Composition(f.strip().strip("'\""))))
        except Exception:
            pass
    out = {}
    d = d[d.section.isin(["pred_metal", "pred_ins", "conflict"]) | (d.material == ALLOY)]  # the DFT pages and No. 3
    for r in d.itertuples():
        target = Composition("Fe5GeTe2" if r.material == ALLOY else r.material).fractional_composition
        def match(c):
            if r.material == ALLOY:  # any (Fe,Co)5GeTe2
                el = {e.symbol for e in c.elements}
                if not {"Fe", "Ge", "Te"} <= el <= {"Fe", "Co", "Ge", "Te"}:
                    return False
                c = Composition({"Fe": c["Fe"] + c["Co"], "Ge": c["Ge"], "Te": c["Te"]})
            c = c.fractional_composition
            return set(c.elements) == set(target.elements) and all(abs(c[e] - target[e]) < 0.02 for e in target.elements)
        hits = [p for p, c in idx if match(c)]
        rows = []
        for path in hits:
            t = (ICSD_DIR / path).read_text(errors="replace")
            rf = re.search(r"_refine_ls_R_factor_all\s+([\d.]+)", t)
            yr = re.search(r"_journal_year\s+(\d+)", t)
            rows.append((0 if path.startswith("normal") else 1, float(rf[1]) if rf else 9.0, -int(yr[1]) if yr else 0, path))
        ab = table.loc[r.material, "a_b_A"] if r.material in table.index else None
        c2 = sorted(float(x) for x in ab.split(",")) if isinstance(ab, str) else None
        pred = r.section in ("pred_metal", "pred_ins", "conflict")
        chosen, why = None, f"{len(hits)} ICSD entries with this composition"
        for _, rfac, _, path in sorted(rows):
            try:
                st = CifParser(ICSD_DIR / path).parse_structures(primitive=False)[0]
                st = ordered_majority(st) if not st.is_ordered else st
                st.remove_oxidation_states()
                cell = st if len(st) > 1 and checks.sheets(st) else st * [2, 2, 2] if len(st) <= 60 else st
                sh = checks.sheets(cell)
                if not sh:
                    continue
                if pred and c2:
                    ip = in_plane(cell, sh[1])
                    if not all(abs(x / y - 1) < 0.04 for x, y in zip(ip, c2)):  # about 3%: PBE overestimates halide lattices
                        continue
                chosen = {"path": path, "code": re.search(r"CollCode(\d+)", path)[1], "ordered": path.startswith("normal"),
                          "formula": st.composition.reduced_formula, "R": rfac}
                break
            except Exception as e:  # unparsable entries are skipped
                continue
        out[r.material] = chosen or {"none": why}
        print(f"{r.no:2d} {r.material:20s} {len(hits):3d} hits ->",
              f"ICSD {chosen['code']} {chosen['formula']} {'ordered' if chosen['ordered'] else 'majority sites'}" if chosen else "none",
              flush=True)
    json.dump(out, open(OUT / "icsd_choice.json", "w"), indent=1)


def chem(f):
    return re.sub(r"(?<=[A-Za-z)])(\d+(?:\.\d+)?)", r"$_{\1}$", f)


def sg_tex(sym):
    """P-3m1 -> $P\\bar{3}m1$, P6_3/mmc -> $P6_3/mmc$."""
    return "$" + re.sub(r"-(\d)", r"\\bar{\1}", sym) + "$"


def tex():
    from PIL import Image
    meta = json.load(open(OUT / "info.json"))
    num = OUT.parent / "numbering.csv"  # the table's order and numbers win when present
    if num.exists():
        no = pd.read_csv(num).set_index("material")["no"]
        missing = {m["material"] for m in meta} - set(no.index)
        assert not missing, f"not in numbering.csv: {missing}"
        for m in meta:
            m["no"] = int(no[m["material"]])
        meta.sort(key=lambda m: m["no"])
    (OUT / "jpg").mkdir(exist_ok=True)
    for png in (OUT / "png").glob("*.png"):  # JPEG keeps the PDF small enough to email
        Image.open(png).convert("RGB").save(OUT / "jpg" / (png.stem + ".jpg"), quality=90)
    pages = []
    for m in meta:
        title, col = SECTIONS[m["section"]]
        band = (rf"\noindent\colorbox[HTML]{{{col}}}{{\parbox{{\dimexpr\linewidth-2\fboxsep}}{{\strut\small {title}}}}}"
                "\n\n\\vspace{10pt}\n")
        if "missing" in m:
            pages.append(band + rf"{{\LARGE No.\ {m['no']}\quad {chem(m['material'])}}}\par\vspace{{14pt}}{m['missing']}" + "\n")
            continue
        tag = (r"\colorbox[HTML]{2E6E5E}{\textcolor{white}{\small\,Experiment\,}}" if m["measured"]
               else r"\colorbox[HTML]{C2672B}{\textcolor{white}{\small\,DFT\,}}")
        a, b, c = m["abc"]
        al, be, ga = m["angles"]
        name = m["source"][0].replace("_", r"\_")
        src = rf"\href{{{m['source'][1]}}}{{{name}}}" if m["source"][1] else name
        if m["TN_measured"] is not None:
            tn = f"{m['TN_measured']:g} K, measured"
        elif m["TN_predicted"] is not None:
            tn = f"{m['TN_predicted']:.0f} K, predicted by our composition model (not very good yet)"
        else:
            tn = "not known"
        rows = [("Space group", f"{sg_tex(m['sg'])} (No.\\ {m['sgn']})"),
                ("Lattice", f"$a$ = {a:.3f}, $b$ = {b:.3f}, $c$ = {c:.3f} \\AA"),
                ("Angles", f"$\\alpha$ = {al:.2f}, $\\beta$ = {be:.2f}, $\\gamma$ = {ga:.2f}$^\\circ$"),
                ("Atoms in the cell", str(m["natoms"])), ("Source", src),
                ("$T_N$", tn)]
        table = "\n".join(rf"\textcolor{{gray}}{{{k}}} & {v} \\" for k, v in rows)
        note = rf"\par\vspace{{4pt}}{{\small\color{{gray}} {m['note']}}}" if m.get("note") else ""
        col = json.loads(str(np.load(OUT / "npz" / f"{m['stem']}.npz")["spec"]))["element_colors"]  # what render.py drew
        legend = r"\quad ".join(rf"\tikz[baseline=-0.6ex]\draw[fill={{rgb,255:red,{int(c[1:3], 16)};green,{int(c[3:5], 16)};"
                                 rf"blue,{int(c[5:7], 16)}}}, line width=0.3pt] (0,0) circle (0.85ex);\,{e}" for e, c in col.items())
        pages.append(band + rf"{{\LARGE No.\ {m['no']}\quad {chem(m['material'])}}}\hfill {tag}\par\vspace{{8pt}}" + "\n"
                     rf"\begin{{center}}\includegraphics[width=0.62\linewidth,height=0.6\textheight,keepaspectratio]"
                     rf"{{jpg/{m['stem']}.jpg}}\par\vspace{{4pt}}{{\small {legend}}}\end{{center}}" + "\n"
                     rf"\begin{{tabular}}{{@{{}}p{{3.6cm}}l@{{}}}}" + "\n" + table + "\n\\end{tabular}" + note + "\n")
    doc = (r"""\documentclass[11pt]{article}
\usepackage[a4paper,margin=2cm]{geometry}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage{microtype}
\usepackage{graphicx}
\usepackage[table]{xcolor}
\usepackage{tikz}
\usepackage[colorlinks,linkcolor=black,urlcolor={rgb:red,1;green,2;blue,5}]{hyperref}
\pagestyle{empty}
\setlength{\parindent}{0pt}
\renewcommand{\arraystretch}{1.3}
\begin{document}
{\Large\bfseries Crystal structures of the candidates}\par\vspace{6pt}
{\small Candidate list, 30 November 2026. One structure per page, in the order of the candidate table. Experiment marks a
measured structure (MAGNDATA parent cell or ICSD); DFT marks a computed BiDB bilayer. Space groups are from pymatgen
(symmetry tolerance 0.1~\AA) for the structure drawn. Numbers match the candidate table.}
\newpage
""" + "\n\\newpage\n".join(pages) + "\n\\end{document}\n")
    (OUT / "structures.tex").write_text(doc)
    for _ in range(2):
        p = subprocess.run(["pdflatex", "-interaction=nonstopmode", "structures.tex"], cwd=OUT, capture_output=True, text=True)
    if p.returncode:
        print(p.stdout[-3000:])
        raise SystemExit("pdflatex failed")
    print(OUT / "structures.pdf")


if __name__ == "__main__":
    {"prep": prep, "tex": tex, "icsd": icsd}[sys.argv[1]]()

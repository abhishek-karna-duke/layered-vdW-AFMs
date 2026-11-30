"""Typeset results/shortlist/shortlist.csv as a LaTeX table and compile it to shortlist.pdf.

    python shortlist_pdf.py   ->  results/shortlist/tex/shortlist.tex, results/shortlist/shortlist.pdf

Rows the literature check dropped (lit_status == "drop") are left out. Each material links to its
MAGNDATA entry (measured), its C2DB page (predicted) or its paper (literature additions).
"""
import re
import shutil
import subprocess
from pathlib import Path

import pandas as pd
from pymatgen.core import Composition

ROOT = Path(__file__).parent
SL = ROOT / "results/shortlist"
TEX = SL / "tex"

URL = {"MAGNDATA": "https://www.cryst.ehu.es/magndata/", "NEMAD": "http://www.nemad.org/",
       "C2DB": "https://c2db.fysik.dtu.dk/", "BiDB": "https://bidb.fysik.dtu.dk/",
       "ICSD": "https://icsd.products.fiz-karlsruhe.de/", "COD": "https://www.crystallography.net/cod/"}
OLSEN = "10.1038/s41524-024-01318-2"
SECTIONS = [  # key, title, header colour, row colour, line under the title
    ("meas_metal", "Measured metals", "D3E8E1", "F1F8F5", ""),
    ("pred_metal", "Predicted metals", "D3E8E1", "F1F8F5", ""),
    ("meas_ins", "Measured insulators", "D6E2F1", "F2F6FB",
     "CrSBr is the reference, a semiconductor with one in-plane spin axis and TN of 132 to 140 K."),
    ("pred_ins", "Predicted insulators", "E3E0F0", "F6F5FB", ""),
    ("conflict", "Predicted, potentially problematic", "F3E1C7", "FCF6EC",
     r"Spin-spiral calculations by Thomas Olsen's group at DTU (C2DB) find the single layer is not "
     rf"ferromagnetic (\href{{https://doi.org/{OLSEN}}}{{S{{\o}}dequist and Olsen, npj Comput.\ Mater.\ 10, 170 (2024)}}). "
     "We still list them, as potentially problematic, because these high-throughput single-layer calculations may not be conclusive."),
]
SHORT = {"graphite": "graphite", "hBN": "hBN", "WSe2": "WSe$_2$", "CrSBr": "CrSBr", "Fe3GeTe2": "Fe$_3$GeTe$_2$",
         "Cr2Ge2Te6": "Cr$_2$Ge$_2$Te$_6$"}
NOT_VDW = {"EuSn2P2", "EuSn2As2"}


def chem(f):
    """Subscripts for the numbers in a formula: Fe3Co2.5GeTe2 -> Fe$_3$Co$_{2.5}$GeTe$_2$."""
    return re.sub(r"(?<=[A-Za-z)])(\d+(?:\.\d+)?)", r"$_{\1}$", f)


def red(f):
    try:
        return Composition(f).reduced_formula
    except Exception:
        return f


def top_stackings():
    """Reduced formula -> the most strongly bound slide-stable antiparallel BiDB stacking, the one
    shortlist.py takes its numbers from."""
    scr = pd.read_csv(ROOT / "results/bidb_screen.csv")
    scr["red"] = scr.formula.map(red)
    st = scr[scr.slide_stability.str.startswith("Stable")]
    return st.loc[st.groupby("red").Eb_meV_A2.idxmax()].set_index("red")


def links():
    """Reduced formula -> URL of its MAGNDATA entry or its C2DB page."""
    out = {}
    for f, uid in top_stackings().monolayer_uid.items():
        t = ROOT / "data/c2db" / f"{uid}.txt"
        c2 = t.read_text().split("\n", 1)[0].split(" ", 1)[1].strip() if t.exists() else ""
        if c2:
            out[f] = f"https://c2db.fysik.dtu.dk/material/{c2}"
    mag = pd.read_csv(ROOT / "results/magndata_screen.csv")
    sheet = pd.read_csv(ROOT / "results/inplane_FM_interlayer_AFM_candidates.csv")
    labels = {red(r.formula): r.source_id.split("-", 1)[1] for r in sheet.itertuples()
              if str(r.source_id).startswith("MAGNDATA-")}
    labels.update({red(r.formula): r.label for r in mag.itertuples() if red(r.formula) in {red(x) for x in NOT_VDW}})
    for f, lab in labels.items():
        out[f] = f"https://www.cryst.ehu.es/magndata/index.php?index={lab}"
    return out


def c2db_moment(page):
    """Mean moment of the magnetic atoms (above 0.3 muB) on a saved C2DB page."""
    import gzip
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", gzip.decompress(page.read_bytes()).decode()))
    tab = t[t.find("Local magnetic moment"):]
    m = [abs(float(x)) for x in re.findall(r"\d+ [A-Z][a-z]? (-?[\d.]+) -?[\d.]+", tab[:tab.find("E i =")])]
    m = [x for x in m if x > 0.3]
    return (sum(m) / len(m), len(m)) if m else (None, 0)


def extras():
    """Reduced formula -> closest interlayer distance (A, from the screen's gap ratio and contact pair)
    and moment per magnetic atom (muB): measured from the MAGNDATA file for measured compounds, the
    C2DB single layer otherwise."""
    import warnings
    import numpy as np
    from pymatgen.core import Element
    from pymatgen.io.cif import CifParser
    warnings.filterwarnings("ignore")

    def dist(ratio, contact):
        a, b = contact.split("-")
        return ratio * (Element(a).van_der_waals_radius + Element(b).van_der_waals_radius)

    import sqlite3
    out = {}
    db = sqlite3.connect(ROOT / "data/bidb.db")
    exch = dict(db.execute("select t.value, n.value from number_key_values n join text_key_values t on t.id = n.id "
                           "and t.key = 'uid' where n.key = 'interlayer_magnetic_exchange'").fetchall())
    for f, r in top_stackings().iterrows():
        page = ROOT / "data/c2db" / f"{r.monolayer_uid}.html.gz"
        mean, n = c2db_moment(page) if page.exists() else (None, 0)
        out[f] = {"gap": dist(r.gap_ratio, r.contact) if pd.notna(r.gap_ratio) else None, "moment": mean,
                  "coupling": 1e6 * exch[r.uid] / (2 * n) if n and r.uid in exch else None}
    best = {}
    for page in (ROOT / "data/c2db_measured").glob("*.html.gz"):
        t = (ROOT / "data/c2db_measured" / (page.name[:-8] + ".txt")).read_text().splitlines()
        v = dict((line.split(" ", 1) + [""])[:2] for line in t)
        f = red(re.sub(r"^\d+|-\d+$", "", v.get("c2db_uid", "").strip()) or "X")
        e = float(v["ehull_eV_atom"]) if v.get("ehull_eV_atom", "").strip() else 9
        if f not in best or e < best[f][0]:
            best[f] = (e, page)
    for f, (_, page) in best.items():
        out.setdefault(f, {"gap": None})["moment"] = c2db_moment(page)[0]
    mag = pd.read_csv(ROOT / "results/magndata_screen.csv").set_index("label")
    sheet = pd.read_csv(ROOT / "results/inplane_FM_interlayer_AFM_candidates.csv")
    labels = {red(r.formula): r.source_id.split("-", 1)[1] for r in sheet.itertuples()
              if str(r.source_id).startswith("MAGNDATA-")}
    labels.update({red(r.formula): lab for lab, r in mag.iterrows()
                   if isinstance(r.formula, str) and red(r.formula) in {red(x) for x in NOT_VDW}})
    for f, lab in labels.items():
        r = mag.loc[str(lab)] if str(lab) in mag.index else mag.loc[float(lab)]
        st = CifParser(ROOT / "data/magndata" / f"{lab}.mcif").parse_structures(primitive=False)[0]
        m = [np.linalg.norm(x.moment) for x in st.site_properties["magmom"]]
        m = [x for x in m if x > 0.3]
        out.setdefault(f, {}).update(gap=dist(r.gap_ratio, r.contact), moment=sum(m) / len(m) if m else None)
    return out


def num(x, fmt="{:.0f}"):
    return "" if pd.isna(x) else fmt.format(x)


def row(r, link, ex, n):
    name = chem(r.material) + (r"$^\dagger$" if r.material in NOT_VDW else "")
    if r.section in ("pred_metal", "pred_ins", "conflict") and r.bulk_crystal_known:
        name += r"$^\diamond$"
    url = link.get(red(r.material)) or (f"https://doi.org/{r.reference_doi}" if isinstance(r.reference_doi, str) else "")
    name = rf"\href{{{url}}}{{{name}}}" if url else name
    gap = "metal" if r.metal_or_insulator == "metal" else (num(r.band_gap_HSE_eV, "{:.2f}") or "insulator")
    tnm = "" if pd.isna(r.TN_measured_K) else (f"{r.TN_measured_K:.1f}".rstrip("0").rstrip("."))
    if r.material == "(Fe0.6Co0.4)5GeTe2" and tnm:
        tnm += r"$^\S$"
    coup = "measured" if str(r.layer_coupling_ueV_per_magnetic_atom).startswith("opposite") \
        else str(r.layer_coupling_ueV_per_magnetic_atom).replace("nan", "")
    fits = "" if pd.isna(r.fits_on_under_2pct) else [s.strip() for s in r.fits_on_under_2pct.split(",")]
    fits = "all six" if len(fits) == 6 else ", ".join(SHORT.get(s, s) for s in fits)
    fits = rf"{{\scriptsize {fits}}}" if fits else ""
    ab = "" if pd.isna(r.a_b_A) else r.a_b_A.replace(", ", ", ")
    spin = "" if pd.isna(r.spin_direction) else r.spin_direction.replace("no preferred axis", "any direction")
    ref = cite(r.reference_doi) if isinstance(r.reference_doi, str) else ""
    mirror = "" if pd.isna(r.mirror_symmetric_layer) else r.mirror_symmetric_layer
    e = ex.get(red(r.material), {})
    if coup == "measured":
        coup = f"{e['coupling']:.0f}" if e.get("coupling") is not None and e["coupling"] > 0 else r"AFM~(exp.)"
    vdw, mom = num(e.get("gap"), "{:.2f}"), num(e.get("moment"), "{:.1f}")
    cells = [str(n), name, gap, tnm, num(r.TN_predicted_K), spin, mom, num(r.spin_hold_ueV_per_magnetic_atom), coup, vdw,
             mirror, ab, fits, ref]
    return " & ".join(cells) + r" \\"


def rank(s):
    """Most useful first: one in-plane spin axis, then higher TN (measured in the measured sections,
    predicted in the predicted ones), then a stronger spin hold."""
    tn = s.TN_measured_K if s.section.iloc[0].startswith("meas") else s.TN_predicted_K
    s = s.assign(_a=(s.spin_direction == "in plane, one axis").astype(int), _t=tn,
                 _h=s.spin_hold_ueV_per_magnetic_atom)
    return s.sort_values(["_a", "_t", "_h"], ascending=False, na_position="last")


CITED = []  # DOIs in order of first citation; the reference list follows this order
ARXIV = {"10.48550/arXiv.2611.20133": {"authors": [["T.", "Rong"], ["L.", "Wu"]], "year": 2026, "volume": "", "page": "",
         "title": "Robust antiferromagnetic ordering above 500 K in a family of bilayer van der Waals materials",
         "journal": "arXiv:2611.20133"}}


def cite(doi):
    if doi not in CITED:
        CITED.append(doi)
    return rf"\href{{https://doi.org/{doi}}}{{[{CITED.index(doi) + 1}]}}"


def tex_text(t):
    t = " ".join(re.sub(r"<[^>]+>", " ", str(t)).split())
    t = re.sub(r"([&%#_])", r"\\\1", t).replace("μ", r"$\mu$")
    for u, l in {"−": "-", "×": r"$\times$", "≈": r"$\approx$", "°": r"$^\circ$", "α": r"$\alpha$", "β": r"$\beta$",
                 "δ": r"$\delta$", "κ": r"$\kappa$", "λ": r"$\lambda$", "π": r"$\pi$", "‐": "-", "’": "'"}.items():
        t = t.replace(u, l)
    return re.sub(r"(?<=[A-Z][a-z]) (\d+) (?=[A-Z])", r"\1", t)  # Crossref's "ZrMn 6 Ge 6" -> ZrMn6Ge6


def reference_list():
    import json
    refs = json.loads((SL / "refs.json").read_text())
    out = []
    for i, doi in enumerate(CITED, 1):
        r = ARXIV.get(doi) or refs.get(doi, {})
        a = r.get("authors") or []
        auth = (f"{a[0][0][:1]}. {a[0][1]}" + (" et al." if len(a) > 1 else "")) if a else ""
        vol = rf" \textbf{{{r.get('volume')}}}" if r.get("volume") else ""
        page = f", {r.get('page')}" if r.get("page") else ""
        out.append(rf"[{i}] {auth}, {tex_text(r.get('title', ''))}, {tex_text(r.get('journal', ''))}{vol}{page} "
                   rf"({r.get('year', '')}), \href{{https://doi.org/{doi}}}{{doi:{tex_text(doi)}}}")
    return "\\par\n".join(out)


def extra_tables(n):
    """The two sections after the main table: rows from literature.py, numbered on from n."""
    import literature as lit
    groups = [("Layered van der Waals antiferromagnets whose layers are not ferromagnetic", "E5E7EB", "F7F8F9",
               "Not what was asked for, since each layer carries no net moment, but the ordering temperatures are far above "
               "room temperature; possibly useful for devices that switch the N\\'eel vector itself.", lit.NOT_A_TYPE_VDW),
              ("Layered antiferromagnets that are not van der Waals", "F2DCDC", "FBF3F3",
               "Ferromagnetic planes stacked antiparallel inside a chemically bonded crystal. They cannot be exfoliated but "
               "could be grown as films, for example by MBE. Kagome compounds come first.", lit.NON_VDW_A_TYPE)]
    body = []
    for title, hc, rc, note, rows in groups:
        body.append(rf"\midrule\rowcolor[HTML]{{{hc}}}\multicolumn{{8}}{{@{{\hspace{{4pt}}}}l}}{{\textbf{{{title}}} ({len(rows)})}} \\")
        body.append(rf"\rowcolor[HTML]{{{hc}}}\multicolumn{{8}}{{@{{\hspace{{4pt}}}}p{{21.4cm}}}}{{\scriptsize {note}}} \\")
        for r in rows:
            n += 1
            tn = f"{r['TN_K']:.0f}" if r["TN_K"] else "above 500"
            src = "paper" if r["tn_src"] == "paper" else tex_text(r["tn_src"])
            order = r["order"].replace("FM ", "ferromagnetic ").replace("G-type, planes not FM", "G-type, planes not ferromagnetic")
            body.append(rf"\rowcolor[HTML]{{{rc}}}{n} & {chem(r['formula'])} & {tn} & {src} & {order} & {chem(r['structure'])} & "
                        rf"{r.get('gap', 'metal')} & {cite(r['doi'])} \\")
    head = (r"\textbf{No.} & \textbf{Material} & \textbf{$T_N$ (K)} & \textbf{$T_N$ source} & \textbf{Magnetic order} "
            r"& \textbf{Structure} & \textbf{Metal or insulator} & \textbf{Ref.} \\" "\n"
            r"\src{} & \src{} & \src{measured} & \src{} & \src{measured magnetic structure} & \src{} & \src{} & \src{} \\")
    spec = "".join(rf">{{\raggedright\arraybackslash}}p{{{w}cm}}" for w in (0.6, 2.6, 1.2, 3.0, 5.6, 3.6, 2.4, 1.2))
    return (r"\newpage" + "\n" + r"{\large\bfseries Related high-temperature layered antiferromagnets}\\[4pt]" + "\n"
            + r"{\small Two groups that fall outside the request but may still be useful. Order types are from the measured "
            r"magnetic structure (MAGNDATA, checked plane by plane) or from the cited neutron study.}\\[4pt]" + "\n"
            + r"\scriptsize\begin{longtable}{@{\hspace{4pt}}" + spec + r"@{}}\toprule" + "\n" + head + "\n"
            + r"\endhead" + "\n" + "\n".join(body) + "\n" + r"\bottomrule\end{longtable}" + "\n")


def main():
    d = pd.read_csv(SL / "shortlist.csv")
    if "lit_status" in d:
        d = d[d.lit_status != "drop"]
    link = links()
    ex = extras()
    head = (r"\textbf{No.} & \textbf{Material} & \textbf{Band gap (eV)} & \textbf{$T_N$ meas.\ (K)} & \textbf{$T_N$ pred.\ (K)} "
            r"& \textbf{Spin direction} & \textbf{Moment ($\mu_B$)} & \textbf{Spin hold ($\mu$eV)} & \textbf{Layer coupling ($\mu$eV)} & \textbf{vdW gap (\AA)} "
            r"& \textbf{Mirror sym.} & \textbf{$a$, $b$ (\AA)} & \textbf{Fits on} & \textbf{Reference} \\" "\n"
            r"\src{} & \src{} & \src{\db{C2DB}, HSE} & \src{\db{MAGNDATA}, \db{NEMAD}, papers} & \src{our model, not very good yet} "
            r"& \src{measured; \db{C2DB} for predicted} & \src{measured, else \db{C2DB}} & \src{\db{C2DB}} & \src{\db{BiDB}} & \src{measured, else \db{BiDB}} & \src{\db{C2DB}} & \src{\db{C2DB}} "
            r"& \src{under 2\% stretch} & \src{} \\")
    body, n, numbering = [], 0, []
    for key, title, hc, rc, line in SECTIONS:
        s = d[d.section == key]
        s = rank(s) if len(s) else s
        if s.empty:
            continue
        body.append(rf"\midrule\rowcolor[HTML]{{{hc}}}\multicolumn{{14}}{{@{{\hspace{{4pt}}}}l}}{{\textbf{{{title}}} ({len(s)})}} \\")
        if line:
            body.append(rf"\rowcolor[HTML]{{{hc}}}\multicolumn{{14}}{{@{{\hspace{{4pt}}}}p{{27.7cm}}}}{{\scriptsize {line}}} \\")
        for r in s.itertuples():
            n += 1
            body.append(rf"\rowcolor[HTML]{{{rc}}}" + row(r, link, ex, n))
            numbering.append({"no": n, "section": key, "material": r.material})
    db = {k: rf"\href{{{v}}}{{{k}}}" for k, v in URL.items()}
    head = re.sub(r"\\db\{(\w+)\}", lambda m: db[m[1]], head)
    tex = rf"""\documentclass[11pt]{{article}}
\usepackage[a4paper,landscape,margin=0.8cm]{{geometry}}
\usepackage[T1]{{fontenc}}
\usepackage{{lmodern}}
\usepackage{{microtype}}
\usepackage{{array,booktabs,longtable}}
\usepackage[table]{{xcolor}}
\usepackage[colorlinks,linkcolor=black,urlcolor={{rgb:red,1;green,2;blue,5}}]{{hyperref}}
\definecolor{{srcgrey}}{{HTML}}{{6B7280}}
\newcommand{{\src}}[1]{{{{\color{{srcgrey}}\tiny #1}}}}
\setlength{{\tabcolsep}}{{3pt}}
\setlength{{\LTpre}}{{4pt}}
\renewcommand{{\arraystretch}}{{1.02}}
\pagestyle{{empty}}
\setlength{{\parindent}}{{0pt}}
\begin{{document}}
{{\Large\bfseries Layered van der Waals magnets with antiparallel ferromagnetic layers}}\\[3pt]
{{\small Candidate list, 30 November 2026}}

\vspace{{6pt}}
{{\small Every candidate has ferromagnetic layers stacked antiparallel across a van der Waals gap. Measured candidates
come from {db["MAGNDATA"]} and the literature; predicted ones are {db["BiDB"]} bilayers whose single layers
{db["C2DB"]} confirms as ferromagnetic, stable within 0.1 eV/atom of the hull. Every row was checked against the
literature, and rows whose measured order or bulk structure disagrees were removed. Material names link to their
database entry or paper. Two further groups at the end list related high-temperature layered antiferromagnets
that fall outside the request. Numbers in brackets refer to the reference list.}}

\vspace{{5pt}}
{{\scriptsize
\begin{{tabular}}{{@{{}}l p{{7.1cm}} l p{{7.1cm}} l p{{6.4cm}}@{{}}}}
\multicolumn{{6}}{{@{{}}l}}{{\small\bfseries Sources and abbreviations}}\\[2pt]
{db["MAGNDATA"]} & magnetic structures measured in experiments, mostly by neutron diffraction (Bilbao Crystallographic Server) &
{db["C2DB"]} & Computational 2D Materials Database (DTU): DFT calculations of single layers &
DFT & density functional theory, a computer calculation, not a measurement \\
{db["NEMAD"]} & Northeast Materials Database: measured ordering temperatures collected from papers &
{db["BiDB"]} & Bilayer Database (DTU): DFT calculations of two stacked layers &
HSE & the more accurate of the two DFT methods for band gaps \\
{db["ICSD"]}, {db["COD"]} & databases of crystal structures that have been made in the lab &
$T_N$ & N\'eel temperature, where the antiparallel order sets in &
vdW, $\mu_B$ & van der Waals; Bohr magneton \\[2pt]
\multicolumn{{6}}{{@{{}}l}}{{Measured sections list compounds whose structure and magnetic order come from experiment; predicted sections list compounds known only from DFT.}}
\end{{tabular}}\par}}

\vspace{{4pt}}
\scriptsize
\begin{{longtable}}{{@{{\hspace{{4pt}}}}>{{\raggedright\arraybackslash}}p{{0.6cm}}
>{{\raggedright\arraybackslash}}p{{2.5cm}}
>{{\raggedright\arraybackslash}}p{{1.25cm}}
>{{\raggedright\arraybackslash}}p{{1.6cm}}
>{{\raggedright\arraybackslash}}p{{1.45cm}}
>{{\raggedright\arraybackslash}}p{{2.95cm}}
>{{\raggedright\arraybackslash}}p{{1.3cm}}
>{{\raggedright\arraybackslash}}p{{1.1cm}}
>{{\raggedright\arraybackslash}}p{{1.5cm}}
>{{\raggedright\arraybackslash}}p{{1.25cm}}
>{{\raggedright\arraybackslash}}p{{0.95cm}}
>{{\raggedright\arraybackslash}}p{{1.55cm}}
>{{\raggedright\arraybackslash}}p{{2.85cm}}
>{{\raggedright\arraybackslash}}p{{4.2cm}}@{{}}}}
\toprule
{head}
\endhead
{chr(10).join(body)}
\bottomrule
\end{{longtable}}

\vspace{{-4pt}}
{{\scriptsize\color{{srcgrey}}
Energies in $\mu$eV are per magnetic atom.\\
The vdW gap is the distance between the closest atoms of neighbouring layers.\\
Spin hold is the energy to turn the spins from their preferred direction to the next easiest one.\\
Layer coupling is the energy of parallel minus antiparallel layers in the most strongly bound stacking; positive means neighbouring layers prefer opposite spins; AFM (exp.) means experiments show antiparallel layers but no computed value agrees.\\
Fits on lists the layers a candidate matches with under 2\% stretch in a supercell of at most 300~\AA$^2$ (all six means graphite, hBN, WSe$_2$, CrSBr, Fe$_3$GeTe$_2$ and Cr$_2$Ge$_2$Te$_6$).\\
$^\diamond$\,The bulk crystal has been made ({db["ICSD"]} or {db["COD"]}); its magnetic order has not been measured.\\
$^\dagger$\,The layers are bonded more tightly than van der Waals.\\
$^\S$\,Measured for $x = 0.45$, (Fe$_{{0.55}}$Co$_{{0.45}}$)$_5$GeTe$_2$, A-type order {cite('10.1103/PhysRevMaterials.6.094404')}; 350 K is reported for another Co-doped composition {cite('10.1038/s41427-023-00467-y')}.\par}}
{extra_tables(n)}
\vspace{{8pt}}{{\large\bfseries References}}\\[4pt]
{{\scriptsize
@@REFS@@\par}}
\end{{document}}
"""
    tex = tex.replace("@@REFS@@", reference_list())
    TEX.mkdir(parents=True, exist_ok=True)
    (TEX / "shortlist.tex").write_text(tex)
    for _ in range(2):
        p = subprocess.run(["pdflatex", "-interaction=nonstopmode", "shortlist.tex"], cwd=TEX, capture_output=True, text=True)
    if p.returncode:
        print(p.stdout[-3000:])
        raise SystemExit("pdflatex failed")
    shutil.copy(TEX / "shortlist.pdf", SL / "shortlist.pdf")
    pd.DataFrame(numbering).to_csv(SL / "numbering.csv", index=False)
    print(f"{len(d)} rows:", d.section.value_counts().to_dict())


if __name__ == "__main__":
    main()

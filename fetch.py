"""Download the inputs of the screen into data/.

    python fetch.py magndata   # every commensurate MAGNDATA entry (labels 0.x and 1.x) as .mcif
    python fetch.py bidb       # the BiDB ASE database
    python fetch.py c2db       # C2DB pages of the monolayers behind the BiDB candidates (run after the BiDB screen)

Already downloaded files are skipped, so an interrupted run resumes. Each run appends the date
and what it fetched to data/FETCHED.txt. Run on a login node: compute nodes have no internet.
"""
import datetime
import gzip
import re
import sys
import time
from pathlib import Path

import requests

DATA = Path(__file__).parent / "data"
UA = {"User-Agent": "Mozilla/5.0"}
MAGNDATA = "https://cryst.ehu.es/magndata"
BIDB_URL = "https://2dhub.org/_downloads/ba35c7912de53128685d9d560a3a2f87/bidb.db"
C2DB = "https://c2db.fysik.dtu.dk"


def get(url, timeout=120, tries=3):
    for i in range(tries):
        try:
            r = requests.get(url, headers=UA, timeout=timeout)
            if r.status_code == 200:
                return r
            if r.status_code == 404:
                return None
        except requests.RequestException:
            pass
        time.sleep(5 * (i + 1))
    return None


def log(line):
    DATA.mkdir(exist_ok=True)
    with open(DATA / "FETCHED.txt", "a") as f:
        f.write(f"{datetime.date.today()} {line}\n")


def magndata():
    out = DATA / "magndata"
    out.mkdir(parents=True, exist_ok=True)
    index = get(f"{MAGNDATA}/search.php?show_db=1").text
    # commensurate families: 0.x, 1.x, 1.0.x and 1.1.x (2.x and 3.x are incommensurate)
    labels = sorted(set(re.findall(r"index\.php\?index=([01](?:\.\d+)+)", index)),
                    key=lambda s: tuple(int(p) for p in s.split(".")))
    (out / "index.txt").write_text("\n".join(labels) + "\n")
    missing = []
    for i, lab in enumerate(labels):
        f = out / f"{lab}.mcif"
        if f.exists():
            continue
        r = get(f"{MAGNDATA}/mcif/{lab}.mcif")
        if r is None or "_atom_site" not in r.text:
            missing.append(lab)
        else:
            f.write_text(r.text)
        time.sleep(0.3)
        if i % 100 == 0:
            print(f"{i}/{len(labels)}", flush=True)
    (out / "missing.txt").write_text("\n".join(missing) + ("\n" if missing else ""))
    log(f"magndata: {len(labels)} commensurate labels in the index, {len(missing)} without a file")


def bidb():
    f = DATA / "bidb.db"
    if not f.exists():
        r = get(BIDB_URL, timeout=600)
        f.parent.mkdir(exist_ok=True)
        f.write_bytes(r.content)
    log(f"bidb: {BIDB_URL}")


def c2db():
    """C2DB has no public bulk download, so each parent monolayer's page is fetched by its old uid,
    the identifier BiDB uses. The whole page is kept gzipped next to the numbers parsed from it."""
    import pandas as pd
    out = DATA / "c2db"
    out.mkdir(parents=True, exist_ok=True)
    parents = sorted(set(pd.read_csv("results/bidb_screen.csv").query("passed").monolayer_uid))
    for i, uid in enumerate(parents):
        f, raw = out / f"{uid}.txt", out / f"{uid}.html.gz"
        if raw.exists():
            continue
        hit = get(f"{C2DB}/?filter=olduid={uid}")
        links = sorted(set(re.findall(r'/material/([^"<> ]+)', hit.text))) if hit else []
        save_page(out, uid, links[0] if len(links) == 1 else "")
        print(f"{i + 1}/{len(parents)} {uid}", flush=True)
    log(f"c2db: {len(parents)} parent monolayers")


# C2DB monolayers of the measured compounds that BiDB does not hold, found with C2DB's search by the
# formula of the whole cell (?filter=formula=Cr2P2S8). MnBi4Te7 is not in C2DB.
MEASURED_C2DB = {"CrPS4": ["2CrPS4-1"], "FeBr3": ["2FeBr3-1", "2FeBr3-2"],
                 "CuCrP2S6": ["2CrCuP2S6-1", "2CrCuP2S6-2"], "CuCrP2Se6": ["1CrCuP2Se6-1", "2CrCuP2Se6-1"]}


def c2db_measured():
    """C2DB pages of every monolayer with the composition of a measured candidate: the BiDB
    monolayers by old uid, plus MEASURED_C2DB. The shortlist keeps the lowest energy above hull."""
    from ase.db import connect
    from pymatgen.core import Composition
    import pandas as pd
    out = DATA / "c2db_measured"
    out.mkdir(parents=True, exist_ok=True)
    sheet = pd.read_csv("results/inplane_FM_interlayer_AFM_candidates.csv")
    red = {Composition(f).reduced_formula for f in sheet[sheet.source != "BiDB"].formula}
    olduids = [r.uid for r in connect(DATA / "bidb.db").select("ehull") if Composition(r.formula).reduced_formula in red]
    for uid in olduids:
        if not (out / f"{uid}.html.gz").exists():
            hit = get(f"{C2DB}/?filter=olduid={uid}")
            links = sorted(set(re.findall(r'/material/([^"<> ]+)', hit.text))) if hit else []
            save_page(out, uid, links[0] if len(links) == 1 else "")
    for uids in MEASURED_C2DB.values():
        for u in uids:
            if not (out / f"{u}.html.gz").exists():
                save_page(out, u, u)
    log(f"c2db_measured: {len(olduids)} BiDB monolayers, {sum(map(len, MEASURED_C2DB.values()))} by formula")


def save_page(out, stem, c2db_uid):
    """Write <stem>.html.gz (the whole page) and <stem>.txt (the parsed numbers)."""
    page = get(f"{C2DB}/material/{c2db_uid}", timeout=600) if c2db_uid else None
    if page:
        (out / f"{stem}.html.gz").write_bytes(gzip.compress(page.content))
    (out / f"{stem}.txt").write_text(f"c2db_uid {c2db_uid}\n" + (page_numbers(page.text) if page else ""))
    time.sleep(1)


def page_numbers(html):
    """The magnetic, gap and stability numbers on a C2DB material page, one 'key value' per line."""
    t = re.sub(r"<script.*?</script>", " ", html, flags=re.S)
    t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", t))
    pats = {"J_meV": r"Nearest neighbor exchange coupling \[meV\] (-?[\d.]+)",
            "Qmin": r"Q min \[([-\d. e]+)\]",
            "spiral_bandwidth_meV": r"Spiral bandwidth \[meV\] (-?[\d.]+)",
            "gap_pbe_eV": r"Band gap \(PBE\) \[eV\] (-?[\d.]+)",
            "gap_hse_eV": r"Band gap \(HSE\) \[eV\] (-?[\d.]+)",
            "ehull_eV_atom": r"Energy above hull \[eV/atom\] (-?[\d.]+)",
            "hform_eV_atom": r"Heat of formation \[eV/atom\] (-?[\d.]+)",
            "dyn_stable": r"Dynamically stable (Yes|No)",
            "moment_muB": r"Total magnetic moment \[μ B \] (-?[\d.]+)",
            "spin_axis": r"Spin axis ([xyz])",
            "mae_xz_meV": r"Magnetic anisotropy energy, xz \[meV/unit cell\] (-?[\d.]+)",
            "mae_yz_meV": r"Magnetic anisotropy energy, yz \[meV/unit cell\] (-?[\d.]+)",
            "single_ion_A_meV": r"Single-ion anisotropy \(out-of-plane\) \[meV\] (-?[\d.]+)",
            "aniso_exchange_B_meV": r"Anisotropic exchange \(out-of-plane\) \[meV\] (-?[\d.]+)",
            "n_neighbors": r"Number of nearest neighbors (\d+)",
            "max_Sz": r"Maximum value of S z at magnetic sites (-?[\d.]+)",
            "inversion": r"Inversion symmetry (Yes|No)",
            "bravais_2d": r"2D Bravais type (\w+)",
            "cell_area_A2": r"Unit cell area \[Å 2 \] (-?[\d.]+)",
            "thickness_A": r"Thickness \[Å\] (-?[\d.]+)",
            "fermi_vac_pbe_eV": r"Fermi level wrt\. vacuum \(PBE\) \[eV\] (-?[\d.]+)",
            "vbm_vac_hse_eV": r"VBM wrt\. vacuum \(HSE06\) \[eV\] (-?[\d.]+)",
            "cbm_vac_hse_eV": r"CBM wrt\. vacuum \(HSE06\) \[eV\] (-?[\d.]+)",
            "plasma_x": r"Plasma frequency \(x\) \[eV Å 0\.5 \] (-?[\d.]+)"}
    lines = []
    for k, p in pats.items():
        m = re.search(p, t)
        lines.append(f"{k} {m.group(1).strip() if m else ''}")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    {"magndata": magndata, "bidb": bidb, "c2db": c2db, "c2db_measured": c2db_measured}[sys.argv[1]]()

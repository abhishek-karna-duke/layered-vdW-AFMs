# layered-vdW-AFMs

Screens magnetic-structure and bilayer databases for layered van der Waals magnets that are ferromagnetic within each layer and antiferromagnetic across the layers (A-type), and turns the result into a short, sectioned candidate list with crystal structures. Measured magnetic structures come from MAGNDATA and DFT bilayers from BiDB; C2DB single-layer calculations and a literature check decide which predicted candidates stay.

```
MAGNDATA mcifs ──┐                                           ┌─> results/inplane_FM_interlayer_AFM_candidates.csv (the full sheet)
                 ├─> screen.py (checks.py) ─> build_sheet.py ─┤
BiDB bilayers ───┘                                           └─> shortlist.py ──┬─> shortlist_pdf.py   ─> shortlist.pdf
C2DB pages, NEMAD TN, papers ──────────────────────────────────────────────────┘ └─> structures_pdf.py ─> structures.pdf
```

## The checks

Every structure must pass three checks, all in [`checks.py`](checks.py):

1. Layered. The Larsen dimensionality algorithm, run on the pymatgen CrystalNN bond graph, must split the cell into at least two 2D sheets and nothing else.
2. Magnetic order. An atom counts as magnetic above 0.3 μB, and at least two layers must hold magnetic atoms. Within each layer the mean moment direction must have length at least 0.98. Consecutive layers must have a cosine of at most −0.95 between their moments, with sizes equal within 15%. The moment of the whole cell must be below 5% of the summed layer moments.
3. Van der Waals gap. The closest pair of atoms in different layers, divided by the sum of their van der Waals radii (pymatgen values), must be at least 0.90 when rounded to two decimals. Every layer must also be charge neutral. When all layers have one composition they are neutral because the cell is. Otherwise each site of the whole cell gets one oxidation state, from bond-valence sums (pymatgen BVAnalyzer) or else from the most likely charge-balanced guess with the oxidation states seen in ICSD, and the states of each layer must sum to zero.

## The full sheet

[`build_sheet.py`](build_sheet.py) merges the two screens into one row per composition.

- A MAGNDATA material is one row, taken from its determination with the highest ordering temperature.
- A BiDB composition is one row, represented by its passing stacking with the lowest binding energy; `n_AFM_stackings` counts all of its passing stackings.
- A composition found in both keeps the measured structure and gets the BiDB columns.
- `in_plane_C2DB` gives the strongest C2DB evidence on the parent single layers. A spin-spiral wave vector up to 0.05 counts as ferromagnetic and a longer one contradicts it; with only an exchange constant, a negative value contradicts and a positive one leaves the question open.
- The measured TN comes from MAGNDATA, from the papers for the literature additions in [`literature.py`](literature.py), and otherwise from the median of NEMAD's experimental entries.

## The shortlist

[`shortlist.py`](shortlist.py) filters the sheet into the list sent to collaborators.

1. Measured rows (MAGNDATA, literature, and the measured layered metals in `literature.METALS`) are kept when the literature confirms ferromagnetic layers stacked antiparallel.
2. Predicted rows are kept when the C2DB single layer is ferromagnetic (spin spiral at Q = 0), dynamically stable and at most 0.1 eV/atom above the hull, and when the most strongly bound slide-stable BiDB stacking has antiparallel layers.
3. Predicted rows that C2DB contradicts go to a last section, listed as potentially problematic.
4. `literature.CHECKS` drops every row whose measured magnetic order or bulk structure rules it out, with the DOI of the paper that does.

Metal or insulator comes from the C2DB HSE gap of the single layer. C2DB has no HSE gap for any material its PBE gap calls a metal, so those count as metals only when the BiDB bilayer gap (PBE+U) is zero as well. Lattice matches to graphite, hBN, WSe2, CrSBr, Fe3GeTe2 and Cr2Ge2Te6 use pymatgen's ZSL matcher on the C2DB single-layer lattices. The predicted TN comes from the composition models of the ML for Magnets project and is labelled as rough.

[`shortlist_pdf.py`](shortlist_pdf.py) typesets the list with LaTeX: one row per candidate with a serial number, colour-shaded sections, a sources-and-abbreviations box, a source line under every column, numbered citations and a reference list. Two further groups from `literature.py` follow the main table: layered van der Waals antiferromagnets whose layers are not ferromagnetic, and layered antiferromagnets that are not van der Waals (kagome and others). Their order types come from the MAGNDATA file, checked plane by plane, where one exists.

[`structures_pdf.py`](structures_pdf.py) draws one structure per page, numbered as in the table. Measured rows use the MAGNDATA parent cell or an ICSD entry of the same layered form; predicted rows without one use the BiDB bilayer in the stacking the table takes its numbers from. Each page is tagged Experiment or DFT.

## A worked example

The fresh run of the screen analysed 1,728 of 2,331 MAGNDATA entries and 469 BiDB antiferromagnetic bilayers. The three checks left 12 MAGNDATA entries (11 materials) and 366 BiDB bilayers (96 compositions), which with three literature additions make the 103-row sheet. The shortlist keeps 34 rows: 3 measured metals, 12 measured insulators, 6 predicted insulators and 13 potentially problematic ones. 31 of them come from the sheet and 3 are measured metals added from the literature.

## Environments and machine paths

Use Python 3.11 with [`requirements.txt`](requirements.txt), plus `pdflatex` with the booktabs, longtable, colortbl and hyperref packages. The structure pages also need the crystal-render scripts and their two environments.

These paths are specific to the cluster the code was written on. Change them before running elsewhere.

| File | Setting | Content |
|---|---|---|
| `build_sheet.py` | `NEMAD_DEFAULT` | folder with the cleaned NEMAD tables (or pass `--nemad`) |
| `shortlist.py` | `TN_DEFAULT` | CSV of predicted Néel temperatures (or pass `--tn`) |
| `shortlist.py` | `EXPT_GAP` | folder of experimental band-gap tables used to check the metal labels |
| `structures_pdf.py` | `SKILL`, `ORB`, `VIZ` | crystal-render scripts and the Python environments that run them |
| `structures_pdf.py` | `ICSD_DIR`, `ICSD` | local ICSD CIF collection and one extra ICSD file |

ICSD cannot be redistributed; without it the structure pages fall back to MAGNDATA and BiDB.

## Usage

```bash
python fetch.py magndata              # login node, about 15 min
python fetch.py bidb
sbatch slurm/screen.sh                # CPU job: results/magndata_screen.csv and results/bidb_screen.csv
python fetch.py c2db                  # C2DB pages of the BiDB parent single layers
python fetch.py c2db_measured         # C2DB pages of the measured compounds
python build_sheet.py
python shortlist.py                   # results/shortlist/shortlist.csv and fits.csv
python shortlist_pdf.py               # results/shortlist/shortlist.pdf and numbering.csv
python structures_pdf.py icsd         # optional: pick ICSD entries for the structure pages
python structures_pdf.py prep         # writes results/shortlist/structures/renders.txt
xargs -P 6 -I{} bash -c '{}' < results/shortlist/structures/renders.txt
python structures_pdf.py tex          # results/shortlist/structures/structures.pdf
```

Downloads that already exist are skipped, so an interrupted fetch resumes. The fetch steps need a node with internet access. `shortlist.py` also writes a quick draft PDF, which `shortlist_pdf.py` replaces with the typeset one.

## Output

```
results/
├── magndata_screen.csv, bidb_screen.csv          # every entry with the stage it reached
├── inplane_FM_interlayer_AFM_candidates.csv      # the full sheet
└── shortlist/
    ├── shortlist.csv                             # the kept rows, every column and its literature check
    ├── fits.csv                                  # lattice matches for every candidate and partner layer
    ├── shortlist.pdf, numbering.csv              # the typeset list and its serial numbers
    ├── refs.json                                 # Crossref metadata of the cited papers
    └── structures/structures.pdf                 # one structure per page, same numbers
```

The candidate list is `results/shortlist/shortlist.pdf`.

## Repository layout

```
fetch.py            downloads MAGNDATA, BiDB and C2DB pages into data/
checks.py           the layered, magnetic-order and gap checks
screen.py           runs the checks on MAGNDATA and BiDB
build_sheet.py      merges the screens into the full sheet
compare.py          cell-by-cell comparison of two sheets
literature.py       literature additions, measured metals, checks and the extra sections
shortlist.py        filters the sheet into the shortlist
shortlist_pdf.py    typesets the shortlist
structures_pdf.py   one structure page per candidate
slurm/              the screen job
```

## Data

`data/` (downloads) and `results/` are not tracked. `data/FETCHED.txt` records the date of each download; MAGNDATA keeps growing, so a later download can add candidates.

## References

- S. V. Gallego et al., MAGNDATA: towards a database of magnetic structures, J. Appl. Cryst. 49, 1750 (2016).
- S. Pakdel et al., High-throughput computational stacking reveals emergent properties in natural van der Waals bilayers, Nat. Commun. 15, 932 (2024).
- S. Haastrup et al., The Computational 2D Materials Database, 2D Mater. 5, 042002 (2018).
- J. Sødequist and T. Olsen, npj Comput. Mater. 10, 170 (2024).
- P. M. Larsen et al., Phys. Rev. Mater. 3, 034003 (2019).
- S. Itani et al., The northeast materials database for magnetic materials (NEMAD).

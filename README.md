# Layered van der Waals magnets

This repo screens databases for layered van der Waals magnets that are ferromagnetic within each layer and antiferromagnetic across the layers. It writes the candidate sheet `results/inplane_FM_interlayer_AFM_candidates.csv`.

## The checks

Every structure must pass three checks, all in `checks.py`:

1. Layered. The Larsen dimensionality algorithm, run on the pymatgen CrystalNN bond graph, must split the cell into at least two 2D sheets and nothing else.
2. Magnetic order. An atom counts as magnetic above 0.3 μB, and at least two layers must hold magnetic atoms. Within each layer the mean moment direction must have length at least 0.98. Consecutive layers must have a cosine of at most −0.95 between their moments, with sizes equal within 15%. The moment of the whole cell must be below 5% of the summed layer moments.
3. Van der Waals gap. The closest pair of atoms in different layers, divided by the sum of their van der Waals radii (pymatgen values), must be at least 0.90 when rounded to two decimals. Every layer must also be charge neutral. When all layers have one composition they are neutral because the cell is. Otherwise each site of the whole cell gets one oxidation state, from bond-valence sums (pymatgen BVAnalyzer) or else from the most likely charge-balanced guess with the oxidation states seen in ICSD, and the states of each layer must sum to zero. A cell with layers of different compositions and no ionic assignment fails. The screen tables record the method, the oxidation states and the layer charges.

## Data

| Source | What is used | How it is obtained |
|---|---|---|
| MAGNDATA | every commensurate magnetic structure (labels 0.x, 1.x, 1.0.x, 1.1.x) | `fetch.py magndata` |
| BiDB (Pakdel et al., Nat. Commun. 15, 932, 2024) | the bilayers whose layers align antiparallel | `fetch.py bidb` |
| C2DB | the spin-spiral wave vector and exchange constant of each parent monolayer | `fetch.py c2db`, page by page, because C2DB has no public bulk download |
| NEMAD | measured Néel temperatures | the cleaned tables of the ML for Magnets project (`--nemad`) |

Downloads go to `data/` and results go to `results/`. Neither folder is tracked. `data/FETCHED.txt` records the date of each download. MAGNDATA keeps growing, so a later download can add candidates.

## Run

Use Python 3.11 with `requirements.txt`. On della that is `/scratch/gpfs/BERNEVIG/ak9089/envs/orb/bin/python`.

```bash
python fetch.py magndata              # login node, about 15 min
python fetch.py bidb
sbatch slurm/screen.sh                # CPU job, writes results/magndata_screen.csv and results/bidb_screen.csv
python fetch.py c2db                  # login node, needs results/bidb_screen.csv
python build_sheet.py
python compare.py REFERENCE.csv       # cell-by-cell difference against an earlier sheet
```

## How the sheet is assembled

- A MAGNDATA material is one row. When it has several determinations, the one with the highest ordering temperature is used. Its gap ratio, contact, space group, temperature and DOI come from that entry.
- A BiDB composition is one row, represented by its passing stacking with the lowest binding energy. `n_AFM_stackings` counts all of its passing stackings.
- A composition found by both databases keeps the measured structure and also gets the BiDB columns.
- `in_plane_C2DB` gives the strongest evidence among the composition's parent monolayers. A spin spiral beats an exchange constant, which beats nothing. The parent of the representative stacking is used when it has the strongest kind of evidence. A wave vector up to 0.05 in length counts as `Q=0` and confirms a ferromagnetic layer, and a longer one contradicts it. With an exchange constant only, negative J contradicts and positive J leaves the question open.
- The measured temperature comes from MAGNDATA for measured structures, from the papers for the three literature additions (`literature.py`), and otherwise from NEMAD. The NEMAD value is the median of the experimental entries, taken only for formulas that the curated classifier set labels antiferromagnetic. One NEMAD value is excluded by hand in `build_sheet.py`.
- The flags mark a contradicted layer, a gap ratio below 0.95, a literature addition, and the notes in `literature.py`.

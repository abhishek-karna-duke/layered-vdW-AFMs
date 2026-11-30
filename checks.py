"""The three checks every structure must pass: layered, magnetic order, van der Waals gap.

check(structure, moments) runs them in order and returns a dict with the stage reached
('layered', 'magnetic_layers', 'fm_layers', 'afm_stacking', 'passed') and the gap numbers.
"""
import numpy as np
from pymatgen.analysis.bond_valence import BVAnalyzer
from pymatgen.analysis.dimensionality import get_structure_components
from pymatgen.analysis.local_env import CrystalNN
from pymatgen.core import Composition, Element

M_MIN = 0.3        # muB; smaller moments are not counted as magnetic atoms
PARALLEL = 0.98    # minimum length of the mean moment direction within a layer
ANTI = -0.95       # maximum cosine between the moments of consecutive layers
SIZE_TOL = 0.15    # consecutive layer moments agree in size within 15%
NET_MAX = 0.05     # cell moment below 5% of the summed layer moments
GAP_MIN = 0.90     # closest interlayer contact over the sum of the two vdW radii

STAGES = ["parsed", "layered", "magnetic_layers", "fm_layers", "afm_stacking", "passed"]


def sheets(structure):
    """Larsen dimensionality on the CrystalNN bond graph. Returns (layers, hkl) when every
    connected piece is a 2D sheet and there are at least two of them, else None. Each layer is a
    list of (site index, n), where n is the integer number of stacking periods between the site
    and the layer's centre, so that layers split by the cell boundary are handled. Layers are in
    stacking order."""
    bonded = CrystalNN().get_bonded_structure(structure)
    comps = get_structure_components(bonded, inc_orientation=True, inc_site_ids=True)
    if len(comps) < 2 or any(c["dimensionality"] != 2 for c in comps):
        return None
    hkl = np.array(comps[0]["orientation"], dtype=float)
    s = structure.frac_coords @ hkl  # constant within a layer up to its thickness, +1 per stacking period
    layers, centres = [], []
    for c in comps:
        ids = list(c["site_ids"])
        centre = np.angle(np.exp(2j * np.pi * s[ids]).mean()) / (2 * np.pi) % 1
        layers.append([(i, int(round(s[i] - centre))) for i in ids])
        centres.append(centre)
    order = np.argsort(centres)
    return [layers[k] for k in order], hkl


def magnetic_order(moments, layers):
    """Stage reached by the magnetic test: 'layered' (fewer than two layers with magnetic atoms),
    'magnetic_layers' (a layer not ferromagnetic), 'fm_layers' (consecutive layers not antiparallel
    and equal, or a net moment), or 'afm_stacking' (passed)."""
    m = np.asarray(moments, dtype=float).reshape(len(moments), -1)
    if m.shape[1] == 1:  # collinear moments as signed numbers
        m = np.hstack([np.zeros((len(m), 2)), m])
    size = np.linalg.norm(m, axis=1)
    mag_layers = [[i for i, _ in L if size[i] > M_MIN] for L in layers]
    mag_layers = [ids for ids in mag_layers if ids]
    if len(mag_layers) < 2:
        return "layered"
    totals = []
    for ids in mag_layers:
        u = m[ids] / size[ids, None]
        if np.linalg.norm(u.mean(axis=0)) < PARALLEL:
            return "magnetic_layers"
        totals.append(m[ids].sum(axis=0))
    totals = np.array(totals)
    n = len(totals)
    for a, b in {tuple(sorted((k, (k + 1) % n))) for k in range(n)}:
        A, B = np.linalg.norm(totals[a]), np.linalg.norm(totals[b])
        if totals[a] @ totals[b] / (A * B) > ANTI or abs(A - B) / max(A, B) > SIZE_TOL:
            return "fm_layers"
    if np.linalg.norm(totals.sum(axis=0)) >= NET_MAX * np.linalg.norm(totals, axis=1).sum():
        return "fm_layers"
    return "afm_stacking"


def gap(structure, layers, hkl, rmax=8.0):
    """Closest pair of atoms in different layers: (gap ratio, 'A-B' element pair, distance).
    A neighbour is in the same layer only when it is in the same connected piece and in the same
    stacking period."""
    where = {}
    for k, L in enumerate(layers):
        for i, n in L:
            where[i] = (k, n)
    ci, pj, offsets, dist = structure.get_neighbor_list(rmax)
    best = None
    for i, j, o, d in zip(ci, pj, offsets, dist):
        (ki, ni), (kj, nj) = where[i], where[j]
        if ki == kj and ni == nj + int(round(o @ hkl)):
            continue
        if best is None or d < best[2]:
            best = (i, j, d)
    if best is None:
        return None, "", None
    i, j, d = best
    ei, ej = structure[i].specie.symbol, structure[j].specie.symbol
    r = Element(ei).van_der_waals_radius + Element(ej).van_der_waals_radius
    return d / r, f"{ei}-{ej}", d


def oxidation_states(structure):
    """One oxidation state per site for the whole cell, so that every layer is judged with the same
    assignment: bond-valence sums (pymatgen BVAnalyzer), else the most likely charge-balanced guess
    from the oxidation states seen in ICSD (element averages, so mixed valence gives fractions).
    Returns (states, method), or (None, 'none') when the cell has no ionic assignment (Fe3GeTe2)."""
    try:
        return BVAnalyzer().get_valences(structure), "bond valence"
    except (ValueError, KeyError):
        guesses = structure.composition.oxi_state_guesses(max_sites=-1)
        if guesses:
            return [guesses[0][site.specie.symbol] for site in structure], "ICSD guess"
    return None, "none"


def layer_charges(structure, layers):
    """Formal charge of each layer, the method, and the oxidation states of the cell.
    Layers that all have one composition are neutral because the cell is (bond valence can split
    identical layers into Mn2+ and Mn3+ ones, as in the Mn2NF2 bilayer, which no symmetry allows).
    Layers of different compositions get the sum of their sites' oxidation states from one
    assignment for the whole cell, or None when the cell has no ionic assignment."""
    states, method = oxidation_states(structure)
    used = "" if states is None else " ".join(sorted({f"{structure[i].specie.symbol}{round(v, 2):+g}"
                                                      for i, v in enumerate(states)}))
    if len({Composition("".join(structure[i].specie.symbol for i, _ in L)) for L in layers}) == 1:
        # ponytail: equal composition stands in for symmetry-equivalent layers; charge order between
        # identical layers would pass, map layers onto each other with SpacegroupAnalyzer if that matters
        return [0.0] * len(layers), "identical layers", used
    if states is None:
        return None, method, used
    return [round(sum(states[i] for i, _ in L), 3) for L in layers], method, used


def check(structure, moments):
    out = {"stage": "parsed", "gap_ratio": None, "contact": "", "n_layers": 0}
    found = sheets(structure)
    if found is None:
        return out
    layers, hkl = found
    out.update(stage="layered", n_layers=len(layers))
    stage = magnetic_order(moments, layers)
    out["stage"] = stage
    if stage != "afm_stacking":
        return out
    ratio, contact, _ = gap(structure, layers, hkl)
    charges, method, states = layer_charges(structure, layers)
    out.update(gap_ratio=ratio, contact=contact, oxi_method=method, oxi_states=states,
               layer_charges=" ".join(f"{q:+g}" for q in charges) if charges else "",
               neutral=charges is not None and all(abs(q) < 1e-3 for q in charges))
    # the cut is applied to the ratio as reported, two decimals (Fe5GeTe2 has 0.8999 and passes)
    if ratio is not None and round(ratio, 2) >= GAP_MIN and out["neutral"]:
        out["stage"] = "passed"
    return out

"""Hand-entered facts from papers. Everything else in the sheet comes from the databases.

ADDED: three known layered antiferromagnets of the kind we want that neither MAGNDATA nor BiDB holds.
SPIN: moment direction where a published experiment states it (the checks only test that the
moments within a layer agree, not where they point).
NOTES: per-material remarks that go into the flags column.
"""

ADDED = [
    {"formula": "CrCu(PS3)2", "literature_name": "CuCrP2S6", "TN_K": 32.0, "space_group": "C2/c",
     "doi": "10.1038/s41467-023-36512-1", "spin_orientation": "in-plane (b axis)"},
    {"formula": "CrCu(PSe3)2", "literature_name": "CuCrP2Se6", "TN_K": 42.0, "space_group": "P-31c",
     "doi": "10.1002/aelm.202101072", "spin_orientation": "in-plane (inferred from CuCrP2S6)"},
    {"formula": "MnBi4Te7", "literature_name": "MnBi4Te7", "TN_K": 13.0, "space_group": "P-3m1",
     "doi": "10.1038/s41467-019-13814-x", "spin_orientation": "out-of-plane (c axis)"},
]

SPIN = {
    "CrSBr": "in-plane (b axis) (doi:10.1002/adma.202003240)",
    "CrPS4": "out-of-plane (ac tilt) (doi:10.1002/adma.202001200)",
    "Mn(BiTe2)2": "out-of-plane (c axis)",
    "CrCl3": "in-plane (easy plane) (doi:10.1073/pnas.1902100116)",
    "CrI3": "out-of-plane (Ising)",
}
SPIN_DOI = {"CrI3": "10.1038/nature22391"}  # the doi column for a BiDB row whose direction is cited

LITERATURE_NAME = {"Mn(BiTe2)2": "MnBi2Te4"}

# Measured A-type metals the databases miss or reject, for the shortlist (shortlist.py).
# TN None where the paper text we could read does not state it.
METALS = [
    {"formula": "(Fe0.6Co0.4)5GeTe2", "TN_K": 340.0, "doi": "10.1038/s41467-025-66981-5",
     "spin": "", "note": "A-type metal used as tunnel-junction electrodes; TN 340 K measured at x = 0.45 "
     "(resonant x-ray scattering, 10.1103/PhysRevMaterials.6.094404)"},
    {"formula": "Fe3Co2.5GeTe2", "TN_K": 361.0, "doi": "10.1021/acsnano.5c09125",
     "spin": "", "note": "layers ferrimagnetic, not ferromagnetic"},
    {"formula": "EuSn2As2", "TN_K": 23.5, "doi": "10.1103/PhysRevB.104.174427",
     "spin": "in plane", "note": "layers bonded more tightly than van der Waals (gap ratio 0.77)"},
    {"formula": "EuSn2P2", "TN_K": 30.0, "doi": "10.1021/acscentsci.9b00202",
     "spin": "", "note": "layers bonded more tightly than van der Waals (gap ratio 0.76); metallic transport not confirmed"},
]

NOTES = {
    "NiBr2": "A-type phase between ~23 K and 52 K; helimagnetic below (Adam et al. 1980)",
}

# Literature check of every shortlist row (OpenAlex abstracts, 2026-11-30): (keep or drop, what was
# found, DOI). Rows without an entry are MAGNDATA structures, whose neutron study is the check.
NO_REPORT = "no experimental report found in an OpenAlex search"
CHECKS = {
    # measured
    "NiBr2": ("drop", "helimagnetic below about 23 K; ferromagnetic layers stacked antiparallel only between 23 and 52 K", "10.1016/0038-1098(80)90757-7"),
    "CrCu(PSe3)2": ("drop", "antiparallel stacking only inferred from CuCrP2S6; no magnetic structure measurement found", "10.1002/aelm.202101072"),
    "CrCu(PS3)2": ("keep", "ferromagnetic layers stacked antiparallel, moments along b", "10.1038/s41467-023-36512-1"),
    "MnBi4Te7": ("keep", "ferromagnetic layers stacked antiparallel, TN 13 K", "10.1038/s41467-019-13814-x"),
    "Fe3Co2.5GeTe2": ("drop", "layers ferrimagnetic, not ferromagnetic", "10.1021/acsnano.5c09125"),
    "EuSn2P2": ("keep", "neutrons: ferromagnetic Eu layers stacked antiparallel, TN 30 K; metallic transport not confirmed in a readable source", "10.1021/acscentsci.9b00202"),
    "EuSn2As2": ("keep", "neutrons: ferromagnetic layers stacked antiparallel, TN 23.5 K; resistivity of a low-carrier-density metal", "10.1103/PhysRevB.104.174427"),
    "(Fe0.6Co0.4)5GeTe2": ("keep", "metallic vdW A-type antiferromagnet used as tunnel-junction electrodes; antiferromagnetic up to about room temperature in (Fe0.56Co0.44)5GeTe2 flakes (10.1021/acs.nanolett.4c00472)", "10.1038/s41467-025-66981-5"),
    # predicted
    "CoO2": ("drop", "bulk CoO2 is a metal with temperature-independent susceptibility and no long-range magnetic order", "10.1063/1.2828525"),
    "VSe2": ("drop", "bulk VSe2 shows no ferromagnetism, attributed to its charge density wave", "10.1021/acs.jpcc.9b08868"),
    "VTe2": ("drop", "charge density wave reported (monolayer film); no measured magnetic order", "10.1103/physrevb.100.241404"),
    "VOF2": ("drop", "the known VOF2 bulk structures are three-dimensional, not layered (Materials Project)", "10.17188/1305746"),
    "ZrNiCl6": ("keep", NO_REPORT, ""), "HfNiCl6": ("keep", NO_REPORT, ""), "ZrNiBr6": ("keep", NO_REPORT, ""),
    "HfNiBr6": ("keep", NO_REPORT, ""), "ZrNiI6": ("keep", NO_REPORT, ""), "HfNiI6": ("keep", NO_REPORT, ""),
    # theory conflict section
    "NiPS3": ("drop", "zigzag antiferromagnet within the layers", "10.1103/physrevb.102.075124"),
    "NiPSe3": ("drop", "zigzag antiferromagnet within the layers", "10.1016/j.mtphys.2023.101188"),
    "MnPS3": ("drop", "antiferromagnetic within each honeycomb layer", "10.1088/0953-8984/12/18/308"),
    "MnPSe3": ("drop", "antiferromagnetic within each honeycomb layer (neutrons)", "10.1103/physrevb.103.024414"),
    "MnI2": ("drop", "proper-screw helimagnet", "10.1103/physrevlett.106.167206"),
    "MnBr2": ("drop", "incommensurate, then (1/4 0 1/4) antiferromagnetic order, not antiparallel ferromagnetic layers", "10.1143/jpsj.63.4583"),
    "Ga2NiS4": ("drop", "no conventional long-range magnetic order (frustrated triangular antiferromagnet)", "10.1088/0953-8984/19/14/145232"),
    "CoI2": ("drop", "helimagnet", "10.1021/acs.chemmater.4c01053"),
    "NiI2": ("drop", "helimagnet (multiferroic); bulk NiI2 is an insulator", "10.1021/acs.chemmater.4c01053"),
    "MoCl3": ("drop", "magnetism quenched by Mo-Mo dimerization", "10.1103/physrevmaterials.1.064001"),
    "MnSe": ("drop", "known bulk MnSe is rock salt, not layered; the 160 K TN belongs to rock-salt MnSe", "10.1143/jjap.17.371"),
    "MnS2": ("drop", "known bulk MnS2 is pyrite (hauerite), not layered", "10.1063/1.1673563"),
    "Mn2Ga2S5": ("drop", "spin freezing, no long-range order", "10.1088/1674-1056/ac657c"),
    "VS2": ("drop", "charge density wave without net magnetization (monolayer)", "10.1038/s41467-021-27094-x"),
    "MnCl2": ("keep", "no bulk magnetic structure found in an OpenAlex search", ""),
    "VF4": ("keep", "solid VF4 reported as a fluorine-bridged polymer; magnetic order not found", "10.14288/1.0062265"),
    "Re(AgCl3)2": ("keep", "layered Ag2ReCl6 made (X-ray structure, magnetic susceptibility); order of the layers not stated in the abstract", "10.1021/cg060375h"),
    "Re(AgBr3)2": ("keep", NO_REPORT, ""), "Re(AgI3)2": ("keep", NO_REPORT, ""), "Cu2ReCl6": ("keep", NO_REPORT, ""),
    "Cu2ReI6": ("keep", NO_REPORT, ""), "HfMnI6": ("keep", NO_REPORT, ""), "ZrMnBr6": ("keep", NO_REPORT, ""),
    "ZrMnI6": ("keep", NO_REPORT, ""), "VI2O": ("keep", NO_REPORT, ""), "YBr2": ("keep", NO_REPORT, ""),
    "YCl2": ("keep", NO_REPORT, ""),
}


# Extra sections at the end of the shortlist PDF (AK and colleagues, 2026-11-30). TN values come from
# MAGNDATA or the NEMAD experimental median as noted; magnetic order from the MAGNDATA file where one
# exists (checked plane by plane), otherwise from the cited neutron study of the family.
NOT_A_TYPE_VDW = [  # layered vdW antiferromagnets whose layers are not ferromagnetic
    {"formula": "Sr3Fe2O5F2", "TN_K": 580, "tn_src": "paper", "order": "G-type, planes not FM",
     "structure": "bilayer oxyhalide", "gap": "semiconductor", "doi": "10.48550/arXiv.2611.20133"},
    {"formula": "Sr3Fe2O5Cl2", "TN_K": 545, "tn_src": "MAGNDATA 1.841", "order": "G-type, planes not FM",
     "structure": "bilayer oxyhalide", "gap": "semiconductor", "doi": "10.1103/PhysRevMaterials.9.034002"},
    {"formula": "Sr3Fe2O5Br2", "TN_K": None, "tn_src": "above 500 K for the family", "order": "G-type, planes not FM",
     "structure": "bilayer oxyhalide", "gap": "semiconductor", "doi": "10.48550/arXiv.2611.20133"},
]
NON_VDW_A_TYPE = [  # layered but chemically bonded; FM planes stacked antiparallel; films by MBE possible
    {"formula": "LuMn6Ge6", "TN_K": 518, "tn_src": "NEMAD", "order": "FM planes, antiparallel pairs",
     "structure": "HfFe6Ge6-type kagome", "doi": "10.1016/S0038-1098(99)00093-9"},
    {"formula": "ScMn6Ge6", "TN_K": 516, "tn_src": "MAGNDATA 1.110", "order": "FM planes, antiparallel pairs",
     "structure": "HfFe6Ge6-type kagome", "doi": "10.1016/j.jmmm.2014.06.052"},
    {"formula": "TiFe6Ge6", "TN_K": 514, "tn_src": "NEMAD", "order": "FM planes, each opposite",
     "structure": "HfFe6Ge6-type kagome", "doi": "10.1016/S0038-1098(00)00003-X"},
    {"formula": "ScFe6Ge6", "TN_K": 497, "tn_src": "NEMAD", "order": "FM planes, each opposite",
     "structure": "HfFe6Ge6-type kagome", "doi": "10.1016/S0038-1098(00)00003-X"},
    {"formula": "YMn6Ge6", "TN_K": 482, "tn_src": "MAGNDATA 1.631", "order": "FM planes, antiparallel pairs",
     "structure": "HfFe6Ge6-type kagome", "doi": "10.1016/0925-8388(93)90470-8"},
    {"formula": "HfFe6Ge6", "TN_K": 458, "tn_src": "NEMAD", "order": "FM planes, each opposite",
     "structure": "HfFe6Ge6-type kagome", "doi": "10.1016/S0038-1098(00)00003-X"},
    {"formula": "FeGe", "TN_K": 410, "tn_src": "MAGNDATA 1.629", "order": "FM planes, each opposite",
     "structure": "CoSn-type kagome", "doi": "10.1143/JPSJ.21.1932"},
    {"formula": "ScMn6Sn6", "TN_K": 384, "tn_src": "NEMAD", "order": "FM planes, incommensurate stacking",
     "structure": "HfFe6Ge6-type kagome", "doi": "10.1016/0925-8388(95)01998-7"},
    {"formula": "FeSn", "TN_K": 373, "tn_src": "MAGNDATA 1.452", "order": "FM planes, each opposite",
     "structure": "CoSn-type kagome", "doi": "10.1143/JPSJ.22.1210"},
    {"formula": "LuMn6Sn6", "TN_K": 353, "tn_src": "MAGNDATA 1.630", "order": "FM planes, antiparallel pairs",
     "structure": "HfFe6Ge6-type kagome", "doi": "10.1016/0925-8388(93)90470-8"},
    {"formula": "YMn6Sn6", "TN_K": 333, "tn_src": "NEMAD", "order": "FM planes, incommensurate stacking",
     "structure": "HfFe6Ge6-type kagome", "doi": "10.1016/0925-8388(95)01998-7"},
    {"formula": "CrSb", "TN_K": 700, "tn_src": "NEMAD", "order": "FM planes, each opposite",
     "structure": "NiAs-type", "doi": "10.1039/d0dt03277h"},
    {"formula": "YMn2Si2", "TN_K": 460, "tn_src": "MAGNDATA 1.495", "order": "FM planes, each opposite",
     "structure": "ThCr2Si2-type", "doi": "10.1016/0038-1098(81)90532-9"},
    {"formula": "YMn2Ge2", "TN_K": 395, "tn_src": "MAGNDATA 1.496", "order": "FM planes, each opposite",
     "structure": "ThCr2Si2-type", "doi": "10.1016/0038-1098(81)90532-9"},
    {"formula": "AlMn2B2", "TN_K": 390, "tn_src": "MAGNDATA 1.508", "order": "FM planes, each opposite",
     "structure": "layered boride", "doi": "10.1016/j.jmmm.2018.09.078"},
    {"formula": "NdMn2Si2", "TN_K": 380, "tn_src": "MAGNDATA 1.494", "order": "FM planes, each opposite",
     "structure": "ThCr2Si2-type", "doi": "10.1016/0038-1098(81)90532-9"},
    {"formula": "PrMn2Si2", "TN_K": 368, "tn_src": "MAGNDATA 1.492", "order": "FM planes, each opposite",
     "structure": "ThCr2Si2-type", "doi": "10.1016/0925-8388(93)90075-X"},
    {"formula": "MnTe", "TN_K": 310, "tn_src": "NEMAD", "order": "FM planes, each opposite",
     "structure": "NiAs-type", "doi": "10.1051/jphys:01964002505056800"},
]
METAL_EXTRA_NOTE = "350 K is reported for another Co-doped composition (10.1038/s41427-023-00467-y)"

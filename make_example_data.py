#!/usr/bin/env python3
"""
Write FAKE example input files for leafplot.py (no real participant data).

The files have the same layout as the PreventE4 exports (same ID / visit /
demographic columns, same targeted oxylipin and FA column names) but every
value is random.  A DHA effect is built in (n-3 FAs, their oxylipins and the
22:6 / 20:5 esterified species rise in the tx = 1 arm) so the plot has
something to show.  The untargeted (Baker) files are species-level, which is
what the leaf plot needs for the PC / PC-P / PE / LPC nodes, with feature
names in the same style as the real Baker export.

Run:  python3 make_example_data.py [outdir]     (default ./example_data)
"""
import os
import sys

import numpy as np
import pandas as pd

rng = np.random.default_rng(2026)
OUT = sys.argv[1] if len(sys.argv) > 1 else "example_data"
os.makedirs(OUT, exist_ok=True)

N_PLASMA, N_CSF = 80, 40           # fake participants


def demog(ids):
    n = len(ids)
    geno = rng.choice(["E3/E3", "E3/E4", "E4/E4", "E2/E3", "E2/E4"], n,
                      p=[.35, .45, .1, .05, .05])
    return pd.DataFrame(dict(
        ID=ids,
        study_arm=rng.choice(["LP", "no-LP"], n),
        clinic_strata=rng.integers(1, 3, n),
        apoe4_new=np.isin(geno, ["E3/E4", "E4/E4", "E2/E4"]).astype(int),
        apoe_genotype=geno,
        agerand2=rng.integers(55, 81, n),
        racecat=rng.integers(1, 6, n),
        sex=rng.integers(0, 2, n),
        hispanic=rng.integers(0, 2, n),
        educ=rng.integers(8, 22, n),
        tx=rng.integers(0, 2, n)))


def values(base, months, tx, effect):
    """Log-normal value per row; 'effect' = log2 fold rise by 6 mo on DHA."""
    subj = rng.normal(0, 0.35, len(months))
    rise = np.where((tx == 1) & (months > 0), effect, 0.0)
    noise = rng.normal(0, 0.30, len(months))
    return np.round(base * 2 ** (subj + rise + noise), 5)


def long(dm, visits):
    rows = dm.loc[dm.index.repeat(len(visits))].reset_index(drop=True)
    rows.insert(1, "_m", np.tile(visits, len(dm)))
    keep = rng.random(len(rows)) > 0.08        # some missed visits
    keep |= rows["_m"].eq(0).values
    return rows[keep].reset_index(drop=True)


# ---------------------------------------------------------------- targeted
TARGET_PLASMA = {  # column: (typical level, log2 DHA effect)
    "X15.HETE": (2.5, 0), "X12.HETE": (3, 0), "X11.HETE": (5, 0),
    "X5.HETE": (3, 0), "X5.6.DiHET": (0.02, 0), "X11.12.DiHET": (0.2, 0),
    "X14.15.DiHET": (0.3, 0), "X14.15.EET": (0.015, 0),
    "X21.HDHA": (6, .9), "X17.HDHA": (0.2, 2.0), "X4.HDHA": (0.8, 2.5),
    "X5.HEPE": (1.0, 1.0), "LXA5": (0.02, .1), "X17.HDPA": (0.5, 1.0),
    "X14.HDPA": (0.8, .8), "X13.HODE": (18, 0), "X9.HODE": (10, 0),
    "X13.OxoODE": (3, 0), "X9.OxoODE": (2, 0), "X9.10.EpOME": (4, 0),
    "X12.13.EpOME": (5, 0), "X9.10.DiHOME": (6, 0), "X12.13.DiHOME": (8, 0),
    "Linoleic.Acid": (300, 0), "Stearodonic.acid": (2, .3),
    "Adrenic.acid": (6, -.2), "Linolenic.Acid": (20, 0),
    "Dihomo.y.linolenic.Acid": (20, 0), "Palmitic.Acid": (250, 0),
    "Oleic.Acid": (280, 0), "AA": (60, .2), "DHA": (25, 1.8),
    "EPA": (12, 1.0), "DPA": (10, -.1),
}
TARGET_CSF = {
    "AA": (1.0, 0), "DHA": (4.5, .6), "EPA": (0.06, 1.0), "DPA": (0.25, .2),
    "PGF2a": (0.02, 0), "TXB2": (0.002, 0), "X15.HETE": (0.002, 0),
    "X11.HETE": (0.008, 0), "X12.HETE": (0.003, 0), "X5.HETE": (0.004, 0),
    "X11.12.DiHET..Norm.area.": (0.0002, 0), "X14.15.DiHET": (0.001, 0),
    "LXA5": (0.02, .9), "X13.HODE": (0.045, 0), "X9.HODE": (0.03, 0),
    "X13.OxoODE": (0.11, 0), "X9.OxoODE": (0.045, 0),
    "X9.10.EpOME": (0.03, 0), "X12.13.EpOME": (0.03, 0),
    "X9.10.DiHOME": (0.01, 0), "X12.13.DiHOME": (0.02, 0),
    "RvE2": (0.001, .3), "RvD4": (0.001, 0), "RvD5": (0.001, .3),
}
DEMOG_COLS = ["study_arm", "clinic_strata", "apoe4_new", "apoe_genotype",
              "agerand2", "racecat", "sex", "hispanic", "educ", "tx"]

ids_p = np.arange(9001, 9001 + N_PLASMA)
ids_c = rng.choice(ids_p, N_CSF, replace=False)     # CSF = LP subset
dm = demog(ids_p)

# plasma targeted (Condition = BL / 6M / 24M)
rows = long(dm, [0, 6, 24])
lp = pd.DataFrame({"ID": rows.ID,
                   "Condition": rows._m.map({0: "BL", 6: "6M", 24: "24M"})})
for c, (b, e) in TARGET_PLASMA.items():
    lp[c] = values(b, rows._m.values, rows.tx.values, e)
lp["DHA.AA"] = lp.DHA / lp.AA
lp["EPA.AA"] = lp.EPA / lp.AA
lp["DPA.AA"] = lp.DPA / lp.AA
lp["X9.10.EpOME.9.10.DiHOME"] = lp["X9.10.EpOME"] / lp["X9.10.DiHOME"]
lp["X12.13.EpOME.12.13.DiHOME"] = lp["X12.13.EpOME"] / lp["X12.13.DiHOME"]
lp["X9.10.EpOME.Linolenic.Acid"] = lp["X9.10.EpOME"] / lp["Linolenic.Acid"]
lp["X12.13.EpOME.Linolenic.Acid"] = lp["X12.13.EpOME"] / lp["Linolenic.Acid"]
lp = pd.concat([lp, rows[DEMOG_COLS]], axis=1)
lp.to_csv(f"{OUT}/PreventE4_Plasma_lipidomics_demog.csv", index=False)

# CSF targeted (Condition = B / F)
dmc = dm[dm.ID.isin(ids_c)].reset_index(drop=True)
rows = dmc.loc[dmc.index.repeat(2)].reset_index(drop=True)
rows.insert(1, "_m", np.tile([0, 6], len(dmc)))
lc = pd.DataFrame({"ID": rows.ID})
for c, (b, e) in TARGET_CSF.items():
    lc[c] = values(b, rows._m.values, rows.tx.values, e)
lc["Condition"] = rows._m.map({0: "B", 6: "F"})
lc = pd.concat([lc, rows[DEMOG_COLS]], axis=1)
lc.to_csv(f"{OUT}/PreventE4_CSF_lipidomics_demog.csv", index=False)

# ---------------------------------------------------------------- untargeted
# Species-level names in the same style as the real Baker export
# (parsed by leafplot.classify()).  Includes a co-eluting feature and an n-6
# 22:5 species, which the leaf plot is meant to drop.
SPECIES = {  # name: (typical level, log2 DHA effect)
    "SPBP.18.1.O2": (600, 0), "Cer.18.1.O2.24.0": (900, 0),
    "PC.16.0_22.6": (300, 1.0), "PC.18.0_22.6": (150, 1.0),
    "PC.16.0.Me_22.6": (20, 1.0),
    "PC.16.0_20.5": (40, 1.5), "PC.18.2_20.5": (15, 1.4),
    "PC.18.0_22.5.n3....PC.20.1_20.4": (25, .3),        # co-eluting: dropped
    "PC.18.0_22.5.n6.": (10, 0),                        # n-6 22:5: dropped
    "PC.16.0_20.4": (400, -.3), "PC.18.0_20.4": (350, -.3),
    "PC.16.0_18.2": (1200, -.1), "PC.18.0_18.2": (700, -.1),
    "PC.P.16.0.22.6": (30, .7), "PC.P.18.0.22.6": (20, .7),
    "PC.P.16.0.20.5": (5, 1.0), "PC.P.18.0.20.4": (25, -.2),
    "PC.P.16.0.18.2": (20, 0),
    "PE.16.0_22.6": (40, .9), "PE.18.0_22.6": (50, .9),
    "PE.16.0_20.5": (6, 1.3), "PE.18.0_22.5.n3.": (8, -.8),
    "PE.18.0_20.4": (90, -.3), "PE.18.0_18.2": (60, -.5),
    "LPC.22.6.0.0": (8, 1.2), "LPC.0.0.22.6": (3, 1.2),
    "LPC.20.5.0.0": (3, 1.5), "LPC.0.0.20.5": (1, 1.5),
    "LPC.0.0.22.5..n3.": (1.5, -.5), "LPC.20.4.0.0": (25, -.2),
    "LPC.18.2.0.0": (90, 0),
}


def baker(dmx, matrix, prefix, scale):
    rows = long(dmx, [0, 6])
    m = rows._m.values
    out = pd.DataFrame({
        "MS.ID": [f"FAKE-{prefix}_{i:03d}_{d} {matrix} {mm}mo.d"
                  for i, (d, mm) in enumerate(zip(rows.ID, m))],
        "Sample.ID": [f"{d} {matrix} {mm}mo" for d, mm in zip(rows.ID, m)],
        "Month": [f"{mm}mo" for mm in m]})
    for c, (b, e) in SPECIES.items():
        out[c] = values(b * scale, m, rows.tx.values, e)
    out["ID"] = rows.ID
    out["visit"] = m
    return pd.concat([out, rows[DEMOG_COLS]], axis=1)


baker(dm, "Plasma", "PLA", 1.0).to_csv(
    f"{OUT}/PreventE4_Baker_Plasma_demog.csv", index=False)
baker(dmc, "CSF", "CSF", 0.01).to_csv(
    f"{OUT}/PreventE4_Baker_CSF_demog.csv", index=False)
print("wrote fake example files to", OUT)

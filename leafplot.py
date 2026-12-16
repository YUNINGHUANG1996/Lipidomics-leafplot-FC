#!/usr/bin/env python3
"""
PreventE4 - ESTERIFICATION + OXYLIPIN LEAF PLOT v9   (n-3 and n-6 only)
Version 9 (revised after reviewer comments).

    oxylipin products <- FA (parent) -> PC   -> LPC
      (utilization)                  -> PC-P
                                     -> PE

Toolkit version: the plotting and statistics are the v9 code unchanged; the
only additions are a command-line interface for the input/output paths and
an optional untargeted (Baker) file, so the plot can be drawn from the
targeted (Louie) oxylipin/FA file alone.

CHANGES FROM v8  (reviewer comments on Figure 4 / Figure 6)
  * LABELS NO LONGER CLIPPED.  v8 sized the canvas from a clamped figure width
    and measured value labels in normal weight, so the bold "+0.86 *" beside
    21-HDHA ran off the left edge and lost the vertical stroke of the "+",
    reading as "-0.86".  v9 measures labels in the weight they are drawn in,
    builds the figure in inches from the data extent (no clamp), and saves
    with bbox_inches="tight", so nothing can be cut off.
  * TRUE MINUS SIGN.  Negative values print with U+2212, so a sign can never
    be confused with a clipped plus.
  * ENZYME NAMES MOVED OFF THE NODES.  ENZYME_MODE = "key" (default) puts a
    small numbered marker ON each arrow and writes the enzyme names to a key
    (leafplot_<matrix>_v9_legend.txt) for the figure legend.  "full" keeps the
    names on the arrows but centres them on the shaft with a white backing,
    and sizes every arrow so its label fits between the two node edges.
    "off" draws no enzyme text at all.
  * BLANK SPACE REMOVED.  Panels are stacked (LAYOUT = "stacked") with each
    panel exactly as tall as its content, LA is no longer drawn
    (DRAW_LA = False), and the output is cropped to the drawn artists.
  * PLA2 LABEL REMOVED from the PC -> LPC arrow.  Plasma LPC comes mainly from
    LCAT and hepatic / endothelial lipases, so the arrow is left unlabelled.
  * TITLE AND FOOTER TEXT REMOVED FROM THE IMAGE.  They are written to the
    legend .txt file instead (SHOW_SUPTITLE / SHOW_FOOTNOTE to restore).
  * Panel letters A / B added to the panel titles.

STATISTICS ARE UNCHANGED.  LA is still computed and stays in the BH-FDR
family (FDR_INCLUDES_LA = True), so q values match the v8 node tables and
Supplementary Tables 4 and 8.  Set it False only if you also regenerate those
tables.

NODE VALUE
  log2FC = mean within-subject log2(6 mo / baseline) in the DHA arm
         - the same quantity in the placebo arm

STATISTICS
  Welch t-test on the subject-level delta (log2 scale), DHA arm vs placebo;
  BH-FDR across every node in the family.

Run:
  python3 leafplot.py                                  # defaults: ./data -> ./LPC_outputs
  python3 leafplot.py --data-dir path/to/csvs --outdir out --matrix Plasma
  python3 leafplot.py --enzyme-mode full --layout side
"""

import argparse
import math
import os
import re
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Circle, FancyArrowPatch

warnings.filterwarnings("ignore")

# ----------------------------------------------------------------------------
# CONFIG  (paths can be overridden on the command line; see main())
# ----------------------------------------------------------------------------
UPLOAD_DIR = "./data"
OUTDIR = "./LPC_outputs"
VERSION = "v9"

MATRICES = ["Plasma", "CSF"]

FDR_ALPHA = 0.05
FC_CUTOFF = math.log2(1.5)   # 0.585
CER_MODE = "total"
DROP_AMBIGUOUS = True
MIN_PAIRS_PER_ARM = 5

DRAW_LA = False              # LA row hidden from the figure
FDR_INCLUDES_LA = True       # ...but kept in the BH family, so q matches v8

ENZYME_MODE = "key"          # "key" | "full" | "off"
LAYOUT = "stacked"           # "stacked" (A above B) | "side" (A beside B)
SHOW_SUPTITLE = False        # title goes in the legend, not the image
SHOW_FOOTNOTE = False        # footer goes in the legend, not the image
PANEL_LETTERS = ("A", "B")

# ----------------------------------------------------------------------------
# SIZE CONTROLS
# ----------------------------------------------------------------------------
R = 15                       # node radius, data units; all spacing scales off it
NODE_DIAM_IN = 0.80          # printed node diameter in inches (sets the scale)

FS_FA = 18.0
FS_CLASS = 18.0
FS_OXY = 18.0
FS_VALUE = 18.0
FS_ENZYME = 15.0             # full enzyme names ("full" mode)
FS_KEY = 13.0                # numbered markers ("key" mode)
FS_PANEL = 30.0
FS_SUPTITLE = 22.0
FS_FOOTNOTE = 12.0
FS_CBAR = 14.0

ARROW_LW = 1.6
ARROW_HEAD = 16
EDGE_LW_SIG = 3.2
EDGE_LW_FDR = 2.0
EDGE_LW_NS = 1.2

OXY_COLOR = "#8a5a2a"
EST_COLOR = "#5a5a5a"

LABEL_PAD = 0.25 * R         # gap between a node edge and its value label
ENZ_MARGIN = 0.40 * R        # clear shaft at each end of an enzyme label
MIN_ARROW_DX = 5.00 * R      # floor on column separation; keeps the fanned
                             # arrows shallow enough to clear the FA value label

SPREAD = 2.30 * R            # vertical gap between PC / PC-P / PE nodes
OXY_GAP = 3.00 * R           # vertical gap between oxylipins on one FA row
PROD_GAP = 2.70 * R
ROW_PAD = 1.55 * R           # clearance between two FA rows
PAD_TOP, PAD_BOT = 1.00 * R, 0.60 * R   # inside each panel, data units

# Figure furniture, inches
MARGIN_IN = 0.25
TITLE_IN = 0.60              # room above each panel for its title
PANEL_GAP_IN = 0.35
CBAR_GAP_IN = 0.30
CBAR_W_IN = 0.22
CBAR_LABEL_IN = 0.90

MIDDLE = ["PC", "PC-P", "PE"]
CHILD = {"PC": "LPC"}

# Esterification arrows.  The PC -> LPC step is deliberately unlabelled:
# in plasma, LPC is produced mainly by LCAT and hepatic / endothelial lipases,
# not by PLA2, so naming one enzyme there would be misleading.
MIDDLE_ARROW_LABEL = {
    "PC":   "ACSL → LPCAT1-4",
    "PC-P": "AGPS → PEDS1",
    "PE":   "ACSL → LPEAT/MBOAT2",
    "LPC":  "",
}

_AA_BRANCH = [
    dict(label="15-HETE", col="X15.HETE", enzyme="15-LOX\n(ALOX15/15B)"),
    dict(label="5-HETE", col="X5.HETE", enzyme="5-LOX\n(ALOX5 + FLAP)"),
]
_EPA_BRANCH = [
    dict(label="5-HEPE", col="X5.HEPE",
         enzyme="5-LOX\n(ALOX5 + FLAP)",
         products=[dict(label="LXA5", col="LXA5",
                        enzyme="12-/15-LOX via LTA$_5$\n(ALOX12 / ALOX15)")]),
]
_EPA_BRANCH_CSF = [
    dict(label="LXA5", col="LXA5",
         enzyme="15-LOX → 5-LOX\n(ALOX15 → ALOX5)"),
]


def _pick(upload_dir, *names):
    """First of several accepted file names that exists (else the first)."""
    for n in names:
        if os.path.exists(f"{upload_dir}/{n}"):
            return f"{upload_dir}/{n}"
    return f"{upload_dir}/{names[0]}"


def build_configs(upload_dir):
    """Input files for each matrix.  'louie' = targeted oxylipin / FA panel
    (required); 'baker' = untargeted lipidomics (optional: without it the
    PC / PC-P / PE / LPC nodes are drawn as 'not detected')."""
    return {
        "Plasma": dict(
            baker=_pick(upload_dir, "PreventE4_Baker_Plasma_demog.csv",
                        "PreventE4_Plasma_Baker_demog.csv"),
            louie=f"{upload_dir}/PreventE4_Plasma_lipidomics_demog.csv",
            visit_map={"BL": 0, "6M": 6, "24M": 24},
            parents=[
                ("DHA", "22:6", "n-3", "DHA"),
                ("EPA", "20:5", "n-3", "EPA"),
                ("DPA", "22:5", "n-3", "DPA"),
                ("AA",  "20:4", "n-6", "AA"),
                ("LA",  "18:2", "n-6", "Linoleic.Acid"),
            ],
            oxylipins={
                "DHA": [
                    dict(label="21-HDHA", col="X21.HDHA",
                         enzyme="CYP $\\omega$-1 hydroxylase\n(CYP4F / CYP2E1)"),
                    dict(label="17-HDHA", col="X17.HDHA",
                         enzyme="15-LOX (ALOX15)"),
                    dict(label="4-HDHA", col="X4.HDHA",
                         enzyme="5-LOX\n(ALOX5 + FLAP)"),
                ],
                "EPA": list(_EPA_BRANCH),
                "DPA": [
                    dict(label="17-HDPA", col="X17.HDPA", enzyme="15-LOX (ALOX15)"),
                    dict(label="14-HDPA", col="X14.HDPA", enzyme="12-LOX (ALOX12)"),
                ],
                "AA":  list(_AA_BRANCH),
            },
        ),
        "CSF": dict(
            baker=_pick(upload_dir, "PreventE4_Baker_CSF_demog.csv",
                        "PreventE4_CSF_Baker_demog.csv"),
            louie=f"{upload_dir}/PreventE4_CSF_lipidomics_demog.csv",
            visit_map={"B": 0, "F": 6},
            parents=[
                ("DHA", "22:6", "n-3", "DHA"),
                ("EPA", "20:5", "n-3", "EPA"),
                ("DPA", "22:5", "n-3", "DPA"),
                ("AA",  "20:4", "n-6", "AA"),
                ("LA",  "18:2", "n-6", None),
            ],
            oxylipins={
                "EPA": list(_EPA_BRANCH_CSF),
                "AA":  list(_AA_BRANCH),
            },
        ),
    }


CONFIGS = build_configs(UPLOAD_DIR)

CASCADE_PAIRS = [("5-HEPE", "LXA5")]

META_COLS = {"Name", "MS.ID", "Sample.ID", "Month", "ID", "visit", "Condition",
             "study_arm", "clinic_strata", "apoe4_new", "apoe_genotype",
             "agerand2", "racecat", "sex", "hispanic", "educ", "tx"}

PRETTY = {"PC-P": "PC-P", "PC-O": "PC-O", "PE-P": "PE-P", "PE-O": "PE-O"}


# ----------------------------------------------------------------------------
# STATISTICS  (pure numpy/math)
# ----------------------------------------------------------------------------
def _betacf(a, b, x, itmax=300, eps=3e-16, fpmin=1e-300):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _betai(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = (math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
             + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lbeta) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lbeta) * _betacf(b, a, 1.0 - x) / b


def welch_ttest(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    na, nb = a.size, b.size
    if na < 2 or nb < 2:
        return np.nan, np.nan
    va, vb = a.var(ddof=1) / na, b.var(ddof=1) / nb
    denom = va + vb
    if denom <= 0:
        return np.nan, np.nan
    t = (a.mean() - b.mean()) / math.sqrt(denom)
    df = denom ** 2 / (va ** 2 / (na - 1) + vb ** 2 / (nb - 1))
    return t, _betai(df / 2.0, 0.5, df / (df + t * t))


def bh_fdr(p):
    p = np.asarray(p, float)
    ok = ~np.isnan(p)
    q = np.full(p.shape, np.nan)
    pv = p[ok]
    n = pv.size
    if n == 0:
        return q
    order = np.argsort(pv)
    ranked = pv[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    q[ok] = out
    return q


# ----------------------------------------------------------------------------
# FEATURE NAME PARSING  (unchanged from v8)
# ----------------------------------------------------------------------------
CHAIN_RE = re.compile(r"(?<!\d)(\d{1,2})\.(\d{1,2})(?!\d)")
NL_RE = re.compile(r"NL\.(\d{1,2})\.(\d{1,2})")
SPH_NACYL_RE = re.compile(r"\.O2?\.(\d{1,2})\.(\d{1,2})")
COELUTION_RE = re.compile(r"\.\.\.+(LPC|LPE|PC|PE|PI|PS|PG|PA|TG|DG|CE|SM|Cer|Hex)\.")
HEAD_RE = re.compile(
    r"^(SHexCer|HexCer|CerP|LPC|LPE|LPI|PC|PE|PI|PS|PG|PA|FFA|TG|DG|CE|SM|Cer|GM|AC)\.")
SPHINGO = {"Cer", "CerP", "SM", "HexCer", "SHexCer", "GM"}


def classify(name):
    m = HEAD_RE.match(name)
    if not m:
        return None
    cls = m.group(1)
    rest = name[len(cls) + 1:]
    sub = ""
    m2 = re.match(r"^([OP])\.", rest)
    if m2:
        sub = "-" + m2.group(1)
        rest = rest[2:]
    ambiguous = bool(COELUTION_RE.search(name))
    if cls in ("TG", "DG"):
        chains = {f"{int(a)}:{int(b)}" for a, b in NL_RE.findall(name)}
    elif cls in SPHINGO:
        chains = {f"{int(a)}:{int(b)}" for a, b in SPH_NACYL_RE.findall(name)}
    else:
        chains = {f"{int(a)}:{int(b)}" for a, b in CHAIN_RE.findall(rest)}
        chains.discard("0:0")
    has_n3, has_n6 = ".n3" in name, ".n6" in name
    omega = "both" if (has_n3 and has_n6) else ("n3" if has_n3 else
                                                ("n6" if has_n6 else None))
    return cls + sub, chains, omega, ambiguous


def match_features(columns, class_key, chain):
    hits = []
    for c in columns:
        p = classify(c)
        if p is None:
            continue
        c_key, chains, omega, ambig = p
        if c_key != class_key or (ambig and DROP_AMBIGUOUS):
            continue
        if chain not in chains:
            continue
        if chain == "22:5" and omega != "n3":
            continue
        hits.append(c)
    return hits


def class_features(columns, class_key):
    return [c for c in columns
            if (p := classify(c)) and p[0] == class_key
            and not (p[3] and DROP_AMBIGUOUS)]


def flatten_oxy(specs):
    out = []
    for s in specs:
        out.append((s, 1))
        for p in s.get("products", []):
            out.append((p, 2))
    return out


def fmt_signed(v):
    """+0.86 / −0.86 with a true minus sign."""
    s = f"{v:+.2f}"
    return s.replace("-", "−")


def run(MATRIX):
    CFG = CONFIGS[MATRIX]
    PARENTS = CFG["parents"]
    OXY = CFG["oxylipins"]

    # ------------------------------------------------------------------------
    # LOAD
    # ------------------------------------------------------------------------
    if os.path.exists(CFG["baker"]):
        baker = pd.read_csv(CFG["baker"])
    else:
        print(f"  (no untargeted file at {CFG['baker']}: PC / PC-P / PE / LPC "
              f"and Baker-FFA parents are drawn as 'not detected', and the "
              f"BH family is smaller than in the paper)")
        baker = pd.DataFrame(columns=["ID", "visit", "tx"])
    louie = pd.read_csv(CFG["louie"])
    if "visit" not in baker.columns and "Month" in baker.columns:
        # Baker exports carry Month = "0mo" / "6mo" / "24mo" instead of visit
        baker["visit"] = pd.to_numeric(
            baker["Month"].astype(str).str.extract(r"(\d+)")[0],
            errors="coerce")
    feat_cols = [c for c in baker.columns if c not in META_COLS]
    baker[feat_cols] = baker[feat_cols].apply(pd.to_numeric, errors="coerce")

    louie = louie.assign(visit=louie["Condition"].map(CFG["visit_map"]))
    louie = louie[louie["visit"].isin([0, 6])].copy()
    tx_baker = baker.groupby("ID")["tx"].first()
    tx_louie = louie.groupby("ID")["tx"].first()

    print(f"=== {MATRIX} ===")
    for _fa, _specs in OXY.items():
        for _spec, _gen in flatten_oxy(_specs):
            if _spec["col"] not in louie.columns:
                print(f"  !! {_spec['label']}: column '{_spec['col']}' missing "
                      f"-> drawn as 'not detected'")

    def wide_pool(df, cols):
        s = df[cols].sum(axis=1, min_count=1)
        tmp = pd.DataFrame({"ID": df["ID"], "visit": df["visit"], "val": s})
        tmp = tmp.pivot_table(index="ID", columns="visit", values="val",
                              aggfunc="mean")
        tmp = tmp.rename(columns={0: "bl", 6: "fu"})
        for c in ("bl", "fu"):
            if c not in tmp.columns:
                tmp[c] = np.nan
        return tmp[["bl", "fu"]]

    def contrast(pool, tx, label):
        d = pool.join(tx.rename("tx"), how="inner").dropna()
        d = d[(d["bl"] > 0) & (d["fu"] > 0)]
        d["delta"] = np.log2(d["fu"]) - np.log2(d["bl"])
        a = d.loc[d.tx == 1, "delta"].values
        b = d.loc[d.tx == 0, "delta"].values
        if len(a) < MIN_PAIRS_PER_ARM or len(b) < MIN_PAIRS_PER_ARM:
            return dict(node=label, log2FC=np.nan, p=np.nan,
                        n_dha=len(a), n_pbo=len(b))
        _t, p = welch_ttest(a, b)
        return dict(node=label, log2FC=float(a.mean() - b.mean()), p=float(p),
                    n_dha=len(a), n_pbo=len(b))

    # ------------------------------------------------------------------------
    # BUILD NODES
    # ------------------------------------------------------------------------
    records, membership = [], []
    DRAWN = MIDDLE + list(CHILD.values())

    for fa, chain, family, louie_col in PARENTS:
        if louie_col and louie_col in louie.columns:
            rec = contrast(wide_pool(louie, [louie_col]), tx_louie, f"{fa}|FA")
            rec.update(source="Louie targeted", n_feat=1, features=louie_col,
                       chain_matched=True)
        else:
            ffa = match_features(feat_cols, "FFA", chain)
            rec = (contrast(wide_pool(baker, ffa), tx_baker, f"{fa}|FA") if ffa
                   else dict(node=f"{fa}|FA", log2FC=np.nan, p=np.nan,
                             n_dha=0, n_pbo=0))
            rec.update(source="Baker FFA", n_feat=len(ffa),
                       features=";".join(ffa), chain_matched=True)
        rec.update(fa=fa, chain=chain, family=family, cls="FA", enzyme="",
                   step=0)
        records.append(rec)

        for spec, gen in flatten_oxy(OXY.get(fa, [])):
            label = f"{fa}|OXY:{spec['label']}"
            col = spec["col"]
            if col in louie.columns:
                rec = contrast(wide_pool(louie, [col]), tx_louie, label)
                rec.update(n_feat=1, features=col)
            else:
                rec = dict(node=label, log2FC=np.nan, p=np.nan, n_dha=0,
                           n_pbo=0, n_feat=0, features="")
            rec.update(fa=fa, chain=chain, family=family,
                       cls=f"OXY:{spec['label']}", source="Louie targeted",
                       chain_matched=True,
                       enzyme=spec["enzyme"].replace("\n", " "), step=gen)
            records.append(rec)

        for cls in DRAWN:
            label = f"{fa}|{cls}"
            chain_matched = True
            if cls == "Cer" and CER_MODE == "total":
                cols = class_features(feat_cols, "Cer")
                chain_matched = False
            else:
                cols = match_features(feat_cols, cls, chain)
            if not cols:
                rec = dict(node=label, log2FC=np.nan, p=np.nan, n_dha=0,
                           n_pbo=0, n_feat=0, features="")
            else:
                rec = contrast(wide_pool(baker, cols), tx_baker, label)
                rec.update(n_feat=len(cols), features=";".join(cols))
            rec.update(fa=fa, chain=chain, family=family, cls=cls,
                       source="Baker untargeted", chain_matched=chain_matched,
                       enzyme=MIDDLE_ARROW_LABEL.get(cls, ""),
                       step=1 if cls in MIDDLE else 2)
            records.append(rec)
            for c in cols:
                membership.append(dict(fa=fa, chain=chain, cls=cls, feature=c))

    res = pd.DataFrame(records)
    in_family = res["fa"].ne("LA") | FDR_INCLUDES_LA
    res["padj"] = np.nan
    res.loc[in_family, "padj"] = bh_fdr(res.loc[in_family, "p"].values)
    res["pass_fdr"] = res["padj"] < FDR_ALPHA
    res["pass_fc"] = res["log2FC"].abs() >= FC_CUTOFF
    res["sig"] = res["pass_fdr"] & res["pass_fc"]

    cols_out = ["fa", "chain", "family", "cls", "step", "enzyme", "source",
                "chain_matched", "n_feat", "n_dha", "n_pbo", "log2FC", "p",
                "padj", "pass_fdr", "pass_fc", "sig", "features"]
    res[cols_out].to_csv(
        f"{OUTDIR}/leafplot_{MATRIX}_{VERSION}_node_stats.csv", index=False)
    pd.DataFrame(membership, columns=["fa", "chain", "cls", "feature"]) \
        .drop_duplicates().to_csv(
        f"{OUTDIR}/leafplot_{MATRIX}_{VERSION}_feature_membership.csv",
        index=False)
    print(f"BH family: {int(res.loc[in_family, 'p'].notna().sum())} nodes "
          f"({'LA included' if FDR_INCLUDES_LA else 'LA excluded'}); "
          f"{int(res['sig'].sum())} pass q < {FDR_ALPHA} and the FC cutoff.")

    # ------------------------------------------------------------------------
    # PLOT SET-UP
    # ------------------------------------------------------------------------
    drawn_parents = [p for p in PARENTS if DRAW_LA or p[0] != "LA"]
    plot_res = res[res["fa"].isin([p[0] for p in drawn_parents])]

    vmax = np.nanmax(np.abs(plot_res["log2FC"].values))
    vmax = 0.1 if not np.isfinite(vmax) or vmax == 0 else float(
        np.ceil(vmax * 20) / 20)
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    cmap = plt.get_cmap("RdBu_r")

    n_mid = len(MIDDLE)
    DY = {c: (n_mid - 1) / 2 * SPREAD - i * SPREAD for i, c in enumerate(MIDDLE)}
    has_products = any(s.get("products") for fa, *_ in drawn_parents
                       for s in OXY.get(fa, []))
    lookup = {r["node"]: r for r in res.to_dict("records")}

    panels = [(t, m) for t, m in (
        ("n-3 pathway", [p for p in drawn_parents if p[2] == "n-3"]),
        ("n-6 pathway", [p for p in drawn_parents if p[2] == "n-6"]))
        if m]

    # ---- enzyme key: numbered in reading order, one number per enzyme -------
    enzyme_key = {}

    def enz_label(enz):
        if not enz or ENZYME_MODE == "off":
            return None
        if ENZYME_MODE == "full":
            return enz
        flat = enz.replace("\n", " ")
        if flat not in enzyme_key:
            enzyme_key[flat] = len(enzyme_key) + 1
        return str(enzyme_key[flat])

    for _t, members in panels:                  # pre-assign numbers in order
        for fa, *_ in members:
            for spec, _g in flatten_oxy(OXY.get(fa, [])):
                enz_label(spec["enzyme"])
        for cls in MIDDLE + list(CHILD.values()):
            enz_label(MIDDLE_ARROW_LABEL.get(cls, ""))

    # ---- text measurement in inches, then data units -----------------------
    UPI = 2 * R / NODE_DIAM_IN                  # data units per inch
    _sfig = plt.figure()
    _sfig.canvas.draw()
    _rend = _sfig.canvas.get_renderer()

    def text_w(label, fs, style="normal", weight="normal"):
        if not label:
            return 0.0
        t = _sfig.text(0, 0, label, fontsize=fs, style=style,
                       fontweight=weight, linespacing=1.0)
        w = t.get_window_extent(_rend).width / _sfig.dpi
        t.remove()
        return w * UPI

    def need_dx(label, fs, dy):
        """Column separation so the arrow's label fits between node edges."""
        if not label:
            return MIN_ARROW_DX
        w = text_w(label, fs, style="italic" if ENZYME_MODE == "full"
                   else "normal")
        L = 2 * R + w + 2 * ENZ_MARGIN
        return max(math.sqrt(max(L * L - dy * dy, 0.0)), MIN_ARROW_DX)

    fs_arrow = FS_ENZYME if ENZYME_MODE == "full" else FS_KEY
    dx_oxy = dx_oxy2 = MIN_ARROW_DX
    for fa, *_ in drawn_parents:
        specs = OXY.get(fa, [])
        n1 = len(specs)
        for j, spec in enumerate(specs):
            dy = ((n1 - 1) / 2 - j) * OXY_GAP
            dx_oxy = max(dx_oxy, need_dx(enz_label(spec["enzyme"]), fs_arrow, dy))
            prods = spec.get("products", [])
            for k, prod in enumerate(prods):
                dy2 = ((len(prods) - 1) / 2 - k) * PROD_GAP
                dx_oxy2 = max(dx_oxy2,
                              need_dx(enz_label(prod["enzyme"]), fs_arrow, dy2))
    dx_mid = max(need_dx(enz_label(MIDDLE_ARROW_LABEL.get(c, "")), fs_arrow,
                         DY[c]) for c in MIDDLE)
    dx_child = max(need_dx(enz_label(MIDDLE_ARROW_LABEL.get(ch, "")),
                           fs_arrow, 0.0) for ch in CHILD.values())

    X_FA = 0.0
    X_OXY = -dx_oxy
    X_OXY2 = X_OXY - dx_oxy2
    X_MID = dx_mid
    X_CHILD = X_MID + dx_child

    def value_text(r, cls):
        if r is None or not np.isfinite(r["log2FC"]):
            return "not detected"
        mark = " *" if r["sig"] else (" †" if r["pass_fdr"] else "")
        txt = f"{fmt_signed(r['log2FC'])}{mark}"
        sub = f"({r['n_feat']} sp.)" if cls in DRAWN else ""
        return txt + (f"  {sub}" if sub else "")

    # widest value label, measured in the weight it is drawn in
    w_val = max((text_w(value_text(r, r["cls"]), FS_VALUE,
                        weight="bold" if r["sig"] else "normal")
                 for r in plot_res.to_dict("records")), default=R)
    pad_side = w_val + LABEL_PAD + 0.40 * R
    x_left = (X_OXY2 if has_products else X_OXY) - R - pad_side
    x_right = X_CHILD + R + pad_side
    plt.close(_sfig)

    def row_half_height(fa):
        specs = OXY.get(fa, [])
        n1 = len(specs)
        oxy_h = ((n1 - 1) / 2 * OXY_GAP) if n1 else 0.0
        prod_h = 0.0
        for j, s in enumerate(specs):
            np_ = len(s.get("products", []))
            if np_ > 1:
                dy = abs(((n1 - 1) / 2 - j) * OXY_GAP)
                prod_h = max(prod_h, dy + (np_ - 1) / 2 * PROD_GAP)
        mid_h = (n_mid - 1) / 2 * SPREAD
        return max(oxy_h, prod_h, mid_h) + R + 0.70 * R

    panel_geo = []
    for _title, members in panels:
        hs = [row_half_height(fa) for fa, *_ in members]
        ys, y = [], 0.0
        for i, h in enumerate(hs):
            if i:
                y -= (hs[i - 1] + h + ROW_PAD)
            ys.append(y)
        ytop = max(yy + h for yy, h in zip(ys, hs)) + PAD_TOP
        ybot = min(yy - h for yy, h in zip(ys, hs)) - PAD_BOT
        panel_geo.append((ys, ytop, ybot))

    # ---- figure built in inches from the data extent: no clamps, no slack --
    ax_w_in = (x_right - x_left) / UPI
    ax_h_in = [(yt - yb) / UPI for _ys, yt, yb in panel_geo]
    cbar_in = CBAR_GAP_IN + CBAR_W_IN + CBAR_LABEL_IN
    npan = len(panels)
    if LAYOUT == "stacked":
        fig_w = 2 * MARGIN_IN + ax_w_in + cbar_in
        fig_h = (2 * MARGIN_IN + sum(ax_h_in) + npan * TITLE_IN
                 + (npan - 1) * PANEL_GAP_IN)
    else:
        fig_w = (2 * MARGIN_IN + npan * ax_w_in + (npan - 1) * PANEL_GAP_IN
                 + cbar_in)
        fig_h = 2 * MARGIN_IN + max(ax_h_in) + TITLE_IN
    if SHOW_SUPTITLE:
        fig_h += 0.6
    if SHOW_FOOTNOTE:
        fig_h += 1.0
    fig = plt.figure(figsize=(fig_w, fig_h))

    axes = []
    top_in = fig_h - MARGIN_IN - (0.6 if SHOW_SUPTITLE else 0.0)
    for i in range(npan):
        if LAYOUT == "stacked":
            top_in -= TITLE_IN
            bottom_in = top_in - ax_h_in[i]
            left_in = MARGIN_IN
            top_in = bottom_in - PANEL_GAP_IN
        else:
            left_in = MARGIN_IN + i * (ax_w_in + PANEL_GAP_IN)
            bottom_in = fig_h - MARGIN_IN - TITLE_IN - ax_h_in[i] - (
                0.6 if SHOW_SUPTITLE else 0.0)
        axes.append(fig.add_axes([left_in / fig_w, bottom_in / fig_h,
                                  ax_w_in / fig_w, ax_h_in[i] / fig_h]))

    # ------------------------------------------------------------------------
    # DRAWING
    # ------------------------------------------------------------------------
    def draw_node(ax, x, y, fa, cls, chain, label_side="right"):
        r = lookup.get(f"{fa}|{cls}")
        val = np.nan if r is None else r["log2FC"]
        ls = "-"
        if r is not None and cls == "FA" and r.get("source") == "Baker FFA":
            ls = "--"
        if r is None or not np.isfinite(val):
            face, edge, lw = "#ececec", "#9a9a9a", EDGE_LW_NS
        else:
            face = cmap(norm(val))
            if r["sig"]:
                edge, lw = "black", EDGE_LW_SIG
            elif r["pass_fdr"]:
                edge, lw = "#3d3d3d", EDGE_LW_FDR
            else:
                edge, lw = "#7a7a7a", EDGE_LW_NS
        ax.add_patch(Circle((x, y), R, facecolor=face, edgecolor=edge, lw=lw,
                            linestyle=ls, zorder=3))

        if cls == "FA":
            inner, fs = f"{fa}\n{chain}", FS_FA
        elif cls.startswith("OXY:"):
            inner, fs = cls.split(":", 1)[1].replace("-", "-\n", 1), FS_OXY
        else:
            inner, fs = f"{PRETTY.get(cls, cls)}\n{chain}", FS_CLASS
        ax.text(x, y, inner, ha="center", va="center", fontsize=fs, zorder=4,
                fontweight="bold" if cls == "FA" else "normal",
                linespacing=0.95, clip_on=False,
                color="white" if (np.isfinite(val)
                                  and abs(norm(val) - 0.5) > 0.33) else "black")

        body = value_text(r, cls)
        found = r is not None and np.isfinite(val)
        kw = dict(fontsize=FS_VALUE, zorder=4, clip_on=False,
                  color="black" if found else "#8a8a8a",
                  fontweight="bold" if (found and r["sig"]) else "normal")
        if label_side == "right":
            ax.text(x + R + LABEL_PAD, y, body, ha="left", va="center", **kw)
        elif label_side == "left":
            ax.text(x - R - LABEL_PAD, y, body, ha="right", va="center", **kw)
        elif label_side == "above":
            ax.text(x, y + R + 0.6 * LABEL_PAD, body, ha="center",
                    va="bottom", **kw)
        else:
            ax.text(x, y - R - 0.6 * LABEL_PAD, body, ha="center", va="top",
                    **kw)

    def arrow(ax, p0, p1, label=None, color=EST_COLOR):
        dx, dy = p1[0] - p0[0], p1[1] - p0[1]
        L = np.hypot(dx, dy)
        ux, uy = dx / L, dy / L
        a = (p0[0] + ux * R, p0[1] + uy * R)
        b = (p1[0] - ux * R, p1[1] - uy * R)
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>",
                                     mutation_scale=ARROW_HEAD, lw=ARROW_LW,
                                     color=color, shrinkA=0, shrinkB=0,
                                     zorder=2))
        if not label:
            return
        mx, my = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2
        if ENZYME_MODE == "key":
            # small numbered marker sitting ON the shaft, never on a node
            ax.text(mx, my, label, ha="center", va="center", fontsize=FS_KEY,
                    color=color, fontweight="bold", zorder=5, clip_on=False,
                    bbox=dict(boxstyle="circle,pad=0.25", fc="white",
                              ec=color, lw=1.0))
        else:
            ang = math.degrees(math.atan2(dy, dx))
            if ang > 90:
                ang -= 180
            elif ang < -90:
                ang += 180
            # centred on the shaft with a white backing; need_dx guarantees
            # the arrow is long enough that the text stops short of both nodes
            ax.text(mx, my, label, ha="center", va="center",
                    fontsize=FS_ENZYME, color=color, style="italic",
                    zorder=5, linespacing=1.0, rotation=ang,
                    rotation_mode="anchor", clip_on=False,
                    bbox=dict(boxstyle="square,pad=0.15", fc="white",
                              ec="none"))

    for p_i, (ax, (title, members), (ys, ytop, ybot)) in enumerate(
            zip(axes, panels, panel_geo)):
        for i, (fa, chain, family, _) in enumerate(members):
            y = ys[i]
            draw_node(ax, X_FA, y, fa, "FA", chain, label_side="below")

            specs = OXY.get(fa, [])
            n1 = len(specs)
            for j, spec in enumerate(specs):
                oy = y + ((n1 - 1) / 2 - j) * OXY_GAP
                prods = spec.get("products", [])
                draw_node(ax, X_OXY, oy, fa, f"OXY:{spec['label']}", chain,
                          label_side="above" if prods else "left")
                arrow(ax, (X_FA, y), (X_OXY, oy), enz_label(spec["enzyme"]),
                      color=OXY_COLOR)
                for k, prod in enumerate(prods):
                    py_ = oy + ((len(prods) - 1) / 2 - k) * PROD_GAP
                    draw_node(ax, X_OXY2, py_, fa, f"OXY:{prod['label']}",
                              chain, label_side="left")
                    arrow(ax, (X_OXY, oy), (X_OXY2, py_),
                          enz_label(prod["enzyme"]), color=OXY_COLOR)

            for cls in MIDDLE:
                draw_node(ax, X_MID, y + DY[cls], fa, cls, chain,
                          label_side="above" if cls in CHILD else "right")
                # full names only on the first row; numbered markers on all
                lab = enz_label(MIDDLE_ARROW_LABEL.get(cls, ""))
                if ENZYME_MODE == "full" and i:
                    lab = None
                arrow(ax, (X_FA, y), (X_MID, y + DY[cls]), lab)
            for parent, child in CHILD.items():
                draw_node(ax, X_CHILD, y + DY[parent], fa, child, chain)
                lab = enz_label(MIDDLE_ARROW_LABEL.get(child, ""))
                if ENZYME_MODE == "full" and i:
                    lab = None
                arrow(ax, (X_MID, y + DY[parent]), (X_CHILD, y + DY[parent]),
                      lab)

        letter = PANEL_LETTERS[p_i] if p_i < len(PANEL_LETTERS) else ""
        ax.set_title(f"{letter}   {title}".strip(), loc="left",
                     fontsize=FS_PANEL, fontweight="bold", pad=8)
        ax.set_xlim(x_left, x_right)
        ax.set_ylim(ybot, ytop)
        ax.axis("off")

    # colour bar, vertically centred on the figure, right of the panels
    cb_h = min(3.2, 0.5 * fig_h)
    cb_left = (fig_w - MARGIN_IN - CBAR_LABEL_IN - CBAR_W_IN) / fig_w
    cax = fig.add_axes([cb_left, (fig_h - cb_h) / 2 / fig_h,
                        CBAR_W_IN / fig_w, cb_h / fig_h])
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("log$_2$FC (DHA vs placebo, 6 mo vs baseline)",
                 fontsize=FS_CBAR)
    cb.ax.tick_params(labelsize=FS_CBAR - 1.5)

    # ---- legend text (title, symbols, enzyme key, former footer) ------------
    n_dha = int(plot_res["n_dha"].max())
    n_pbo = int(plot_res["n_pbo"].max())

    def plain(t):                               # mathtext -> plain legend text
        return (t.replace("$\\omega$", "ω").replace("LTA$_5$", "LTA5")
                 .replace("$", ""))
    key_txt = "; ".join(f"{n}, {plain(e)}" for e, n in
                        sorted(enzyme_key.items(), key=lambda kv: kv[1]))
    legend = (
        f"{MATRIX}: DHA versus placebo log2 fold change (log2FC) from baseline "
        f"to month 6 across the n-3 (A) and n-6 (B) pathways "
        f"(up to DHA: n = {n_dha}; placebo: n = {n_pbo} per node).\n"
        "Node colour shows log2FC, the mean within-participant "
        "log2(month 6 / baseline) in the DHA arm minus that in the placebo "
        "arm. Arms were compared with a Welch t-test on the participant-level "
        "change, with Benjamini-Hochberg FDR across all nodes. "
        f"Bold ring and *, q < {FDR_ALPHA} and |log2FC| >= log2(1.5); "
        f"thinner dark ring and †, q < {FDR_ALPHA} but below the "
        "fold-change cutoff. For esterified pools, values are for the summed "
        "species, with the number of species (sp.) in parentheses; "
        "'not detected' marks pools with no matching species. "
        "Dashed ring, parent fatty acid from the untargeted free fatty acid "
        "panel. 22:5 is restricted to n-3 DPA.\n"
        + (f"Numbered arrows, enzymes most commonly assigned to each step: "
           f"{key_txt}. " if ENZYME_MODE == "key" and key_txt else "")
        + "The PC → LPC step is shown without an enzyme because plasma "
        "LPC is produced mainly by LCAT and hepatic and endothelial lipases. "
        "The FA → PC-P arrow represents a multi-step route. "
        + ("The 5-HEPE → LXA5 arrow is a pathway route rather than a "
           "single reaction: LXA5 branches from 5-HpEPE via LTA5, upstream of "
           "the reduction that yields the measured 5-HEPE. "
           if has_products else "")
        + "17-HDHA may also arise via aspirin-acetylated COX-2 (17R), and "
        "CYP and LOX isoform assignments are tissue-dependent.")
    with open(f"{OUTDIR}/leafplot_{MATRIX}_{VERSION}_legend.txt", "w") as fh:
        fh.write(legend + "\n")

    if SHOW_SUPTITLE:
        fig.suptitle(f"PreventE4 {MATRIX}: DHA supplementation across the "
                     "esterification and oxylipin pathways",
                     fontsize=FS_SUPTITLE, fontweight="bold",
                     y=1 - MARGIN_IN / fig_h)
    if SHOW_FOOTNOTE:
        fig.text(0.5, MARGIN_IN / fig_h, legend, ha="center", va="bottom",
                 fontsize=FS_FOOTNOTE, color="#3a3a3a", wrap=True)

    for ext in ("png", "pdf"):
        fig.savefig(f"{OUTDIR}/leafplot_{MATRIX}_{VERSION}.{ext}", dpi=300,
                    bbox_inches="tight", pad_inches=0.10)
    plt.close(fig)
    print(f"wrote {OUTDIR}/leafplot_{MATRIX}_{VERSION}.png / .pdf "
          f"({fig_w:.1f} x {fig_h:.1f} in before cropping)")
    if ENZYME_MODE == "key":
        print("Enzyme key: " + key_txt)


def main():
    global UPLOAD_DIR, OUTDIR, CONFIGS, ENZYME_MODE, LAYOUT
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--data-dir", default=UPLOAD_DIR,
                    help="folder with the input CSVs (default ./data)")
    ap.add_argument("--outdir", default=OUTDIR,
                    help="output folder (default ./LPC_outputs)")
    ap.add_argument("--matrix", choices=MATRICES, nargs="+", default=MATRICES)
    ap.add_argument("--enzyme-mode", choices=["key", "full", "off"],
                    default=ENZYME_MODE)
    ap.add_argument("--layout", choices=["stacked", "side"], default=LAYOUT)
    a = ap.parse_args()
    UPLOAD_DIR, OUTDIR = a.data_dir.rstrip("/"), a.outdir
    ENZYME_MODE, LAYOUT = a.enzyme_mode, a.layout
    CONFIGS = build_configs(UPLOAD_DIR)
    os.makedirs(OUTDIR, exist_ok=True)
    for _m in a.matrix:
        run(_m)
        print()


if __name__ == "__main__":
    main()

# ============================================================================
# ENZYME NOTES: keep the ENZYME NOTES block from v8 here unchanged; it is
# reference text only and is not used by the code.
# ============================================================================

# Lipidomics lipid leaf plots

Draw a pathway "leaf plot" that shows how a treatment changes each fatty acid, its oxylipin products, and the phospholipid pools it is esterified into.

![Example leaf plot (fake data)](examples/leafplot_Plasma_v9.png)

> ⚠️ **All data in this repository is FAKE.**
> The files in `example_data/` were generated at random by `make_example_data.py` for made-up participants (IDs 9001 and up). They only copy the *layout* of real PreventE4 exports so you can test the code. They contain no real participant data, and the plots and tables in `examples/` are not study results.

## What the plot shows

```
oxylipin products  <-  fatty acid (parent)  ->  PC  ->  LPC
                                            ->  PC-P
                                            ->  PE
```

- **Rows:** DHA (22:6), EPA (20:5) and DPA (22:5, n-3 only) in panel A, AA (20:4) in panel B. LA (18:2) is computed but not drawn.
- **Node colour:** log2 fold change (log2FC) from baseline to month 6, treatment arm minus placebo arm. Red = higher on treatment, blue = lower.
- **Rings and marks:** bold ring and `*` = FDR q < 0.05 and |log2FC| ≥ log2(1.5); thinner dark ring and `†` = q < 0.05 only.
- **Numbered arrows:** the enzyme for each step, listed in the legend file.
- **Esterified nodes** (PC, PC-P, PE, LPC) are the sum of every lipid species that carries that fatty acid. The number of species is shown as "(n sp.)".

## How to run it

### 1. Get the code
```bash
git clone https://github.com/YUNINGHUANG1996/Lipidomics-lipid_leafplots.git
cd Lipidomics-lipid_leafplots
```

### 2. Install Python packages (Python 3.8+)
```bash
pip install -r requirements.txt
```

### 3. Try it on the fake example files
```bash
python3 leafplot.py --data-dir example_data --outdir my_first_run
```
This writes one figure per matrix (Plasma, CSF) into `my_first_run/`.

### 4. Run it on your own data
Put your four CSV files in a folder (for example `data/`, which git ignores so your data is never committed), then:
```bash
python3 leafplot.py --data-dir data --outdir results
```

### Options
| Option | Default | What it does |
|---|---|---|
| `--data-dir` | `./data` | Folder with the input CSVs |
| `--outdir` | `./LPC_outputs` | Where the figures and tables go |
| `--matrix` | `Plasma CSF` | Run one or both matrices, e.g. `--matrix Plasma` |
| `--enzyme-mode` | `key` | `key` = numbered arrows, `full` = enzyme names on arrows, `off` = none |
| `--layout` | `stacked` | `stacked` = panel A above B, `side` = side by side |

Anything else (fold-change cutoff, FDR level, fonts, spacing, which oxylipins are drawn) is a constant at the top of `leafplot.py`.

## Input files

| File name | Required | Contents |
|---|---|---|
| `PreventE4_Plasma_lipidomics_demog.csv` | yes | Targeted plasma panel: free fatty acids and oxylipins |
| `PreventE4_CSF_lipidomics_demog.csv` | yes | Targeted CSF panel |
| `PreventE4_Baker_Plasma_demog.csv` | optional | Untargeted plasma lipidomics, species level |
| `PreventE4_Baker_CSF_demog.csv` | optional | Untargeted CSF lipidomics, species level |

Without the untargeted files, the PC / PC-P / PE / LPC nodes show "not detected".

**Every file:** one row per participant per visit, with `ID` and `tx` (1 = treatment, 0 = placebo).

**Targeted files:** a `Condition` column (`BL` / `6M` / `24M` for plasma, `B` / `F` for CSF), and one column per analyte, e.g. `DHA`, `EPA`, `DPA`, `AA`, `Linoleic.Acid`, `X17.HDHA`, `X5.HEPE`, `LXA5`, `X15.HETE`.

**Untargeted files:** a `visit` column (0 / 6), or `Month` (`0mo` / `6mo`), and one column per lipid species, named like `PC.16.0_22.6`, `PC.16.0.Me_22.6`, `PC.P.16.0.22.6`, `PE.18.0_22.5.n3.`, `LPC.22.6.0.0`. 22:5 species count only when tagged n-3, and co-eluting features (containing `....PC.` and similar) are dropped.

Open any file in `example_data/` to see the exact layout.

## Outputs (per matrix)
| File | Contents |
|---|---|
| `leafplot_<matrix>_v9.png` / `.pdf` | The figure |
| `leafplot_<matrix>_v9_legend.txt` | Ready-to-edit figure legend, including the enzyme key |
| `leafplot_<matrix>_v9_node_stats.csv` | log2FC, p, q and n for every node |
| `leafplot_<matrix>_v9_feature_membership.csv` | Which species were summed into each pool |

## Statistics
- **Per participant:** change = log2(month 6) − log2(baseline).
- **Per node:** treatment vs placebo compared with a Welch t-test on that change. Nodes with fewer than 5 participants per arm are skipped.
- **Multiple testing:** Benjamini–Hochberg FDR across all nodes in a matrix, LA included.

## Make new fake data
```bash
python3 make_example_data.py example_data
```

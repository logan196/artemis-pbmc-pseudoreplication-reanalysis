#!/usr/bin/env python3
"""
Donor-level versus cell-level differential expression in human PBMC scRNA-seq.

Public reanalysis of Kang et al. (2018) Nature Biotechnology, NCBI GEO GSE96583 (batch 2):
peripheral blood mononuclear cells from 8 donors, each profiled unstimulated (ctrl) and after
6 h of interferon-beta stimulation (stim).

The question: when single cells are treated as independent replicates (pseudoreplication),
how many differential-expression calls are driven by donor-to-donor variation rather than
the biological contrast? We compare a naive cell-level Wilcoxon test against a donor-level
paired pseudobulk test, with a positive control (canonical interferon-stimulated genes),
a negative control (all 35 balanced 4-vs-4 donor splits within unstimulated cells, where no
true effect exists), and a leave-one-donor-out sensitivity analysis.

Usage:
    python src/reanalyze.py            # downloads (or reuses cached) GEO files, verifies SHA-256
Outputs:
    results/summary.json, results/metrics.csv, results/*.csv, figures/*.png + *.svg

Artemis BioLabs  https://artemislabs.bio/services/   MIT License
"""
from __future__ import annotations

import hashlib
import itertools
import json
import platform
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import scipy.io
import scipy.sparse as sp
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
RES = ROOT / "results"
FIG = ROOT / "figures"

GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
FILES = {
    "GSM2560248_2.1.mtx.gz": ("samples/GSM2560nnn/GSM2560248/suppl",
                              "32add28a0b3397d9ef3f220b7a6a55e98e60fe7b66fe48d0986d634df8ca0013"),
    "GSM2560248_barcodes.tsv.gz": ("samples/GSM2560nnn/GSM2560248/suppl",
                                   "d58d8d55cbe4a12757207784b3bc9227bf200c9100ca15131176e9f8159c955e"),
    "GSM2560249_2.2.mtx.gz": ("samples/GSM2560nnn/GSM2560249/suppl",
                              "8aecc98a7ac4957bbc2570f87ebe8ce97332a5bcdbf557d40bd5aabfd287bdc5"),
    "GSM2560249_barcodes.tsv.gz": ("samples/GSM2560nnn/GSM2560249/suppl",
                                   "9bb38e080dfae81036fbcd9902c6c6254a4466aa85f70705479be3b2d6679d55"),
    "GSE96583_batch2.genes.tsv.gz": ("series/GSE96nnn/GSE96583/suppl",
                                     "93aa4e9b530ef9d6411ca129b416324c5cc1cc5a01a1fa6ed4f4a845480ed3ca"),
    "GSE96583_batch2.total.tsne.df.tsv.gz": ("series/GSE96nnn/GSE96583/suppl",
                                             "1d57e72e92ca8695250e88cc0f1c3fa8c0be1175d974f8b427c58f1274dc6c09"),
}

# ---- analysis parameters (all fixed in advance; no randomness anywhere) ----
FDR = 0.05
MIN_GENES_PER_CELL = 200
MAX_PCT_MT = 10.0
MIN_DETECT_FRAC = 0.05          # gene detected in >= 5% of cells of a cell type
MIN_CELLS_PER_SAMPLE = 10       # cell type analysed only if every donor x condition has >= 10 cells
NULL_CELL_TYPES = ["CD14+ Monocytes", "CD4 T cells"]
FOCUS = "CD14+ Monocytes"
# Canonical type I interferon-stimulated genes (positive control; chosen a priori)
ISG = ["ISG15", "IFI6", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1", "OAS2", "OAS3",
       "OASL", "RSAD2", "IFI44L", "IFI44", "ISG20", "HERC5", "XAF1", "STAT1", "IRF7",
       "LY6E", "IFITM3", "EPSTI1", "CMPK2", "BST2"]


# --------------------------------------------------------------------------- data
def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch() -> dict:
    RAW.mkdir(parents=True, exist_ok=True)
    checks = {}
    for name, (sub, expected) in FILES.items():
        path = RAW / name
        if not path.exists() or sha256(path) != expected:
            url = f"{GEO}/{sub}/{name}"
            print(f"  downloading {url}")
            urllib.request.urlretrieve(url, path)
        got = sha256(path)
        if got != expected:
            sys.exit(f"SHA-256 mismatch for {name}: {got} != {expected}")
        checks[name] = {"sha256": got, "bytes": path.stat().st_size, "url": f"{GEO}/{sub}/{name}"}
    print(f"  all {len(checks)} files verified by SHA-256")
    return checks


def load():
    genes = pd.read_csv(RAW / "GSE96583_batch2.genes.tsv.gz", sep="\t", header=None,
                        names=["ensembl", "symbol"])
    ann = pd.read_csv(RAW / "GSE96583_batch2.total.tsne.df.tsv.gz", sep="\t")
    mats, bcs = [], []
    for mtx, bc in [("GSM2560248_2.1.mtx.gz", "GSM2560248_barcodes.tsv.gz"),
                    ("GSM2560249_2.2.mtx.gz", "GSM2560249_barcodes.tsv.gz")]:
        mats.append(sp.csr_matrix(scipy.io.mmread(RAW / mtx).T))      # cells x genes
        bcs.append(pd.read_csv(RAW / bc, header=None)[0].to_numpy())
    X = sp.vstack(mats).tocsr()
    # Annotation rows are in barcode-file order (ctrl lane, then stim lane); stim barcodes that
    # collide with ctrl barcodes carry an extra "1" suffix in the annotation table. Verify.
    a_ctrl, a_stim = ann[ann.stim == "ctrl"], ann[ann.stim == "stim"]
    assert np.array_equal(a_ctrl.index.to_numpy(), bcs[0])
    assert np.array_equal(pd.Index(a_stim.index).str.replace(r"-11$", "-1", regex=True).to_numpy(), bcs[1])
    ann = pd.concat([a_ctrl, a_stim])
    assert X.shape == (len(ann), len(genes))
    assert np.allclose(X.data, np.round(X.data)), "expected integer UMI counts"
    return X, genes, ann


def qc(X, genes, ann):
    n_genes = np.diff(X.indptr)
    mt = genes.symbol.str.upper().str.startswith("MT-").to_numpy()
    total = np.asarray(X.sum(1)).ravel()
    pct_mt = 100 * np.asarray(X[:, mt].sum(1)).ravel() / np.maximum(total, 1)
    steps = {"cells_in_annotation": int(len(ann))}
    keep = (ann.multiplets == "singlet").to_numpy()
    steps["after_singlet_filter"] = int(keep.sum())
    keep &= ann.cell.notna().to_numpy()
    keep &= n_genes >= MIN_GENES_PER_CELL
    steps["after_min_genes_filter"] = int(keep.sum())
    keep &= pct_mt <= MAX_PCT_MT
    steps["after_pct_mt_filter"] = int(keep.sum())
    steps["mitochondrial_genes_in_matrix"] = int(mt.sum())
    steps["median_umis_per_cell"] = float(np.median(total[keep]))
    steps["median_genes_per_cell"] = float(np.median(n_genes[keep]))
    a = ann.loc[keep].copy()
    a["ind"] = a["ind"].astype(str)
    return X[keep], a, steps


# --------------------------------------------------------------------------- statistics
def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def lognorm(Xc):
    lib = np.asarray(Xc.sum(1)).ravel()
    Y = sp.diags(1e4 / lib) @ Xc
    Y = Y.tocsr()
    Y.data = np.log1p(Y.data)
    return Y


def cell_level_wilcoxon(Y, grp, chunk=400):
    """Naive test: every cell is a replicate. Two-sided Mann-Whitney U on log-normalised values."""
    a, b = grp, ~grp
    p = np.empty(Y.shape[1])
    for s in range(0, Y.shape[1], chunk):
        D = Y[:, s:s + chunk].toarray()
        p[s:s + chunk] = stats.mannwhitneyu(D[a], D[b], axis=0, method="asymptotic").pvalue
    return p


def pseudobulk(Xc, sample_ids):
    """Sum UMI counts per sample (donor x condition) -> log2 CPM with prior count 0.5."""
    samples = pd.Index(pd.unique(sample_ids))
    M = sp.csr_matrix((np.ones(len(sample_ids)), (samples.get_indexer(sample_ids), np.arange(len(sample_ids)))),
                      shape=(len(samples), len(sample_ids)))
    C = np.asarray((M @ Xc).todense())
    lib = C.sum(1, keepdims=True)
    logcpm = np.log2((C + 0.5) / (lib + 1.0) * 1e6)
    return samples, logcpm


def lambda_gc(p):
    chi = stats.chi2.isf(np.clip(p, 1e-300, 1), 1)
    return float(np.median(chi) / stats.chi2.ppf(0.5, 1))


# --------------------------------------------------------------------------- analyses
def real_contrast(Xc, a, gene_sym):
    stim = (a.stim == "stim").to_numpy()
    Y = lognorm(Xc)
    p_cell = cell_level_wilcoxon(Y, stim)
    sid = (a.ind + "|" + a.stim).to_numpy()
    samples, lc = pseudobulk(Xc, sid)
    donors = sorted(a.ind.unique())
    ctrl = lc[samples.get_indexer([f"{d}|ctrl" for d in donors])]
    stm = lc[samples.get_indexer([f"{d}|stim" for d in donors])]
    diff = stm - ctrl
    t = stats.ttest_rel(stm, ctrl, axis=0)
    df = pd.DataFrame({
        "gene": gene_sym,
        "log2fc_donor": diff.mean(0),
        "n_donors_up": (diff > 0).sum(0),
        "p_donor_paired": t.pvalue,
        "p_cell_wilcoxon": p_cell,
    })
    df["fdr_donor_paired"] = bh(df.p_donor_paired)
    df["fdr_cell_wilcoxon"] = bh(df.p_cell_wilcoxon)
    return df, ctrl, stm, donors


def loo(ctrl, stm, donors, full):
    sig_full = set(full.gene[full.fdr_donor_paired < FDR])
    sign_full = dict(zip(full.gene, np.sign(full.log2fc_donor)))
    rows = []
    for i, d in enumerate(donors):
        k = [j for j in range(len(donors)) if j != i]
        t = stats.ttest_rel(stm[k], ctrl[k], axis=0)
        q = bh(t.pvalue)
        fc = (stm[k] - ctrl[k]).mean(0)
        sig = set(full.gene[q < FDR])
        kept = [g for g in sig_full if g in sig and np.sign(fc[full.index[full.gene == g][0]]) == sign_full[g]]
        rows.append({
            "dropped_donor": d,
            "n_sig_fdr05": len(sig),
            "retained_fraction_of_full_set": len(kept) / max(len(sig_full), 1),
            "spearman_log2fc_vs_full": float(stats.spearmanr(fc, full.log2fc_donor).statistic),
        })
    return pd.DataFrame(rows)


def null_splits(Xc, a, gene_sym, cell_type):
    """Within unstimulated cells only, assign donors to fake groups (all 35 balanced 4v4 splits)."""
    m = (a.stim == "ctrl").to_numpy()
    Xn, an = Xc[m], a.loc[m]
    Y = lognorm(Xn)
    donors = sorted(an.ind.unique())
    samples, lc = pseudobulk(Xn, an.ind.to_numpy())
    lc = lc[samples.get_indexer(donors)]
    rows = []
    first = donors[0]
    for g1 in itertools.combinations(donors, 4):
        if first not in g1:          # each split counted once (35 = C(8,4)/2)
            continue
        grp = an.ind.isin(g1).to_numpy()
        p_cell = cell_level_wilcoxon(Y, grp)
        gi = np.isin(donors, g1)
        p_don = stats.ttest_ind(lc[gi], lc[~gi], axis=0).pvalue
        rows.append({
            "cell_type": cell_type,
            "group_a": "+".join(g1),
            "false_pos_cell_level": int((bh(p_cell) < FDR).sum()),
            "false_pos_donor_level": int((bh(p_don) < FDR).sum()),
            "lambda_gc_cell_level": lambda_gc(p_cell),
            "lambda_gc_donor_level": lambda_gc(p_don),
            "frac_p_lt_0.05_cell_level": float((p_cell < 0.05).mean()),
            "frac_p_lt_0.05_donor_level": float((p_don < 0.05).mean()),
            "n_genes_tested": len(gene_sym),
        })
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- figures
TEAL_DK, TEAL, MINT = "#0B4F5C", "#1F6F78", "#2BB5A0"
INK, FAINT = "#0B1F2A", "#566474"
OI_ORANGE, OI_VERM, OI_BLUE, OI_SKY = "#E69F00", "#D55E00", "#0072B2", "#56B4E9"
NAIVE, PROPER = OI_VERM, TEAL


def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    family = "DejaVu Sans"
    for f in font_manager.findSystemFonts():
        if Path(f).name.lower().startswith("inter"):
            font_manager.fontManager.addfont(f)
            family = "Inter"
    plt.rcParams.update({
        "font.family": family, "font.size": 8.5, "axes.titlesize": 9.5, "axes.labelsize": 8.5,
        "axes.edgecolor": FAINT, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
        "xtick.major.width": 0.7, "ytick.major.width": 0.7, "legend.frameon": False,
        "svg.fonttype": "path", "savefig.dpi": 300, "figure.dpi": 100,
    })
    return plt


def panel_label(ax, s, x=-0.02):
    ax.text(x, 1.07, s, transform=ax.transAxes, fontsize=12, fontweight="bold", color=INK,
            ha="right", va="bottom")


def figure1(plt, per_ct, nulls, loo_df):
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.9), gridspec_kw={"width_ratios": [1.25, 1.0, 1.05]})
    # A: DE calls per cell type
    ax = axes[0]
    d = per_ct.sort_values("n_cells", ascending=True)
    y = np.arange(len(d))
    h = 0.38
    ax.barh(y + h / 2, d.n_sig_cell_level, h, color=NAIVE, label="Cell-level Wilcoxon (naive)")
    ax.barh(y - h / 2, d.n_sig_donor_level, h, color=PROPER, label="Donor-level paired pseudobulk")
    ax.set_yticks(y, [c.replace("FCGR3A+ Monocytes", "FCGR3A+ Mono").replace("CD14+ Monocytes", "CD14+ Mono")
                      for c in d.cell_type])
    ax.set_xlabel(f"Genes called DE at FDR < {FDR}  (IFN-beta vs ctrl)")
    ax.set_title("Real contrast: DE calls per cell type", loc="left", color=INK)
    xmax = d[["n_sig_cell_level", "n_sig_donor_level"]].to_numpy().max()
    for yy, v1, v2 in zip(y, d.n_sig_cell_level, d.n_sig_donor_level):
        ax.text(v1 + xmax * 0.012, yy + h / 2, f"{v1:,}", va="center", fontsize=6.8, color=INK)
        ax.text(v2 + xmax * 0.012, yy - h / 2, f"{v2:,}", va="center", fontsize=6.8, color=INK)
    ax.set_xlim(0, xmax * 1.16)
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=1, fontsize=7.5)
    panel_label(ax, "A")
    # B: null splits
    ax = axes[1]
    pos = 0
    ticks, labels = [], []
    for ct in NULL_CELL_TYPES:
        sub = nulls[nulls.cell_type == ct]
        for col, colr, off in [("false_pos_cell_level", NAIVE, -0.2), ("false_pos_donor_level", PROPER, 0.2)]:
            v = sub[col].to_numpy() + 1
            jitter = np.linspace(-0.09, 0.09, len(v))
            ax.scatter(pos + off + jitter, v, s=11, color=colr, alpha=0.8, linewidths=0, zorder=3)
            ax.hlines(np.median(v), pos + off - 0.15, pos + off + 0.15, color=INK, lw=1.4, zorder=4)
        ticks.append(pos)
        labels.append(ct.replace("CD14+ Monocytes", "CD14+ Mono"))
        pos += 1
    ax.set_yscale("log")
    ax.set_xticks(ticks, labels)
    ax.set_xlim(-0.6, pos - 0.4)
    ax.set_ylabel("False-positive genes + 1  (FDR < 0.05)")
    ax.set_title("Negative control: 35 fake 4-vs-4 donor splits", loc="left", color=INK)
    ax.set_ylim(0.7, 6000)
    ax.text(0.5, 0.47, "Unstimulated cells only: no true effect exists.\nBlack bar = median across 35 splits.",
            transform=ax.transAxes, fontsize=7, color=FAINT, va="center", ha="center")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=NAIVE, ms=4, label="Cell-level"),
                       Line2D([], [], marker="o", ls="", color=PROPER, ms=4, label="Donor-level")],
              loc="upper right", fontsize=7.5, ncol=2, handletextpad=0.2, columnspacing=0.8)
    panel_label(ax, "B")
    # C: leave-one-donor-out
    ax = axes[2]
    x = np.arange(len(loo_df))
    ax.bar(x, 100 * loo_df.retained_fraction_of_full_set, color=MINT, width=0.65)
    ax.axhline(100, color=FAINT, lw=0.7, ls=":")
    ax.set_xticks(x, loo_df.dropped_donor, rotation=0, fontsize=7.5)
    ax.set_xlabel("Donor left out")
    ax.set_ylabel("Full-cohort DE genes retained (%)")
    ax.set_ylim(0, 108)
    for xx, v in zip(x, loo_df.retained_fraction_of_full_set):
        ax.text(xx, 100 * v + 1.5, f"{100 * v:.0f}", ha="center", va="bottom", fontsize=6.8, color=INK)
    ax.set_ylim(0, 112)
    ax.set_title("Leave-one-donor-out (CD14+ Mono)", loc="left", color=INK)
    panel_label(ax, "C")
    fig.tight_layout(w_pad=2.2)
    fig.subplots_adjust(bottom=0.27)
    return fig


def figure2(plt, focus_df, ctrl, stm, donors, gene_sym):
    fig = plt.figure(figsize=(11.2, 4.1))
    gs = fig.add_gridspec(2, 5, width_ratios=[2.2, 0.15, 1, 1, 1], hspace=0.75, wspace=0.55)
    ax = fig.add_subplot(gs[:, 0])
    xc = -np.log10(np.clip(focus_df.p_cell_wilcoxon, 1e-300, 1))   # float underflow caps at 300
    yd = -np.log10(focus_df.p_donor_paired)
    sig_c = focus_df.fdr_cell_wilcoxon < FDR
    sig_d = focus_df.fdr_donor_paired < FDR
    cats = [(~sig_c & ~sig_d, "#BFC7CE", "Neither"),
            (sig_c & ~sig_d, NAIVE, "Cell-level only (pseudoreplication)"),
            (sig_c & sig_d, PROPER, "Both"),
            (~sig_c & sig_d, OI_BLUE, "Donor-level only")]
    for m, c, lab in cats:
        ax.scatter(xc[m], yd[m], s=5, color=c, alpha=0.75, linewidths=0, label=f"{lab} (n={int(m.sum())})",
                   rasterized=True)
    thr = yd[sig_d].min() if sig_d.any() else None
    if thr is not None:
        ax.axhline(thr, color=FAINT, lw=0.7, ls="--")
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlim(-0.1, 400)
    ax.set_xlabel("Cell-level Wilcoxon  -log10 p  (symlog; capped at 300)")
    ax.set_ylabel("Donor-level paired test  -log10 p")
    ax.set_title(f"{FOCUS}: same genes, two answers", loc="left", color=INK)
    ax.legend(loc="upper left", fontsize=7, markerscale=2.2, handletextpad=0.3, frameon=True,
              facecolor="white", edgecolor="white", framealpha=0.95)
    panel_label(ax, "A")
    show = [g for g in ["ISG15", "IFIT3", "MX1", "RSAD2", "OAS1", "IFI6"] if g in set(gene_sym)][:6]
    idx = {g: i for i, g in enumerate(gene_sym)}
    for k, g in enumerate(show):
        ax2 = fig.add_subplot(gs[k // 3, 2 + k % 3])
        i = idx[g]
        for dI in range(len(donors)):
            ax2.plot([0, 1], [ctrl[dI, i], stm[dI, i]], color=TEAL, lw=0.9, alpha=0.75, marker="o", ms=2.8)
        ax2.set_xticks([0, 1], ["ctrl", "IFN-b"])
        ax2.set_xlim(-0.3, 1.3)
        row = focus_df.iloc[i]
        ax2.set_title(f"{g}", loc="left", color=INK, fontsize=9, fontweight="bold")
        ax2.text(1.0, 1.02, f"{int(row.n_donors_up)}/8 up", transform=ax2.transAxes, ha="right",
                 va="bottom", fontsize=7, color=FAINT)
        if k % 3 == 0:
            ax2.set_ylabel("log2 CPM")
        if k == 0:
            panel_label(ax2, "B", x=-0.42)
    fig.subplots_adjust(left=0.06, right=0.985, top=0.9, bottom=0.13)
    return fig


# --------------------------------------------------------------------------- main
def main():
    for p in (RES, FIG):
        p.mkdir(parents=True, exist_ok=True)
    print("1/6 fetch + verify")
    checks = fetch()
    print("2/6 load")
    X, genes, ann = load()
    print("3/6 QC")
    X, a, qc_steps = qc(X, genes, ann)
    print("   ", qc_steps)
    counts = pd.crosstab([a.cell, a.ind], a.stim)
    per_ct_rows, focus = [], None
    print("4/6 real contrast per cell type")
    for ct in a.cell.value_counts().index:
        sub = counts.loc[ct] if ct in counts.index.get_level_values(0) else None
        if sub is None or len(sub) < 8 or (sub.min().min() < MIN_CELLS_PER_SAMPLE):
            print(f"    skip {ct}: fewer than {MIN_CELLS_PER_SAMPLE} cells in some donor x condition")
            continue
        m = (a.cell == ct).to_numpy()
        Xc = X[m]
        det = np.asarray((Xc > 0).mean(0)).ravel() >= MIN_DETECT_FRAC
        df, ctrl, stm, donors = real_contrast(Xc[:, det], a.loc[m], genes.symbol.to_numpy()[det])
        sc, sd = df.fdr_cell_wilcoxon < FDR, df.fdr_donor_paired < FDR
        per_ct_rows.append({
            "cell_type": ct, "n_cells": int(m.sum()), "n_genes_tested": int(det.sum()),
            "n_sig_cell_level": int(sc.sum()), "n_sig_donor_level": int(sd.sum()),
            "n_sig_both": int((sc & sd).sum()), "n_cell_level_only": int((sc & ~sd).sum()),
            "n_donor_level_only": int((~sc & sd).sum()),
            "pct_cell_level_calls_not_supported_by_donors": round(100 * (sc & ~sd).sum() / max(sc.sum(), 1), 1),
            "median_abs_log2fc_cell_only": float(df.loc[sc & ~sd, "log2fc_donor"].abs().median()) if (sc & ~sd).any() else None,
            "median_abs_log2fc_both": float(df.loc[sc & sd, "log2fc_donor"].abs().median()) if (sc & sd).any() else None,
        })
        print(f"    {ct}: {per_ct_rows[-1]}")
        df.to_csv(RES / f"de_{ct.replace(' ', '_').replace('+', 'pos')}.csv", index=False)
        if ct == FOCUS:
            focus = (df, ctrl, stm, donors, Xc[:, det], a.loc[m], genes.symbol.to_numpy()[det])
    per_ct = pd.DataFrame(per_ct_rows)

    print("5/6 positive control, negative control, leave-one-donor-out")
    fdf, ctrl, stm, donors, Xf, af, gf = focus
    isg = fdf[fdf.gene.isin(ISG)]
    pos_ctrl = {
        "isg_genes_listed": len(ISG), "isg_genes_tested": int(len(isg)),
        "isg_sig_up_donor_level": int(((isg.fdr_donor_paired < FDR) & (isg.log2fc_donor > 0)).sum()),
        "isg_sig_up_cell_level": int(((isg.fdr_cell_wilcoxon < FDR)).sum()),
        "isg_median_log2fc_donor": float(isg.log2fc_donor.median()),
        "isg_all_8_donors_up": int((isg.n_donors_up == 8).sum()),
    }
    loo_df = loo(ctrl, stm, donors, fdf)
    nulls = []
    for ct in NULL_CELL_TYPES:
        m = (a.cell == ct).to_numpy()
        Xc = X[m]
        det = np.asarray((Xc[(a.stim[m] == "ctrl").to_numpy()] > 0).mean(0)).ravel() >= MIN_DETECT_FRAC
        nulls.append(null_splits(Xc[:, det], a.loc[m], genes.symbol.to_numpy()[det], ct))
        print(f"    null {ct}: median FP cell={nulls[-1].false_pos_cell_level.median()} "
              f"donor={nulls[-1].false_pos_donor_level.median()}")
    nulls = pd.concat(nulls, ignore_index=True)

    per_ct.to_csv(RES / "per_cell_type.csv", index=False)
    nulls.to_csv(RES / "null_splits.csv", index=False)
    loo_df.to_csv(RES / "leave_one_donor_out.csv", index=False)
    isg.to_csv(RES / "positive_control_isg.csv", index=False)

    null_summary = {}
    for ct in NULL_CELL_TYPES:
        s = nulls[nulls.cell_type == ct]
        null_summary[ct] = {
            "n_splits": int(len(s)), "n_genes_tested": int(s.n_genes_tested.iloc[0]),
            "median_false_pos_cell_level": float(s.false_pos_cell_level.median()),
            "max_false_pos_cell_level": int(s.false_pos_cell_level.max()),
            "splits_with_any_false_pos_cell_level": int((s.false_pos_cell_level > 0).sum()),
            "median_false_pos_donor_level": float(s.false_pos_donor_level.median()),
            "max_false_pos_donor_level": int(s.false_pos_donor_level.max()),
            "splits_with_any_false_pos_donor_level": int((s.false_pos_donor_level > 0).sum()),
            "median_lambda_gc_cell_level": round(float(s.lambda_gc_cell_level.median()), 2),
            "median_lambda_gc_donor_level": round(float(s.lambda_gc_donor_level.median()), 2),
            "median_frac_p_lt_0.05_cell_level": round(float(s["frac_p_lt_0.05_cell_level"].median()), 3),
            "median_frac_p_lt_0.05_donor_level": round(float(s["frac_p_lt_0.05_donor_level"].median()), 3),
        }
    focus_row = per_ct[per_ct.cell_type == FOCUS].iloc[0].to_dict()
    summary = {
        "title": "Donor-level versus cell-level differential expression in IFN-beta-stimulated human PBMCs",
        "dataset": {
            "accession": "GSE96583", "subset": "batch 2 (GSM2560248 ctrl, GSM2560249 IFN-beta stim)",
            "publication": "Kang HM et al. (2018) Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. Nat Biotechnol 36:89-94",
            "publication_doi": "10.1038/nbt.4042", "geo_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583",
            "n_donors": int(a.ind.nunique()), "donors": sorted(a.ind.unique()),
            "files": checks, "total_download_bytes": int(sum(v["bytes"] for v in checks.values())),
        },
        "qc": qc_steps,
        "parameters": {"fdr": FDR, "min_genes_per_cell": MIN_GENES_PER_CELL, "max_pct_mt": MAX_PCT_MT,
                       "min_detect_frac": MIN_DETECT_FRAC, "min_cells_per_sample": MIN_CELLS_PER_SAMPLE,
                       "cell_level_test": "two-sided Mann-Whitney U on log1p(CP10k), cells as replicates",
                       "donor_level_test": "paired t-test on pseudobulk log2 CPM (prior count 0.5), donors as replicates",
                       "null_donor_level_test": "Student t-test on pseudobulk log2 CPM, 4 vs 4 donors",
                       "multiple_testing": "Benjamini-Hochberg"},
        "real_contrast_per_cell_type": per_ct.to_dict(orient="records"),
        "focus_cell_type": FOCUS, "focus_real_contrast": focus_row,
        "positive_control_isg": pos_ctrl,
        "negative_control_null_splits": null_summary,
        "leave_one_donor_out": {
            "cell_type": FOCUS,
            "min_retained_fraction": round(float(loo_df.retained_fraction_of_full_set.min()), 3),
            "median_retained_fraction": round(float(loo_df.retained_fraction_of_full_set.median()), 3),
            "min_spearman_log2fc_vs_full": round(float(loo_df.spearman_log2fc_vs_full.min()), 4),
            "per_donor": loo_df.to_dict(orient="records"),
        },
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                        "pandas": pd.__version__},
    }

    # tidy long-format metrics table: every headline number in README comes from here
    rows = [("dataset", "n_donors", summary["dataset"]["n_donors"])]
    rows += [("qc", k, v) for k, v in qc_steps.items()]
    for r in per_ct_rows:
        for k, v in r.items():
            if k != "cell_type":
                rows.append((f"real_contrast:{r['cell_type']}", k, v))
    rows += [("positive_control_isg:" + FOCUS, k, v) for k, v in pos_ctrl.items()]
    for ct, d in null_summary.items():
        rows += [(f"negative_control:{ct}", k, v) for k, v in d.items()]
    rows += [("leave_one_donor_out:" + FOCUS, k, v) for k, v in summary["leave_one_donor_out"].items()
             if k not in ("per_donor", "cell_type")]
    pd.DataFrame(rows, columns=["section", "metric", "value"]).to_csv(RES / "metrics.csv", index=False)
    (RES / "summary.json").write_text(json.dumps(summary, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)))

    print("6/6 figures")
    plt = style()
    f1 = figure1(plt, per_ct, nulls, loo_df)
    f2 = figure2(plt, fdf, ctrl, stm, donors, list(gf))
    for f, name in [(f1, "fig1_pseudoreplication_benchmark"), (f2, "fig2_cd14_monocyte_isg_donor_pairs")]:
        f.savefig(FIG / f"{name}.png", dpi=300, facecolor="white")
        f.savefig(FIG / f"{name}.svg", facecolor="white")
    print("done")


if __name__ == "__main__":
    main()

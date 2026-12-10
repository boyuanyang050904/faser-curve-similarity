"""Figure helpers shared by notebooks 07 (final results) and 08 (E-value sweep)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from mifaser_utils import curve_np, MIN_L

METRIC_LABEL = {"Id": "Percentage sequence identity",
                "Sim": "Percentage sequence similarity",
                "PosPct": "Percentage positives (BLOSUM62 > 0)"}
METRIC_NOTE = {"Sim": "Similarity = mean BLOSUM62 per aligned position / 5.8",
               "PosPct": "Positives = aligned pairs with BLOSUM62 > 0"}
YMAX = {"Id": 103, "Sim": 115, "PosPct": 103}
COLOR = {"Id": "#2a78d6", "Sim": "#eb6834", "PosPct": "#00a07a"}


def _formula(a, b):
    return f"{b:.1f}·L$^{{-{a:.3f}(1+e^{{-L/1000}})}}$"


def rost_style(df, metric, curves, out, title=None, n_points=4000, seed=0):
    """Two-panel scatter in the style of Rost 1999 Fig. 3: (A) positives, (B) negatives, X vs L.

    curves: list of (label, a, b, color, linestyle). Up to n_points points per panel (random sample).
    """
    rng = np.random.default_rng(seed)
    Lg = np.linspace(MIN_L, 90, 400)
    ymax = YMAX[metric]
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 11, "axes.grid": False,
                         "axes.spines.top": True, "axes.spines.right": True}):
        fig, axes = plt.subplots(2, 1, figsize=(5.2, 7.6), sharex=True)
        for ax, (lab, tag, lt) in zip(axes, [(True, "A", "Positives (same 4-digit EC)"),
                                              (False, "B", "Negatives (different EC)")]):
            s = df[df.label == lab]; n = len(s); s = s.sample(min(n_points, n), random_state=seed)
            ax.scatter(s.L + rng.uniform(-.3, .3, len(s)), s[metric], s=2.5, c="black", lw=0, alpha=.55,
                       rasterized=True)
            for clab, a, b, col, ls in curves:
                ax.plot(Lg, curve_np(Lg, a, b), color=col, lw=2.3, ls=ls, label=f"{clab}: {_formula(a, b)}")
            ax.axvspan(0, MIN_L, color="0.88", lw=0, zorder=0)
            ax.set_xlim(0, 90); ax.set_ylim(0, ymax); ax.set_yticks(range(0, 101, 20))
            ax.set_ylabel(METRIC_LABEL[metric]); ax.grid(True, ls=":", color="0.6", lw=.7)
            ax.text(-0.2, 1.06, tag, transform=ax.transAxes, fontsize=15, fontweight="bold", va="top")
            ax.set_title(f"{lt}   (showing {len(s):,} of {n:,})", fontsize=10.5, loc="left")
            ax.text(5.5, ymax * 0.04, "L < 11:\nalways\nnegative", ha="center", fontsize=7.5, color="0.35")
        axes[0].legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=.9)
        axes[1].set_xlabel("Number of residues aligned (L)")
        if title:
            fig.suptitle(title, fontsize=10.5, x=0.02, ha="left", y=0.995, color="0.25")
        if metric in METRIC_NOTE:
            axes[1].text(1, -0.2, METRIC_NOTE[metric], transform=axes[1].transAxes, ha="right", fontsize=7.5,
                         color="0.4")
        fig.tight_layout(); fig.savefig(out, dpi=300, facecolor="white"); plt.close(fig)
    return out


def l_distribution(df, queries_len, raw_hit_queries, out, search_label):
    """(A) stacked histogram of L for positives/negatives; (B) query peptide lengths, with/without a hit."""
    lab_hit = set(df["query"])
    with plt.rc_context({"font.size": 11, "axes.grid": False}):
        fig, axes = plt.subplots(2, 1, figsize=(5.6, 7.4))
        ax = axes[0]; e = np.arange(0.5, 84.5, 1)
        ax.hist([df.L[df.label], df.L[~df.label]], bins=e, stacked=True, color=["#1f77b4", "#bbbbbb"],
                label=["Positives (same EC)", "Negatives (different EC)"])
        ax.set_xlabel("Number of residues aligned (L)"); ax.set_ylabel("Alignments")
        ax.set_title(f"Labeled alignments (n = {len(df):,})", loc="left", fontsize=10.5)
        ax.legend(fontsize=8.5, frameon=False, loc="upper right")
        ax2 = axes[1]; e2 = np.arange(10.5, queries_len.max() + 1.5, 1)
        has_raw = queries_len.index.isin(raw_hit_queries); has_lab = queries_len.index.isin(lab_hit)
        ax2.hist(queries_len, bins=e2, color="#dddddd", label=f"All query peptides (n = {len(queries_len):,})")
        ax2.hist(queries_len[has_raw], bins=e2, color="#888888", label=f"with ≥1 MMseqs2 hit ({search_label})")
        ax2.hist(queries_len[has_lab], bins=e2, color="black", label="with ≥1 labeled alignment")
        ax2.set_xlabel("Query peptide length (aa)"); ax2.set_ylabel("Query peptides")
        ax2.set_title("Six-frame peptides from simulated reads", loc="left", fontsize=10.5)
        ax2.legend(fontsize=8.5, frameon=False, loc="upper right")
        for a_, tag in zip(axes, "AB"):
            a_.set_xlim(0, 90)
            for x, s in [(11, "L = 11"), (20, "L = 20")]:
                a_.axvline(x, color="#d62728", ls="--", lw=1.3)
                a_.text(x + 0.8, a_.get_ylim()[1] * 0.93, s, color="#d62728", fontsize=8.5, va="top")
            a_.text(-0.17, 1.06, tag, transform=a_.transAxes, fontsize=15, fontweight="bold", va="top")
            a_.spines[["top", "right"]].set_visible(False)
        fig.tight_layout(); fig.savefig(out, dpi=300, facecolor="white"); plt.close(fig)
    return out


def l_distribution_compare(bins_table, labels, colors, out):
    """Compare L bins across search settings. bins_table: rows (setting, L_bin) from mifaser_utils.length_bins."""
    order = list(dict.fromkeys(bins_table.setting))
    binl = list(dict.fromkeys(bins_table.L_bin))
    with plt.rc_context({"font.size": 10, "axes.grid": False}):
        fig, ax = plt.subplots(1, 3, figsize=(13, 4.0))
        w = 0.8 / len(order); x = np.arange(len(binl))
        for k, nm in enumerate(order):
            d = bins_table[bins_table.setting == nm].set_index("L_bin").reindex(binl)
            xs = x - 0.4 + w * (k + 0.5)
            ax[0].bar(xs, d.n.fillna(0) / 1000, w * 0.92, color=colors[nm], alpha=0.35, lw=0)
            ax[0].bar(xs, d.positives.fillna(0) / 1000, w * 0.92, color=colors[nm], lw=0, label=labels[nm])
            ax[1].plot(x, 100 * d.positive_rate, "o-", color=colors[nm], lw=2, ms=6, label=labels[nm])
            ax[2].plot(x[1:], 100 * d.queries_with_labeled_hit.iloc[1:], "o-", color=colors[nm], lw=2, ms=6,
                       label=labels[nm])
        ax[0].set_ylabel("Labeled alignments (thousands)")
        ax[0].set_title("Alignments per L bin\n(solid = positives, light = negatives)", loc="left", fontsize=10)
        ax[1].set_ylabel("Positive rate (%)"); ax[1].set_ylim(0, 100)
        ax[1].set_title("Share of positives per L bin", loc="left", fontsize=10)
        ax[2].set_ylabel("Peptides with ≥1 labeled alignment (%)"); ax[2].set_ylim(0, 100)
        ax[2].set_title("Query peptides with a hit,\nby peptide length", loc="left", fontsize=10)
        for a in ax:
            xx, ll = (x[1:], binl[1:]) if a is ax[2] else (x, binl)
            a.set_xticks(xx); a.set_xticklabels(ll)
            a.set_xlabel("Peptide length (aa)" if a is ax[2] else "L (aligned residues)")
            a.spines[["top", "right"]].set_visible(False); a.grid(axis="y", color="#e5e5e5", lw=0.8)
            a.set_axisbelow(True)
        ax[0].legend(frameon=False, fontsize=8.5, loc="upper right")
        fig.text(0.01, 0.005, "L < 11 alignments are always predicted negative by the curve. Self-hits removed. "
                 "Same queries/targets, -s 7.5, --max-seqs 10000 in all runs.", fontsize=8, color="#555")
        fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(out, dpi=200, facecolor="white"); plt.close(fig)
    return out

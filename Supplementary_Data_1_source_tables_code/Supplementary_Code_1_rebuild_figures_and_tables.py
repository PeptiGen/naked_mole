#!/usr/bin/env python3
"""Regenerate final NKM+ABP figures from processed tables.

The script intentionally keeps figure titles/captions outside the artwork, as required by
Scientific Reports submission style. Figure captions belong in the manuscript file.
"""
from __future__ import annotations

import os
import tempfile
import textwrap
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "nkm_abp_mpl_cache"))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch


ROOT = Path(__file__).resolve().parent
DATA1 = ROOT / "Supplementary_Data_1_source_tables_code"
if not DATA1.exists():
    DATA1 = ROOT
PROC = DATA1 / "processed_tables"
OUT = ROOT / "figures_final_rebuilt"
OUT.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
    "axes.labelsize": 9,
    "axes.titlesize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "legend.title_fontsize": 8,
    "savefig.dpi": 600,
    "axes.unicode_minus": False,
})

candidate = pd.read_csv(PROC / "candidate_table_NKM_ABP_only.csv")
descriptors = pd.read_csv(PROC / "peptide_descriptors_NKM_ABP_only.csv")
cancer = pd.read_csv(PROC / "cancer_viability_NKM_ABP_only.csv")
counter = pd.read_csv(PROC / "kidney_liver_counter_screen_NKM_ABP_only.csv")

colors = {"NKM": "#1f6b7a", "ABP": "#6d8a2a"}
light = {"NKM": "#eef7f9", "ABP": "#f3f7e8"}
heat_cmap = LinearSegmentedColormap.from_list(
    "viability", ["#7a255d", "#d77b61", "#f7eee9", "#c9dfdf", "#6ca6a6"]
)


def save(fig: plt.Figure, name: str) -> None:
    fig.savefig(OUT / f"{name}.png", dpi=600, bbox_inches="tight", pad_inches=0.14, facecolor="white")
    fig.savefig(
        OUT / f"{name}.tif",
        dpi=600,
        bbox_inches="tight",
        pad_inches=0.14,
        facecolor="white",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)


def draw_workflow_box(ax, x, y, w, h, color, face, count, detail, wrap=58):
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.012,rounding_size=0.008",
            facecolor=face,
            edgecolor=color,
            linewidth=1.2,
        )
    )
    ax.text(x + 0.018, y + h - 0.026, count, color=color, fontsize=9.8, weight="bold", va="top")
    ax.text(
        x + 0.018,
        y + h - 0.064,
        textwrap.fill(detail, width=wrap),
        color="#1f2933",
        fontsize=6.4,
        va="top",
        linespacing=1.15,
    )


def draw_arrow(ax, x, y_top, y_bottom, color):
    ax.annotate(
        "",
        xy=(x, y_bottom),
        xytext=(x, y_top),
        arrowprops=dict(arrowstyle="-|>", color=color, lw=1.0, shrinkA=0, shrinkB=0),
    )


# Figure 1: workflow, rebuilt with wrapped text and no embedded title/caption.
fig, ax = plt.subplots(figsize=(12.0, 7.1), facecolor="white")
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")

columns = {
    "NKM": {
        "x": 0.035,
        "w": 0.445,
        "header": "NKM: naked mole-rat proteome mining",
        "nodes": [
            ("21,436 proteins -> 14,000", "Naked Mole Rat Genome Resource FASTA; 8-21 aa windows; 1,000 candidates retained per length."),
            ("14,000 -> 1,000", "Merged top candidates ranked by relativeScore."),
            ("1,000 -> 310", "iDACP cytotoxic/anticancer positive predictions."),
            ("310 -> 176", "ENNAACT/Timmons HARD probability >=0.99."),
            ("176 -> 45", "ACPred-BMF prediction probability = 1."),
            ("45 -> 24", "Predicted hemolysis filters using HAPPENN/Timmons and DBAASP review."),
            ("24 -> 3", "Cell penetration, AMP, ProtParam and patent-identity checks."),
        ],
    },
    "ABP": {
        "x": 0.52,
        "w": 0.445,
        "header": "ABP: Blautia producta proteome mining",
        "nodes": [
            ("5,475 proteins -> top 1,000", "UniProt proteome UP000289794; 8-15 aa windows."),
            ("top 1,000 -> 69", "relativeScore >0.85."),
            ("69 -> 44", "DBAASP linear AMP prediction, protocol 3."),
            ("44 -> 6", "DBAASP clustering and feasibility checks; exploratory cytotoxicity screen."),
        ],
    },
}

for family, spec in columns.items():
    x, w, color = spec["x"], spec["w"], colors[family]
    ax.add_patch(
        FancyBboxPatch(
            (x, 0.925),
            w,
            0.045,
            boxstyle="round,pad=0.01,rounding_size=0.008",
            facecolor=color,
            edgecolor=color,
            linewidth=1.2,
        )
    )
    ax.text(x + 0.012, 0.947, spec["header"], color="white", fontsize=9.0, weight="bold", va="center")
    nodes = spec["nodes"]
    box_h = 0.104 if family == "NKM" else 0.128
    gap = 0.021 if family == "NKM" else 0.033
    top = 0.885
    centers = []
    for idx, (count, detail) in enumerate(nodes):
        y = top - (idx + 1) * box_h - idx * gap
        draw_workflow_box(ax, x, y, w, box_h, color, light[family], count, detail)
        centers.append((x + w / 2, y, y + box_h))
    for (_, y2, _), (xmid, _, ytop_next) in zip(centers, centers[1:]):
        draw_arrow(ax, xmid, y2 - 0.003, ytop_next + 0.003, color)

save(fig, "Figure_1_selection_workflow_final")


# Figure 2: physicochemical space with manual label offsets to prevent collisions.
fig, ax = plt.subplots(figsize=(7.2, 4.8), facecolor="white")
for family in ["NKM", "ABP"]:
    sub = descriptors[descriptors["family"] == family]
    ax.scatter(
        sub["mean_kd_hydrophobicity"],
        sub["net_charge_ph7_est"],
        s=np.clip(sub["mw_g_mol"] / 4.2, 155, 560),
        c=colors[family],
        label=family,
        alpha=0.86,
        edgecolor="black",
        linewidth=0.55,
        zorder=3,
    )

label_offsets = {
    "NKM9": (26, -18),
    "NKM14": (18, 8),
    "NKM17": (-16, -24),
    "ABP4": (-76, -32),
    "ABP10": (18, 24),
    "ABP40": (-72, 30),
    "ABP54": (-8, 44),
    "ABP58": (-72, 16),
    "ABP66": (18, 8),
}
for _, row in descriptors.iterrows():
    dx, dy = label_offsets.get(row["peptide"], (6, 4))
    ax.annotate(
        row["peptide"],
        (row["mean_kd_hydrophobicity"], row["net_charge_ph7_est"]),
        xytext=(dx, dy),
        textcoords="offset points",
        ha="left" if dx >= 0 else "right",
        va="center",
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82),
        arrowprops=dict(arrowstyle="-", color="0.45", lw=0.45, shrinkA=0, shrinkB=5),
        zorder=4,
    )
ax.axvline(0, color="0.70", lw=0.8, zorder=1)
ax.set_xlim(-0.78, 0.74)
ax.set_ylim(2.55, 6.45)
ax.set_xlabel("Mean Kyte-Doolittle hydrophobicity")
ax.set_ylabel("Estimated net charge at pH 7")
ax.grid(alpha=0.25, linewidth=0.5, zorder=0)
ax.legend(title="Route", frameon=False, loc="upper left")
save(fig, "Figure_2_peptide_descriptors_final")


# Figure 3: cancer-cell viability heatmap.
peptides = candidate["peptide"].tolist()
columns = [(cell, conc) for cell in ["SK-MEL-2", "ASPC-1", "A549"] for conc in [7, 70]]
labels = [f"{'AsPC-1' if c == 'ASPC-1' else c}\n{x} µg/mL" for c, x in columns]
matrix = np.full((len(peptides), len(columns)), np.nan)
for i, peptide in enumerate(peptides):
    for j, (cell, concentration) in enumerate(columns):
        hit = cancer[
            (cancer["compound"] == peptide)
            & (cancer["cell_line"] == cell)
            & (cancer["concentration_ug_ml"] == concentration)
        ]
        if len(hit):
            matrix[i, j] = hit.iloc[0]["mean_viability_fraction"] * 100

fig, ax = plt.subplots(figsize=(8.6, 6.3), facecolor="white")
im = ax.imshow(matrix, cmap=heat_cmap, vmin=50, vmax=130, aspect="auto")
ax.set_xticks(range(len(labels)))
ax.set_xticklabels(labels, fontsize=7.6)
ax.set_yticks(range(len(peptides)))
ax.set_yticklabels(peptides, fontsize=8.2)
ax.set_ylabel("Peptide")
for i in range(matrix.shape[0]):
    for j in range(matrix.shape[1]):
        value = matrix[i, j]
        ax.text(j, i, "n.d." if np.isnan(value) else f"{value:.1f}", ha="center", va="center", fontsize=6.8, weight="bold")
cb = fig.colorbar(im, ax=ax, shrink=0.77, pad=0.018)
cb.set_label("Mean viability (% untreated control)")
save(fig, "Figure_3_cancer_viability_heatmap_final")


# Figure 4: kidney/liver counter-screen in molar concentration units.
fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.3), sharey=True, facecolor="white")
for ax, model in zip(axes, ["HEK293 kidney", "HepG2 liver"]):
    for peptide in ["NKM9", "ABP40"]:
        sub = counter[(counter["compound"] == peptide) & (counter["cell_model"] == model)].sort_values("concentration_uM")
        if sub.empty:
            continue
        family = candidate.loc[candidate["peptide"] == peptide, "family"].iloc[0]
        ax.errorbar(
            sub["concentration_uM"],
            sub["mean_viability_fraction"] * 100,
            yerr=sub["sem_fraction"] * 100,
            marker="o",
            linewidth=1.8,
            capsize=3,
            color=colors[family],
            label=peptide,
        )
    ax.set_title(model)
    ax.set_xlabel("Concentration (µM)")
    ax.set_ylim(45, 112)
    ax.grid(alpha=0.28, linewidth=0.6)
axes[0].set_ylabel("Mean viability (% untreated control)")
axes[-1].legend(frameon=False, loc="best")
save(fig, "Figure_4_counter_screen_final")

print(f"Regenerated figures in {OUT}")

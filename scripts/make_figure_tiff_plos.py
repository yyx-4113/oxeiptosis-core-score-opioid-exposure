#!/usr/bin/env python3
"""Generate Figure 1 from the same audit outputs used by the manuscript."""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "scripts"))
from full_analysis import CACHE, RES, SETS, build_human_df, scores_from_logcpm

# PLOS ONE figure rules: Arial/Times 8-12 pt, 300-600 dpi, width <=2250 px,
# RGB (8 bit/channel), file named Fig1.tif.
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 9,
    "axes.titlesize": 9,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
})

df1, lc1, gi1, row1, s1 = build_human_df(CACHE / "gse174409_counts.gz", CACHE / "gse174409_meta.gz", "id", None)
df2, lc2, gi2, row2, s2 = build_human_df(CACHE / "gse182321_counts.gz", CACHE / "gse182321_meta.gz", "symbol", None)

nac = scores_from_logcpm(lc1[:, :40], row1, s1[:40], SETS["core3"], "id")
dlpfc = scores_from_logcpm(lc1[:, 40:], row1, s1[40:], SETS["core3"], "id")
ba9 = scores_from_logcpm(lc2, row2, s2, SETS["core3"], "symbol")

fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1.25, 1]})

ax = axes[0]
groups = [
    ("NAc\nGSE174409", nac, df1["exposed"].values[:40]),
    ("DLPFC\nGSE174409", dlpfc, df1["exposed"].values[40:]),
    ("BA9\nGSE182321", ba9, df2["exposed"].values),
]
for i, (label, sc, exp) in enumerate(groups):
    x0 = i * 2
    parts = ax.violinplot([sc[exp == 0], sc[exp == 1]], positions=[x0, x0 + 1], showextrema=False, widths=0.8)
    for p in parts["bodies"]:
        p.set_facecolor("#D3D1C7")
        p.set_edgecolor("#5F5E5A")
        p.set_alpha(0.75)
    ax.scatter([x0, x0 + 1], [np.mean(sc[exp == 0]), np.mean(sc[exp == 1])], color="#A32D2D", zorder=3, s=18)
    ax.text(x0, np.min(sc) - 0.75, "Ctrl", ha="center", fontsize=8)
    ax.text(x0 + 1, np.min(sc) - 0.75, "OUD", ha="center", fontsize=8)
    ax.text(x0 + 0.5, np.max(sc) + 0.05, label, ha="center", fontsize=8, va="bottom")
ax.set_ylabel("Core3 score (gene-wise z, mean)")
ax.set_xticks([])
ax.spines[["top", "right"]].set_visible(False)

ax = axes[1]
prim = pd.read_csv(RES / "primary_tests.tsv", sep="\t")
human = prim[prim["cohort"].isin(["GSE174409", "GSE182321"])].copy()
labels = [f"{r.region} {r.set}" for r in human.itertuples()]
y = np.arange(len(labels))
ax.errorbar(human["beta_exposed"], y, xerr=[human["beta_exposed"] - human["ci95_low"], human["ci95_high"] - human["beta_exposed"]], fmt="o", color="#185FA5", ecolor="#85B7EB", capsize=3)
ax.axvline(0, color="#888780", lw=0.8, ls="--")
ax.set_yticks(y)
ax.set_yticklabels(labels, fontsize=8)
ax.invert_yaxis()
ax.set_xlabel("Adjusted beta (OUD vs control)")
ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
raw = RES / "_figure1_rgba.tmp.tif"
fig.savefig(raw, dpi=300, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
# Matplotlib emits RGBA when any artist has alpha; PLOS accepts RGB only.
im = Image.open(raw).convert("RGBA")
bg = Image.new("RGBA", im.size, "white")
bg.alpha_composite(im)
out = RES / "Fig1.tif"
bg.convert("RGB").save(out, format="TIFF", dpi=(300, 300), compression="tiff_lzw")
raw.unlink()
print("saved", out)

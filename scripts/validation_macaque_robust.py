#!/usr/bin/env python3
"""Robustness checks for the macaque validation result.

Addresses reviewer concerns: (1) pair structure ignored by unpaired MWU;
(2) exact p at theoretical minimum, fragile to one animal; (3) complete
separation. All expectations derived from the authoritative TSV/JSON.
Does NOT import validation_macaque.py.
"""
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, binomtest

BASE = Path(__file__).resolve().parents[1]
RES = BASE / "results"
df = pd.read_csv(RES / "validation_macaque_pseudobulk.tsv", sep="\t")


def sign_flip_p(diffs):
    """Two-sided exact sign-flip (permutation) p for paired differences."""
    diffs = np.asarray(diffs, dtype=float)
    obs = abs(diffs.mean())
    n = len(diffs)
    count = 0
    total = 0
    for signs in itertools.product([-1, 1], repeat=n):
        total += 1
        if abs(np.dot(signs, diffs) / n) >= obs - 1e-12:
            count += 1
    return count / total


results = {}
for score in ["core3", "core4"]:
    ctrl = df.loc[df.exposed == 0, score].to_numpy()
    exp = df.loc[df.exposed == 1, score].to_numpy()
    # 1. Unpaired exact MWU.
    u, pu = mannwhitneyu(ctrl, exp, alternative="two-sided", method="exact")
    hl = float(np.median(np.subtract.outer(ctrl, exp)))
    # 2. Exact permutation distribution of the Mann-Whitney U statistic over
    #    all C(8,4)=70 label assignments. mid-p must be computed on the SAME
    #    statistic as the exact test (U), not on the HL effect size; otherwise
    #    mid-p can spuriously exceed the exact p value.
    vals = df[score].to_numpy()
    u_stats = []
    for comb in itertools.combinations(range(len(vals)), 4):
        e = vals[list(comb)]
        c = vals[[i for i in range(len(vals)) if i not in comb]]
        uu, _ = mannwhitneyu(c, e, alternative="less", method="exact")
        u_stats.append(int(uu))
    n_perm = len(u_stats)
    u_obs = int(u)  # observed U for control < exposed direction = 0
    p_perm = 2 * sum(1 for x in u_stats if x <= u_obs) / n_perm
    p_mid = 2 * (sum(1 for x in u_stats if x < u_obs) +
                 0.5 * sum(1 for x in u_stats if x == u_obs)) / n_perm
    # 3. Paired analysis by A/B/C/D.
    pair_diffs = []
    for pair in sorted(df["pair"].unique()):
        e = df[(df.pair == pair) & (df.exposed == 1)][score].iloc[0]
        c = df[(df.pair == pair) & (df.exposed == 0)][score].iloc[0]
        pair_diffs.append(e - c)
    pair_diffs = np.array(pair_diffs)
    p_sign = binomtest(int(np.sum(pair_diffs > 0)), len(pair_diffs), 0.5,
                       alternative="two-sided").pvalue
    p_flip = sign_flip_p(pair_diffs)
    # 4. Leave-one-animal-out (unpaired exact MWU direction retention).
    loo = []
    for i, m in enumerate(df["unit"]):
        sub = df[df["unit"] != m]
        c = sub.loc[sub.exposed == 0, score].to_numpy()
        e = sub.loc[sub.exposed == 1, score].to_numpy()
        _, pp = mannwhitneyu(c, e, alternative="two-sided", method="exact")
        loo.append({"dropped": m, "HL": float(np.median(np.subtract.outer(c, e))), "p": float(pp)})
    # 5. Leave-one-pair-out (paired sign test on remaining 3 pairs).
    lopo = []
    for i, pair in enumerate(sorted(df["pair"].unique())):
        d = np.delete(pair_diffs, i)
        lopo.append({"dropped_pair": pair,
                     "n_positive": int(np.sum(d > 0)),
                     "p_sign": float(binomtest(int(np.sum(d > 0)), len(d), 0.5,
                                               alternative="two-sided").pvalue)})
    # 6. Per-gene direction.
    genes = {}
    for g in ["log2cpm_KEAP1", "log2cpm_PGAM5", "log2cpm_AIFM1", "log2cpm_NFE2L2"]:
        c = df.loc[df.exposed == 0, g].to_numpy()
        e = df.loc[df.exposed == 1, g].to_numpy()
        _, pg = mannwhitneyu(c, e, alternative="two-sided", method="exact")
        genes[g] = {"HL": float(np.median(np.subtract.outer(c, e))), "p": float(pg)}

    results[score] = {
        "unpaired_mwu_p": float(pu),
        "HL_control_minus_exposed": hl,
        "permutation_p_70": float(p_perm),
        "permutation_mid_p": float(p_mid),
        "n_permutations": n_perm,
        "paired_diffs_exposed_minus_control": pair_diffs.tolist(),
        "paired_sign_test_p": float(p_sign),
        "paired_signflip_p": float(p_flip),
        "paired_n_positive": int(np.sum(pair_diffs > 0)),
        "leave_one_animal_out": loo,
        "leave_one_pair_out": lopo,
        "per_gene": genes,
    }

out = {"note": "macaque n=4v4; paired A-D structure; exact MWU p=0.0286 is theoretical minimum (2/70); paired sign-test p=0.125 and LOO p=0.057 are also structural minima for n=4, NOT evidence of instability",
       "results": results}
(RES / "validation_macaque_robustness.json").write_text(
    json.dumps(out, indent=2), encoding="utf-8")
for score, r in results.items():
    print(f"\n=== {score} ===")
    print(f"unpaired exact p = {r['unpaired_mwu_p']:.4f}; HL = {r['HL_control_minus_exposed']:+.3f}")
    print(f"full-permutation p = {r['permutation_p_70']:.4f}; mid-p = {r['permutation_mid_p']:.4f} ({r['n_permutations']} assignments)")
    print(f"paired sign test p = {r['paired_sign_test_p']:.4f}; sign-flip p = {r['paired_signflip_p']:.4f}; {r['paired_n_positive']}/4 positive")
    print("LOO unpaired:", [(x['dropped'], round(x['HL'], 2), round(x['p'], 3)) for x in r['leave_one_animal_out']])
    print("LOPO paired:", [(x['dropped_pair'], x['n_positive'], round(x['p_sign'], 3)) for x in r['leave_one_pair_out']])
    print("per-gene HL:", {k: round(v['HL'], 3) for k, v in r['per_gene'].items()})

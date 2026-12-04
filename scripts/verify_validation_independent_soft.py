#!/usr/bin/env python3
"""Dependency-light independent check of the human snRNA-seq validation.

Labels come from the cached NCBI GSOFT metadata (GSE225158_family.soft.gz),
NOT from the h5ad used by validation_human.py; scores come from the exported
pseudobulk TSV.  Only numpy/pandas/scipy are required (no anndata/statsmodels).
The OLS slope for a binary predictor equals mean(exposed) - mean(control),
so its sign is computed directly without a regression library.
"""
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BASE = Path(__file__).resolve().parents[1]
SOFT = BASE / "results/_cache_validation/GSE225158_family.soft.gz"
PB = BASE / "results/validation_human_pseudobulk.tsv"
RES = BASE / "results"


def soft_labels():
    """Return {subject_id: 1 if OUD else 0} from GEO sample characteristics."""
    labels = {}
    subject = None
    with gzip.open(SOFT, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!Sample_characteristics_ch1 = subject: "):
                subject = line.split("subject: ", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1 = dx oud: ") and subject:
                labels[subject] = int(line.split("dx oud: ", 1)[1].strip().upper() == "OUD")
                subject = None
    return labels


def main():
    labels = soft_labels()
    df = pd.read_csv(PB, sep="\t").query("cellclass == 'all'").reset_index(drop=True)
    df["subject"] = df["unit"].str.split(".").str[1]
    df["exposed"] = df["subject"].map(labels)
    assert df["exposed"].notna().all(), set(df.loc[df.exposed.isna(), "subject"])

    cols = ["log2cpm_KEAP1", "log2cpm_PGAM5", "log2cpm_AIFM1", "log2cpm_NFE2L2"]
    mat = df[cols].to_numpy(dtype=float)
    z = (mat - mat.mean(axis=0)) / mat.std(axis=0, ddof=1)
    df["core3"] = z[:, :3].mean(axis=1)
    df["core4"] = z.mean(axis=1)

    ref = json.loads((RES / "validation_human.json").read_text(encoding="utf-8"))
    checks = []

    def ck(name, ok, detail=""):
        checks.append((name, bool(ok), detail))

    ck("12 donors", len(df) == 12, str(len(df)))
    ck("6 OUD / 6 control", int(df.exposed.sum()) == 6, str(int(df.exposed.sum())))
    for row in ref["primary"]:
        s = row["set"]
        ctrl = df.loc[df.exposed == 0, s].to_numpy()
        oud = df.loc[df.exposed == 1, s].to_numpy()
        u, p = mannwhitneyu(ctrl, oud, alternative="two-sided", method="exact")
        hl = float(np.median(np.subtract.outer(ctrl, oud)))
        beta = float(oud.mean() - ctrl.mean())
        ck(f"{s} MWU p", abs(p - row["p_exact"]) < 1e-9, f"{p:.6g} vs {row['p_exact']:.6g}")
        ck(f"{s} HL", abs(hl - row["hodges_lehmann_control_minus_exposed"]) < 1e-9,
           f"{hl:+.4f} vs {row['hodges_lehmann_control_minus_exposed']:+.4f}")
        ck(f"{s} OLS beta sign", np.sign(beta) == np.sign(row["ols_beta_exposed"]),
           f"{beta:+.4f} vs {row['ols_beta_exposed']:+.4f}")
        print(f"{s}: HL(control-OUD)={hl:+.4f}  beta(OUD)={beta:+.4f}  U={u:.0f}  p={p:.4f}")

    print("\n=== DIRECTION AUDIT (control minus exposed) ===")
    print("Discovery GSE174409 NAc: HL(control-OUD) = +0.793  => OUD LOWER")
    for row in ref["primary"]:
        hl = row["hodges_lehmann_control_minus_exposed"]
        print(f"Validation {row['set']}: HL={hl:+.4f} => "
              f"{'SAME direction' if hl > 0 else 'OPPOSITE direction (not supportive)'}; "
              f"p={row['p_exact']:.4f}")

    n = sum(ok for _, ok, _ in checks)
    print(f"\n{n}/{len(checks)} checks passed")
    for name, ok, detail in checks:
        if not ok:
            print("FAIL", name, detail)


if __name__ == "__main__":
    main()

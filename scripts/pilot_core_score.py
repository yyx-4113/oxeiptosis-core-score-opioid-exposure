#!/usr/bin/env python3
"""Exploratory pilot: oxeiptosis-core transcript score in public opioid cohorts.

Self-contained, stdlib-only. Outputs a JSON audit file with exact numbers.
All URLs are NCBI GEO FTP supplementary/series-matrix files.

Do NOT treat these results as confirmatory: gene sets and comparisons were
selected after inspecting the data. Use for feasibility assessment only.
"""

import csv
import gzip
import json
import math
import statistics
import urllib.request
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
CACHE = BASE / "results" / "_cache"
OUT = BASE / "results" / "pilot_core_score.json"
CACHE.mkdir(parents=True, exist_ok=True)

URLS = {
    "gse174409_counts": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174409/suppl/GSE174409_human_Opioid_filtered_2020.csv.gz",
    "gse174409_meta": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174409/matrix/GSE174409_series_matrix.txt.gz",
    "gse182321_counts": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182321/suppl/GSE182321_Raw_counts_matrix_UTHBC.csv.gz",
    "gse182321_meta": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE182nnn/GSE182321/matrix/GSE182321_series_matrix.txt.gz",
    "gse117319_fpkm": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE117nnn/GSE117319/suppl/GSE117319_Rat_FPKM.txt.gz",
}

ENSEMBL = {
    "KEAP1": "ENSG00000079999",
    "PGAM5": "ENSG00000247077",
    "AIFM1": "ENSG00000156709",
    "NFE2L2": "ENSG00000116044",
}
SETS = {
    "core3": ["KEAP1", "PGAM5", "AIFM1"],
    "core4": ["KEAP1", "PGAM5", "AIFM1", "NFE2L2"],
}


def get(key):
    p = CACHE / (key + ".gz")
    if not p.exists():
        urllib.request.urlretrieve(URLS[key], p)
    return p


def mwu_p(a, b):
    """Two-sided Mann-Whitney U with normal approximation and tie correction."""
    na, nb = len(a), len(b)
    u = sum(1 for x in a for y in b if x > y) + 0.5 * sum(1 for x in a for y in b if x == y)
    mu = na * nb / 2
    sd = math.sqrt(na * nb * (na + nb + 1) / 12)
    z = (u - mu) / sd if sd else 0.0
    return math.erfc(abs(z) / math.sqrt(2))


def zscore_matrix(logcols):
    zs = []
    for col in logcols:
        m = statistics.mean(col)
        s = statistics.stdev(col) or 1.0
        zs.append([(x - m) / s for x in col])
    return zs


def score_set(zs, n_samples):
    return [statistics.mean([zs[i][j] for i in range(len(zs))]) for j in range(n_samples)]


def parse_gse174409():
    counts = {}
    with gzip.open(get("gse174409_counts"), "rt") as f:
        header = f.readline().rstrip("\n").split(",")[1:]
        samples = [x.strip('"') for x in header]
        totals = {s: 0.0 for s in samples}
        wanted = set(ENSEMBL.values())
        for line in f:
            v = line.rstrip("\n").split(",")
            gid = v[0].strip('"')
            vals = [float(x) for x in v[1:]]
            for s, x in zip(samples, vals):
                totals[s] += x
            if gid in wanted:
                counts[gid] = vals
    logcols = {}
    for gene, eid in ENSEMBL.items():
        logcols[gene] = [math.log2(x / totals[s] * 1e6 + 1) for x, s in zip(counts[eid], samples)]

    diag = []
    with gzip.open(get("gse174409_meta"), "rt") as f:
        for line in f:
            if line.startswith("!Sample_characteristics_ch1") and "diagnosis:" in line:
                diag = [("CONT" if "CONT" in x else "OUD") for x in line.rstrip().split("\t")[1:]]
                break
    return samples, diag, logcols


def parse_gse182321():
    counts = {}
    with gzip.open(get("gse182321_counts"), "rt") as f:
        header = f.readline().rstrip("\n").split(",")
        samples = [x.strip('"') for x in header[3:]]
        totals = {s: 0.0 for s in samples}
        for line in f:
            v = line.rstrip("\n").split(",")
            gene = v[1].strip('"')
            vals = [float(x) for x in v[3:]]
            for s, x in zip(samples, vals):
                totals[s] += x
            if gene in ENSEMBL:
                counts[gene] = vals
    logcols = {}
    for gene in ENSEMBL:
        logcols[gene] = [math.log2(x / totals[s] * 1e6 + 1) for x, s in zip(counts[gene], samples)]

    titles, diag = [], []
    with gzip.open(get("gse182321_meta"), "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
            if line.startswith("!Sample_characteristics_ch1") and "subject label" in line:
                diag = [("CONT" if "Ctrl" in x else "OUD") for x in line.rstrip().split("\t")[1:]]
                break
    grp = dict(zip(titles, diag))
    diag = [grp.get(s, "NA") for s in samples]
    return samples, diag, logcols


def parse_gse117319():
    fpkm = {}
    with gzip.open(get("gse117319_fpkm"), "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        samples = header[1:]
        for line in f:
            v = line.rstrip("\n").split("\t")
            fpkm[v[0]] = [float(x) for x in v[1:]]
    rat = {"KEAP1": "KEAP1", "PGAM5": "PGAM5", "AIFM1": "AIFM1", "NFE2L2": "NFE2L2"}
    logcols = {g: fpkm[s] for g, s in rat.items()}
    diag = ["PBS"] * 4 + ["MORPH"] * 4 + ["OTHER"] * 12
    return samples[:8], diag[:8], {g: v[:8] for g, v in logcols.items()}


def analyse(samples, diag, logcols, label):
    out = {}
    for sname, genes in SETS.items():
        zs = zscore_matrix([logcols[g] for g in genes])
        score = score_set(zs, len(samples))
        a = [score[i] for i, d in enumerate(diag) if d == "OUD" or d == "MORPH"]
        b = [score[i] for i, d in enumerate(diag) if d == "CONT" or d == "PBS"]
        out[sname] = {
            "n_exposed": len(a),
            "n_control": len(b),
            "mean_exposed": round(statistics.mean(a), 4),
            "mean_control": round(statistics.mean(b), 4),
            "delta_control_minus_exposed": round(statistics.mean(b) - statistics.mean(a), 4),
            "p_mwu_two_sided": mwu_p(a, b),
        }
    return {"label": label, "n_total": len(samples), "sets": out}


def main():
    s1, d1, l1 = parse_gse174409()
    s2, d2, l2 = parse_gse182321()
    s3, d3, l3 = parse_gse117319()
    regions = {
        "GSE174409_NAc": analyse(s1[:40], d1[:40], {g: v[:40] for g, v in l1.items()}, "human NAc discovery"),
        "GSE174409_DLPFC": analyse(s1[40:], d1[40:], {g: v[40:] for g, v in l1.items()}, "human DLPFC discovery"),
        "GSE182321_BA9": analyse(s2, d2, l2, "human BA9 validation"),
        "GSE117319_rat_microglia": analyse(s3, d3, l3, "rat microglia negative control"),
    }
    payload = {
        "status": "EXPLORATORY_NOT_PREREGISTERED",
        "method": "CPM+log2 for counts, raw FPKM for rat; per-gene z-score across cohort; mean of gene z-scores; Mann-Whitney U two-sided normal approximation",
        "gene_sets": SETS,
        "urls": URLS,
        "regions": regions,
    }
    OUT.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(regions, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

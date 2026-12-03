#!/usr/bin/env python3
"""Independent verification of the human snRNA-seq validation result.

Does NOT import validation_human.py. Re-reads donor/exposure labels directly from
the h5ad and uses the already-exported pseudobulk TSV (raw counts per donor),
then recomputes core3/core4 scores, MWU and OLS with independent code.
"""
import json
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
import statsmodels.formula.api as smf

BASE = Path(__file__).resolve().parents[1]
H5 = BASE / 'results/_cache_validation/human_dorsal_striatum.h5ad'
PB = BASE / 'results/validation_human_pseudobulk.tsv'
RES = BASE / 'results'

def main():
    a = ad.read_h5ad(H5, backed='r')
    labels = {}
    for d in a.obs['donor_id'].unique():
        m = a.obs['donor_id'].to_numpy() == d
        dx = set(a.obs['Dx_OUD'].to_numpy()[m])
        assert len(dx) == 1
        labels[d] = int(next(iter(dx)) == 'OUD')
    df = pd.read_csv(PB, sep='\t').query("cellclass == 'all'").reset_index(drop=True)
    df['exposed'] = df['unit'].map(labels)
    assert df['exposed'].notna().all()
    g = ['log2cpm_KEAP1','log2cpm_PGAM5','log2cpm_AIFM1','log2cpm_NFE2L2']
    # Recompute z-scores with a different implementation (numpy, explicit mean/std).
    mat = df[g].to_numpy(dtype=float)
    mu = mat.mean(axis=0); sd = mat.std(axis=0, ddof=1)
    z = (mat - mu) / sd
    df['core3'] = z[:, :3].mean(axis=1)
    df['core4'] = z.mean(axis=1)

    ref = json.loads((RES/'validation_human.json').read_text(encoding='utf-8'))
    checks = []
    def ck(name, cond, detail=''):
        checks.append((name, bool(cond), detail))
    ck('12 donors', len(df) == 12, str(len(df)))
    ck('6 OUD / 6 control', int(df.exposed.sum()) == 6, str(int(df.exposed.sum())))
    for r in ref['primary']:
        s = r['set']
        ctrl = df.loc[df.exposed == 0, s].to_numpy()
        oud = df.loc[df.exposed == 1, s].to_numpy()
        u, p = mannwhitneyu(ctrl, oud, alternative='two-sided', method='exact')
        hl = float(np.median(np.subtract.outer(ctrl, oud)))
        m = smf.ols('y ~ exposed', data=df.assign(y=df[s])).fit()
        ck(f'{s} MWU p', abs(p - r['p_exact']) < 1e-9, f'{p:.6g} vs {r["p_exact"]:.6g}')
        ck(f'{s} HL', abs(hl - r['hodges_lehmann_control_minus_exposed']) < 1e-9,
           f'{hl:+.4f} vs {r["hodges_lehmann_control_minus_exposed"]:+.4f}')
        ck(f'{s} OLS beta sign', np.sign(m.params['exposed']) == np.sign(r['ols_beta_exposed']),
           f'{m.params["exposed"]:+.4f} vs {r["ols_beta_exposed"]:+.4f}')
        print(f'{s}: HL(control-oud)={hl:+.4f}  OLS beta(exposed)={m.params["exposed"]:+.4f}  p={p:.4f}')

    print('\n=== DIRECTION AUDIT (control minus exposed) ===')
    print('Discovery GSE174409 NAc: HL(control-OUD) = +0.793  => OUD LOWER')
    for r in ref['primary']:
        hl = r['hodges_lehmann_control_minus_exposed']
        same = hl > 0
        print(f'Validation {r["set"]}: HL = {hl:+.4f} => '
              f'{"SAME direction" if same else "OPPOSITE direction (not supportive)"}; p={r["p_exact"]:.4f}')
    print(f'\n{sum(c[1] for c in checks)}/{len(checks)} checks passed')
    for n, ok, det in checks:
        if not ok: print('FAIL', n, det)

if __name__ == '__main__':
    main()

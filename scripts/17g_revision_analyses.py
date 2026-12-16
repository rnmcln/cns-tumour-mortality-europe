"""Step 17g: analyses added in the revision of December 2026 (deviations table, entries 24-27 and 29; none pre-specified).

1. Paired rate contrasts (deviations table, entry 24). For the Set L total (pooled deaths and person-years) and each country with
   country-level results: absolute change in the age-standardised rate (2013 ESP, grid 0-14, 15-19, ..., 85+)
   between 2003-05 and 2020-22 for malignant (C70-C72) and combined-code deaths (C70-C72, D32-D33, D42-D43),
   and the paired difference (combined-code change minus malignant change, which equals the change in the
   benign/uncertain-coded rate). Intervals: 2,000 Poisson draws of every elementary death count (malignant and
   each benign/uncertain group drawn once and summed), so that the nesting of malignant within combined-code
   deaths is preserved. Repeated with 2017-19 as the end period.
2. Country comparisons with 2017-19 as the end period (deviations table, entry 24): ranks and percentage changes on both outcomes,
   and whether the opposite trend directions of the primary analysis persist.
3. Code composition (deviations table, entry 25): age-standardised share of the combined-code rate assigned to benign/uncertain codes
   (all, D43 and D32) by country and period, with intervals from the same draws.
4. Anatomically matched outcomes (deviations table, entry 26), in the countries coding all malignant CNS tumour deaths at four
   characters in both periods (as in step 17b): C71; C71 + D33.0-D33.2 + D43.0-D43.2; C71 + D43.0-D43.2.
   Age-standardised rates, percentage change with Poisson intervals, and the Das Gupta decomposition.
Outputs: output/tables/revision_paired_contrasts.csv, revision_country_comparisons_2017_19.csv,
         revision_code_composition.csv, revision_matched_outcomes.csv, revision_matched_decomposition.csv
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from config import OUTPUT, ROOT, SEED, BASE_L, END_L
from lib.data import load_panel, collapse, esp_weights
from lib.decomp import decompose

TAB = OUTPUT / 'tables'
GRID = [0, 15] + list(range(20, 90, 5))
NSIM = 2000
ELEM = ['MAL', 'D32', 'D33', 'D42', 'D43']
END_S = (2017, 2019)
PERIODS = {'0': BASE_L, '1': END_L, 's': END_S}


def ci(x):
    return np.percentile(x, [2.5, 97.5])


def main():
    p = load_panel()
    p = p[p['pop'].notna()]
    cs = pd.read_csv(ROOT / 'protocol' / 'country_sets.csv')
    L = cs[cs.set_L].geo.tolist()
    REP = [g for g in L if g in set(cs[cs.country_level_reporting].geo)]
    w = esp_weights(GRID)
    w = (w / w.sum()).to_numpy()
    rng = np.random.default_rng(SEED + 70)

    # ---- draws of elementary counts by country, period and age (both sexes pooled) -------------------------
    cnt, sim, pop = {}, {}, {}
    for per, (a, b) in PERIODS.items():
        q = collapse(p[p.geo.isin(L) & p.year.between(a, b)], GRID, by=('geo',), value_cols=ELEM + ['pop'])
        for g in L:
            s = q[q.geo == g].set_index('age').reindex(sorted(GRID))
            pop[(per, g)] = s['pop'].to_numpy()
            for e in ELEM:
                cnt[(per, g, e)] = s[e].to_numpy()
                sim[(per, g, e)] = rng.poisson(np.broadcast_to(s[e].to_numpy(), (NSIM, len(GRID))))
    OUT = {'MAL': ['MAL'], 'BU': ['D32', 'D33', 'D42', 'D43'], 'COMP': ELEM, 'D43': ['D43'], 'D32': ['D32']}

    def asr(per, geos, out, draws=False):
        n = sum(pop[(per, g)] for g in geos)
        src = sim if draws else cnt
        d = sum(src[(per, g, e)] for g in geos for e in OUT[out])
        return (d / n * w).sum(-1) * 1e5

    units = [('Set L total', L)] + [(g, [g]) for g in REP]

    # ---- 1. paired contrasts --------------------------------------------------------------------------------
    rows = []
    for end in ['1', 's']:
        for name, geos in units:
            r = {'unit': name, 'end_period': f'{PERIODS[end][0]}-{PERIODS[end][1]}'}
            ch = {}
            for o in ['MAL', 'COMP', 'BU']:
                r[f'asr0_{o}'], r[f'asr1_{o}'] = asr('0', geos, o), asr(end, geos, o)
                r[f'chg_{o}'] = r[f'asr1_{o}'] - r[f'asr0_{o}']
                ch[o] = asr(end, geos, o, True) - asr('0', geos, o, True)
                r[f'chg_{o}_lo'], r[f'chg_{o}_hi'] = ci(ch[o])
                r[f'pct_{o}'] = 100 * (r[f'asr1_{o}'] / r[f'asr0_{o}'] - 1)
                pc = 100 * ((asr(end, geos, o, True)) / asr('0', geos, o, True) - 1)
                r[f'pct_{o}_lo'], r[f'pct_{o}_hi'] = ci(pc)
            diff = ch['COMP'] - ch['MAL']
            assert np.allclose(diff, ch['BU'])
            r['paired_diff'] = r['chg_COMP'] - r['chg_MAL']
            r['paired_diff_lo'], r['paired_diff_hi'] = ci(diff)
            r['opposite'] = bool(np.sign(r['chg_MAL']) != np.sign(r['chg_COMP']))
            r['opposite_both_excl0'] = bool(r['opposite'] and (r['pct_MAL_lo'] > 0 or r['pct_MAL_hi'] < 0)
                                            and (r['pct_COMP_lo'] > 0 or r['pct_COMP_hi'] < 0))
            rows.append(r)
    pcs = pd.DataFrame(rows)
    pcs.to_csv(TAB / 'revision_paired_contrasts.csv', index=False)

    # ---- 2. country ranks with 2017-19 as end period ---------------------------------------------------------
    rk = []
    for per in ['1', 's']:
        v = {o: pd.Series({g: float(asr(per, [g], o)) for g in REP}) for o in ['MAL', 'COMP']}
        sims = {o: np.column_stack([asr(per, [g], o, True) for g in REP]) for o in ['MAL', 'COMP']}
        rsim = {o: (-sims[o]).argsort(1).argsort(1) + 1 for o in sims}
        rm, rc = v['MAL'].rank(ascending=False, method='min'), v['COMP'].rank(ascending=False, method='min')
        rho = spearmanr(v['MAL'], v['COMP'])[0]
        for i, g in enumerate(REP):
            dsim = rsim['MAL'][:, i] - rsim['COMP'][:, i]
            lo, hi = ci(dsim)
            rk.append({'geo': g, 'period': f'{PERIODS[per][0]}-{PERIODS[per][1]}', 'asr_MAL': v['MAL'][g], 'asr_COMP': v['COMP'][g],
                       'rank_MAL': int(rm[g]), 'rank_COMP': int(rc[g]), 'rank_diff': int(rm[g] - rc[g]),
                       'rank_diff_lo': lo, 'rank_diff_hi': hi, 'spearman': rho,
                       'shift_ge5_excl0': bool(abs(rm[g] - rc[g]) >= 5 and (lo > 0 or hi < 0))})
    pd.DataFrame(rk).to_csv(TAB / 'revision_country_comparisons_2017_19.csv', index=False)

    # ---- 3. code composition ---------------------------------------------------------------------------------
    cc = []
    for name, geos in units:
        for per in ['0', '1']:
            c = asr(per, geos, 'COMP')
            cs_ = asr(per, geos, 'COMP', True)
            r = {'unit': name, 'period': f'{PERIODS[per][0]}-{PERIODS[per][1]}'}
            for o in ['BU', 'D43', 'D32']:
                r[f'share_{o}'] = 100 * asr(per, geos, o) / c
                r[f'share_{o}_lo'], r[f'share_{o}_hi'] = ci(100 * asr(per, geos, o, True) / cs_)
            n_bu = sum(cnt[(per, g, e)].sum() for g in geos for e in OUT['BU'])
            n_mal = sum(cnt[(per, g, 'MAL')].sum() for g in geos)
            r['crude_ratio_BU_MAL'] = n_bu / n_mal
            cc.append(r)
    pd.DataFrame(cc).to_csv(TAB / 'revision_code_composition.csv', index=False)

    # ---- 4. anatomically matched outcomes (four-character countries) ---------------------------------------
    per = p[p.year.isin(list(range(BASE_L[0], BASE_L[1] + 1)) + list(range(END_L[0], END_L[1] + 1))) & p.geo.isin(L)]
    c4 = [g for g in L if per[per.geo == g].groupby('year').MAL_3CHAR.sum().eq(0).all()
          and per[per.geo == g].icd_list.astype(str).eq('104').all()]
    q = p[p.geo.isin(c4)].copy()
    q['D43_012'] = q.D43_2 + q.D43_01
    q['M_C71'] = q.C71
    q['M_C71_D33_D43'] = q.C71 + q.D33_012 + q.D43_012
    q['M_C71_D43'] = q.C71 + q.D43_012
    q['M_MAL'] = q.MAL
    q['M_COMP'] = q.COMP
    mo = ['M_MAL', 'M_COMP', 'M_C71', 'M_C71_D33_D43', 'M_C71_D43']
    rng4 = np.random.default_rng(SEED + 71)
    base = ['C71', 'D33_012', 'D43_012', 'MALX', 'BUX']           # disjoint elements for the draws
    q['MALX'] = q.MAL - q.C71
    q['BUX'] = q.BU - q.D33_012 - q.D43_012
    comb = {'M_MAL': ['C71', 'MALX'], 'M_COMP': base, 'M_C71': ['C71'], 'M_C71_D33_D43': ['C71', 'D33_012', 'D43_012'],
            'M_C71_D43': ['C71', 'D43_012']}
    mrows, drows = [], []
    for name, geos in [('Four-character total', c4)] + [(g, [g]) for g in c4 if g in REP]:
        a = {}
        for pr, (y0, y1) in [('0', BASE_L), ('1', END_L)]:
            t = collapse(q[q.geo.isin(geos) & q.year.between(y0, y1)], GRID, by=(), value_cols=base + ['pop']).set_index('age').reindex(sorted(GRID))
            # residual groups can be slightly negative in single cells after the separate allocation of suppressed
            # German deaths to each group (audit/germany_allocation_reconciliation.csv); draws use max(count, 0)
            a[pr] = (t, {e: rng4.poisson(np.broadcast_to(t[e].clip(lower=0).to_numpy(), (NSIM, len(GRID)))) for e in base})
        for o in mo:
            rr = {'unit': name, 'outcome': o[2:]}
            vals = {}
            for pr in ['0', '1']:
                t, dr = a[pr]
                n = t['pop'].to_numpy()
                rr[f'deaths_{pr}'] = sum(t[e].sum() for e in comb[o]) / 3
                rr[f'asr_{pr}'] = float((sum(t[e].to_numpy() for e in comb[o]) / n * w).sum() * 1e5)
                vals[pr] = (sum(dr[e] for e in comb[o]) / n * w).sum(1) * 1e5
            rr['pct'] = 100 * (rr['asr_1'] / rr['asr_0'] - 1)
            rr['pct_lo'], rr['pct_hi'] = ci(100 * (vals['1'] / vals['0'] - 1))
            rr['chg'] = rr['asr_1'] - rr['asr_0']
            rr['chg_lo'], rr['chg_hi'] = ci(vals['1'] - vals['0'])
            mrows.append(rr)
        # Das Gupta decomposition by country (summed for the total), age-sex cells
        for g in geos:
            s0 = q[(q.geo == g) & q.year.between(*BASE_L)].groupby(['sex', 'age'])[base + ['pop']].sum() / 3
            s1 = q[(q.geo == g) & q.year.between(*END_L)].groupby(['sex', 'age'])[base + ['pop']].sum() / 3
            for o in mo:
                d0 = sum(s0[e] for e in comb[o]).to_numpy()
                d1 = sum(s1[e] for e in comb[o]).to_numpy()
                res = decompose(d0, s0['pop'].to_numpy(), d1, s1['pop'].to_numpy())
                drows.append({'unit': name, 'geo': g, 'outcome': o[2:], **res})
    pd.DataFrame(mrows).to_csv(TAB / 'revision_matched_outcomes.csv', index=False)
    dd = pd.DataFrame(drows)
    dd = dd[(dd.unit == 'Four-character total') | (dd.unit == dd.geo)]
    keep = [c for c in dd.columns if c not in ('unit', 'geo', 'outcome')]
    tot = dd[dd.unit == 'Four-character total'].groupby('outcome')[keep].sum().reset_index().assign(unit='Four-character total')
    out = pd.concat([tot, dd[dd.unit != 'Four-character total'].drop(columns='geo')], ignore_index=True)
    out['n_countries'] = len(c4)
    out.to_csv(TAB / 'revision_matched_decomposition.csv', index=False)

    pd.set_option('display.width', 250)
    print(pcs[['unit', 'end_period', 'chg_MAL', 'chg_MAL_lo', 'chg_MAL_hi', 'chg_COMP', 'paired_diff', 'paired_diff_lo',
               'paired_diff_hi', 'pct_MAL', 'pct_COMP', 'opposite_both_excl0']].round(3).to_string(index=False))
    print(pd.DataFrame(mrows).round(2).to_string(index=False))
    print(out.round(1).to_string(index=False))
    print('four-character countries:', len(c4), c4)


if __name__ == '__main__':
    main()

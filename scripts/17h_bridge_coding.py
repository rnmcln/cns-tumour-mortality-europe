"""Step 17h: bridge-coding transition tables, England and Wales (revision, deviations table, entry 28; not pre-specified).

The Office for National Statistics published two record-level dual-coding datasets in which the same death
certificates were coded with two coding systems (data/raw/ons_bridge/, see SOURCES.md):
  2012 sample: 38,718 deaths registered in 2012, ICD-10 v2010 with the NCHS software (MMDS) and ICD-10 v2013 with
               Iris (the change introduced in England and Wales in 2014);
  2017 sample: deaths registered in 2017, Iris 4.2.3 and MUSE 5.5 (the change introduced in 2020).
For each sample, the underlying cause under each system is grouped as malignant CNS (C70-C72), benign/uncertain
CNS (D32-D33, D42-D43) or other, and cross-tabulated; four-character transitions involving C71.9 and D43.2 are
listed. Comparability ratios (new/old) are given with approximate 95% CIs for paired counts: Wald interval on the
log ratio with variance (b + c) / (n_old * n_new), where b and c are the deaths leaving and entering the group.
Outputs: output/tables/bridge_coding_transitions.csv, bridge_coding_subcodes.csv, bridge_coding_ratios.csv
"""
import numpy as np
import pandas as pd

from config import RAW, OUTPUT

SRC = RAW / 'ons_bridge'
TAB = OUTPUT / 'tables'
SAMPLES = {
    '2012 NCHS to Iris': ('ons_dualcoding_2012_nchs_iris.xls', 'Data', 1, 'icd10u NCHS', 'icd10u IRIS'),
    '2017 Iris to MUSE': ('ons_dualcoding_2017_iris423_muse55.xlsx', 'Dataset 2', 0, 'U Code IRIS 4.2.3', 'Ucode MUSE5.5'),
}


def code(c):
    return str(c).strip().replace('.', '').upper() if pd.notna(c) else ''


def group(c):
    c3 = c[:3]
    if c3 in ('C70', 'C71', 'C72'):
        return 'MAL'
    if c3 in ('D32', 'D33', 'D42', 'D43'):
        return 'BU'
    return 'other'


def main():
    tr, sub, rat = [], [], []
    for name, (f, sheet, hdr, old, new) in SAMPLES.items():
        d = pd.read_excel(SRC / f, sheet_name=sheet, header=hdr, dtype=str)
        d = d[d[old].notna() | d[new].notna()]
        o, n = d[old].map(code), d[new].map(code)
        go, gn = o.map(group), n.map(group)
        t = pd.crosstab(go, gn).reindex(index=['MAL', 'BU', 'other'], columns=['MAL', 'BU', 'other'], fill_value=0)
        for a in t.index:
            for b in t.columns:
                tr.append({'sample': name, 'n_certificates': len(d), 'old': a, 'new': b, 'deaths': int(t.loc[a, b])})
        for gname in ['MAL', 'BU']:
            n_old, n_new = int((go == gname).sum()), int((gn == gname).sum())
            b_ = int(((go == gname) & (gn != gname)).sum())
            c_ = int(((go != gname) & (gn == gname)).sum())
            r = n_new / n_old
            se = np.sqrt((b_ + c_) / (n_old * n_new)) if b_ + c_ else 0.0
            rat.append({'sample': name, 'group': gname, 'deaths_old': n_old, 'deaths_new': n_new, 'left': b_, 'entered': c_,
                        'ratio': r, 'lo': r * np.exp(-1.96 * se), 'hi': r * np.exp(1.96 * se)})
        m = (go != 'other') | (gn != 'other')
        x = pd.crosstab(o[m], n[m])
        for a in x.index:
            for b in x.columns:
                if x.loc[a, b] and (a != b):
                    sub.append({'sample': name, 'old': a, 'new': b, 'deaths': int(x.loc[a, b])})
        for c4 in ['C719', 'D432']:
            sub.append({'sample': name, 'old': c4, 'new': '(any)', 'deaths': int((o == c4).sum())})
            sub.append({'sample': name, 'old': '(any)', 'new': c4, 'deaths': int((n == c4).sum())})
    pd.DataFrame(tr).to_csv(TAB / 'bridge_coding_transitions.csv', index=False)
    pd.DataFrame(sub).to_csv(TAB / 'bridge_coding_subcodes.csv', index=False)
    pd.DataFrame(rat).to_csv(TAB / 'bridge_coding_ratios.csv', index=False)
    pd.set_option('display.width', 200)
    print(pd.DataFrame(tr).pivot_table(index=['sample', 'old'], columns='new', values='deaths'))
    print(pd.DataFrame(rat).round(3).to_string(index=False))
    print(pd.DataFrame(sub).to_string(index=False))


if __name__ == '__main__':
    main()

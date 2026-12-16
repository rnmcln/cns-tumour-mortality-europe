"""Step 2d: ONS data added in the revision (deviations table, entries 27, 28 and 29; needs internet access).

1. Deaths of residents of England by underlying cause (ICD-10 C70-C72, D32-D33, D42-D43 at three characters and
   C71.9, D43.0-D43.2, D33.0-D33.2 at four characters), sex and age, registration years 2013 onwards
   (dataset NM_161_1, 'mortsa'). Used to compare deaths and registrations for the same geography (England).
2. Official mid-year population estimates for the United Kingdom by sex and single year of age (NM_2002_1),
   2001 onwards. Used to replace the interpolated UK denominators for 2018, 2021 and 2022.
3. ONS record-level dual-coding datasets (England and Wales): deaths registered in 2012 coded with the NCHS
   software and with Iris, and deaths registered in 2017 coded with Iris 4.2.3 and MUSE 5.5.
Only the Python standard library is used. Outputs: data/raw/ons_nomis/*.csv, data/raw/ons_bridge/*.xls[x], each
folder with SHA256SUMS.txt.
"""
import csv
import datetime
import hashlib
import io
import time
import urllib.parse
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / 'data' / 'raw' / 'ons_nomis'
BRIDGE = Path(__file__).resolve().parents[1] / 'data' / 'raw' / 'ons_bridge'
ONS = 'https://www.ons.gov.uk/file?uri=/peoplepopulationandcommunity/birthsdeathsandmarriages/deaths/datasets/'
BRIDGE_FILES = {
    'ons_dualcoding_2012_nchs_iris.xls': 'datasetofdualcodeddataicd10nchsandiris/current/reftab2_tcm77-373594.xls',
    'ons_dualcoding_2017_iris423_muse55.xlsx':
        'allcausesofdeathrecordedonthedeathcertificatecodediniris423andmuse55/2019/dataset2.xlsx'}
API = 'https://www.nomisweb.co.uk/api/v01/dataset/'
ENGLAND, UK = '2092957699', '2092957697'
CAUSES = {'C70': 10370, 'C71': 10371, 'C72': 10372, 'D32': 10432, 'D33': 10433, 'D42': 10442, 'D43': 10443,
          'C71.9': 103719, 'D43.0': 104430, 'D43.1': 104431, 'D43.2': 104432,
          'D33.0': 104330, 'D33.1': 104331, 'D33.2': 104332}


def get(dataset, params):
    q = urllib.parse.urlencode(params)
    url = f'{API}{dataset}.data.csv?{q}'
    rows, offset = [], 0
    while True:
        with urllib.request.urlopen(f'{url}&recordoffset={offset}', timeout=120) as r:
            chunk = list(csv.DictReader(io.StringIO(r.read().decode('utf-8'))))
        rows += chunk
        if len(chunk) < 25000:
            return rows
        offset += 25000
        time.sleep(1)


def write(name, rows, fields):
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / name, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def sums(folder):
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC')
    (folder / 'ACCESSED.txt').write_text(f'downloaded {stamp} by scripts/02d_fetch_ons.py\n')
    with open(folder / 'SHA256SUMS.txt', 'w') as f:
        for p in sorted(x for x in folder.iterdir() if x.name != 'SHA256SUMS.txt' and x.suffix in ('.csv', '.xls', '.xlsx')):
            f.write(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n')


def bridge():
    BRIDGE.mkdir(parents=True, exist_ok=True)
    for name, path in BRIDGE_FILES.items():
        req = urllib.request.Request(ONS + path, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=300) as r:
            (BRIDGE / name).write_bytes(r.read())
    sums(BRIDGE)


def main():
    deaths = get('NM_161_1', {'geography': ENGLAND, 'cause_of_death': ','.join(str(v) for v in CAUSES.values()),
                              'gender': '1,2', 'age': ','.join(str(a) for a in range(1, 21)), 'measure': '1',
                              'measures': '20100', 'date': ','.join(str(y) for y in range(2013, 2024)),
                              'select': 'date,geography_name,cause_of_death_name,gender,age,age_name,obs_value'})
    write('mortsa_england_cns.csv', deaths,
          ['DATE', 'GEOGRAPHY_NAME', 'CAUSE_OF_DEATH_NAME', 'GENDER', 'AGE', 'AGE_NAME', 'OBS_VALUE'])
    pop = get('NM_2002_1', {'geography': UK, 'gender': '1,2', 'c_age': ','.join(str(a) for a in range(101, 192)),
                            'measures': '20100', 'date': ','.join(str(y) for y in range(2001, 2024)),
                            'select': 'date,geography_name,gender,c_age,c_age_name,obs_value'})
    write('mye_uk_single_age.csv', pop, ['DATE', 'GEOGRAPHY_NAME', 'GENDER', 'C_AGE', 'C_AGE_NAME', 'OBS_VALUE'])
    sums(OUT)
    bridge()
    print('deaths rows', len(deaths), '| population rows', len(pop))


if __name__ == '__main__':
    main()

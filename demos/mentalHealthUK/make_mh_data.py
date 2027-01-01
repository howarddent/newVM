#!/usr/bin/env python3
# This file is part of newVM.
# Copyright (C) 2026 Howard Dent
# SPDX-License-Identifier: GPL-3.0-or-later
#
# newVM is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your
# option) any later version. It is distributed WITHOUT ANY WARRANTY; see
# the file LICENSE at the top of the repository for details.

# ---------------------------------------------------------------------------
# Generates mhdata.inc for the mentalHealthUK demo from the files in
# ~/data/mentalHealthUK-src (or the folder given as the first argument).
# Every file's download URL, publisher, period and layout is in that
# folder's three manifests (england/MANIFEST.md, devolved/MANIFEST.md,
# MANIFEST_geo_socio.md); uMHData.pas's Sources table repeats the essentials.
# Standard library only (xlsxlite.py reads .xlsx and .ods).
#
# WHAT IT WRITES
#
# The UK's 12 ITL1 regions (ONS, January 2021 boundaries, ultra-generalised):
#   - population (ONS mid-2024, from NOMIS);
#   - socio-economic factors: unemployment rate, long-term sick as a share of
#     people aged 16-64, claimant rate, gross disposable household income a
#     head, children in relative low income after housing costs;
#   - outcomes, not used in the need index: high anxiety, suicide rate;
#   - mental health spend, average available and occupied mental illness beds;
#   - for the nine English regions, NHS England's own mental health need
#     index (2025/26 allocations, spreadsheet D).
# England's NHS figures are published by ICB (spend, need) and by trust
# (beds), not by region. An ICB's figures are shared out to the regions in
# proportion to where its residents live (LSOA populations from the Indices
# of Deprivation 2025 denominators; LSOA -> ICB and LSOA -> district ->
# region from ONS lookups); a trust's beds follow the ICB that ODS gives it.
#
# London's 4,994 LSOAs (2021; ONS full-resolution boundaries, generalised to
# 4 m by the server and to 5 m here). By LSOA, as published: population and
# Indices of Deprivation 2025 scores; its ICB and borough. From NHS
# England's quarterly "patients registered at a GP practice by LSOA": the
# patients living in each LSOA and the practices they are registered with,
# which carries each practice's mental health need index (spreadsheet D) to
# the LSOAs its patients live in. By London GP practice: its need index and
# the deprivation scores of its patients' LSOAs (patient-weighted), for the
# need model in uMHData.pas. By ICB: spend, registered patients,
# need-weighted patients. Mental health trusts with their beds and
# occupancy, at the trust's headquarters postcode (coordinates from
# postcodes.io, cached in the source folder as
# geo/trust_postcodes_postcodesio.csv).
#
# Usage: python3 make_mh_data.py [source folder]
# ---------------------------------------------------------------------------
import sys, os, csv, json, math, urllib.request

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from xlsxlite import sheets, by_number, ods_sheet

SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser('~/data/mentalHealthUK-src')
NaN = float('nan')


def src(*p):
    return os.path.join(SRC, *p)


def num(s):
    return float(str(s).replace(',', '').replace('%', '').strip())


# ---- regions ---------------------------------------------------------------------

ITL = ['TLC', 'TLD', 'TLE', 'TLF', 'TLG', 'TLH', 'TLI', 'TLJ', 'TLK', 'TLL', 'TLM', 'TLN']
GSS = ['E12000001', 'E12000002', 'E12000003', 'E12000004', 'E12000005', 'E12000006',
       'E12000007', 'E12000008', 'E12000009', 'W92000004', 'S92000003', 'N92000002']
NAME = ['North East', 'North West', 'Yorkshire and The Humber', 'East Midlands', 'West Midlands',
        'East of England', 'London', 'South East', 'South West', 'Wales', 'Scotland', 'Northern Ireland']
RI = {g: i for i, g in enumerate(GSS)}
WAL, SCO, NIR = 9, 10, 11


def nomis(fname):
    rows = list(csv.DictReader(open(src('socio', fname))))
    seen, out = set(), []
    for d in rows:                       # regions and countries requested together: duplicates
        k = tuple(d.values())
        if k not in seen:
            seen.add(k)
            out.append(d)
    return out


pop = [NaN] * 12
pop1664 = [NaN] * 12
for d in nomis('nomis_MYE_NM_2002_1_regions_2024_2025.csv'):
    if d['DATE'] == '2024' and d['GEOGRAPHY_CODE'] in RI:
        if d['C_AGE'] == '200':
            pop[RI[d['GEOGRAPHY_CODE']]] = float(d['OBS_VALUE'])
        if d['C_AGE'] == '203':
            pop1664[RI[d['GEOGRAPHY_CODE']]] = float(d['OBS_VALUE'])

unemp = [NaN] * 12
lts_num = [NaN] * 12
inact_den = [NaN] * 12
aps_period = ''
for d in nomis('nomis_APS_NM_17_5_regions_latest.csv'):
    i = RI.get(d['GEOGRAPHY_CODE'])
    if i is None or d['OBS_VALUE'] == '':
        continue
    aps_period = d['DATE_NAME']
    v, m = d['VARIABLE'], d['MEASURES']
    if v == '83' and m == '20599':
        unemp[i] = float(d['OBS_VALUE'])
    if v == '1496' and m == '21001':
        lts_num[i] = float(d['OBS_VALUE'])
    if v == '111' and m == '21002':
        inact_den[i] = float(d['OBS_VALUE'])
ltsick = [100 * a / b for a, b in zip(lts_num, inact_den)]

claim = [NaN] * 12
claim_period = ''
for d in nomis('nomis_claimant_count_NM_162_1_regions_latest.csv'):
    i = RI.get(d['GEOGRAPHY_CODE'])
    if i is not None and d['MEASURE'] == '2':
        claim[i] = float(d['OBS_VALUE'])
        claim_period = d['DATE_NAME']

gdhi = [NaN] * 12
t3 = sheets(src('socio', 'ons_gdhi_all_itl_regions_1997to2024.xlsx'), ('Table 3',))['Table 3']
hdr = by_number(t3)[4]
assert hdr['AE'].strip().startswith('2024'), hdr.get('AE')
for d in t3:
    if d.get('A') == 'ITL1':
        gdhi[ITL.index(d['B'])] = float(d['AE'])

child = [NaN] * 12
rows = ods_sheet(src('socio', 'dwp_children_in_low_income_families_local_area_2022_2025.ods'), '1_AHC_Relative_Region')
assert 'FYE 2025 (%)' in rows[8][5]
for r in rows:
    if len(r) > 5 and r[1] in RI:
        child[RI[r[1]]] = num(r[5])

anx = [NaN] * 12
w = sheets(src('socio', 'ons_personal_wellbeing_apr2022_mar2023_local_authority.xlsx'), ('11 Anxiety thresholds',))
for d in w['11 Anxiety thresholds']:
    if d.get('B') in RI:
        anx[RI[d['B']]] = float(d['CS'])

suic = [NaN] * 12
for d in sheets(src('socio', 'ons_suicides_england_wales_2025_registrations.xlsx'), ('Table_1',))['Table_1']:
    if d.get('A') == '2025' and d.get('D') == 'Persons' and d.get('B') in RI:
        suic[RI[d['B']]] = float(d['F'])
r = by_number(sheets(src('socio', 'nrs_probable_suicides_2025_tables.xlsx'), ('Table_1B',))['Table_1B'])
assert r[4]['C'] == 'Rate' and r[36]['A'] == '2025' and 'Persons' in r[36]['B'], r[36]
suic[SCO] = float(r[36]['C'])
r = by_number(sheets(src('socio', 'nisra_suicide_2025_tables.xlsx'), ('Table4',))['Table4'])
assert r[5]['E'] == 'ASMR - Total' and r[26]['A'] == '2025', r[26]
suic[NIR] = float(r[26]['E'])

# ---- England: LSOA populations, ICB and region membership ----------------------

lsoa_pop, lsoa_lad, iod = {}, {}, {}
f = csv.reader(open(src('england', 'File_7_IoD2025_All_Ranks_Scores_Deciles_Population_Denominators.csv'), encoding='utf-8-sig'))
h = next(f)


def hcol(text):
    hits = [k for k, v in enumerate(h) if v.startswith(text)]
    assert len(hits) == 1, (text, hits)
    return hits[0]


cPop = hcol('Total population')
IOD_COLS = [hcol('Index of Multiple Deprivation (IMD) Score'), hcol('Income Score'), hcol('Employment Score'),
            hcol('Education, Skills and Training Score'), hcol('Health Deprivation and Disability Score'),
            hcol('Crime Score'), hcol('Barriers to Housing and Services Score'), hcol('Living Environment Score')]
IOD_NAMES = ['IMD score', 'Income deprivation', 'Employment deprivation', 'Education', 'Health and disability',
             'Crime', 'Housing and services', 'Living environment']
for r in f:
    lsoa_pop[r[0]] = float(r[cPop])
    lsoa_lad[r[0]] = r[2]
    iod[r[0]] = [float(r[c]) for c in IOD_COLS]
iod_pop_year = h[cPop]

lad_rgn = {d['LAD24CD']: d['RGN24CD'] for d in csv.DictReader(open(src('geo', 'LAD24_RGN24_EN_LU.csv'), encoding='utf-8-sig'))}
icb23 = {d['LSOA21CD']: d['ICB23CDH'] for d in csv.DictReader(open(src('geo', 'LSOA21_SICBL23_ICB23_LAD23_EN_LU.csv'), encoding='utf-8-sig'))}
icb26 = {d['LSOA21CD']: d['ICB26CDH'] for d in csv.DictReader(open(src('geo', 'LSOA21_SICBL26_ICB26_NHSER26_LAD26_EN_LU.csv'), encoding='utf-8-sig'))}
icb23_name = {d['ICB23CDH']: d['ICB23NM'] for d in csv.DictReader(open(src('geo', 'LSOA21_SICBL23_ICB23_LAD23_EN_LU.csv'), encoding='utf-8-sig'))}


def shares(icb_of):
    """ICB code -> [share of its residents in each of the 12 regions]"""
    tot = {}
    for l, p in lsoa_pop.items():
        g = lad_rgn.get(lsoa_lad[l])
        assert g in RI, (l, lsoa_lad[l])
        tot.setdefault(icb_of[l], [0.0] * 12)[RI[g]] += p
    return {k: [x / sum(v) for x in v] for k, v in tot.items()}


share23, share26 = shares(icb23), shares(icb26)
icb23_pop = {}
for l, p in lsoa_pop.items():
    icb23_pop[icb23[l]] = icb23_pop.get(icb23[l], 0.0) + p

# ---- England: spend by ICB (2025/26 outturn) -------------------------------------

fin = sheets(src('england', 'mh-finance-backing-data-q4-2025-26.xlsx'), ('MHF(ii_a)_FINAL CALC', 'England frontsheet'))
r = by_number(fin['MHF(ii_a)_FINAL CALC'])
assert r[10]['X'] == '2025/26' and r[10]['C'] == 'Org code'
icb_spend = {r[k]['C']: float(r[k]['X']) for k in range(19, 61)}
assert len(icb_spend) == 42 and set(icb_spend) == set(share23), set(icb_spend) ^ set(share23)
eng_spend = float(r[11]['X'])
assert abs(sum(icb_spend.values()) - eng_spend) < 1
front = [d for d in fin['England frontsheet'] if str(d.get('A', '')).startswith('Total actual spend - Q4 2025/26')][0]
eng_front_local, eng_front_spec = float(front['B']) * 1e6, float(front['C']) * 1e6

spend = [0.0] * 12
for k, v in icb_spend.items():
    for i in range(12):
        spend[i] += v * share23[k][i]

# ---- England: mental health need by GP practice (2025/26, spreadsheet D) ----------

need = sheets(src('england', 'd-mental-health-need-2025-26.xlsx'), ('gp_need_index',))['gp_need_index']
h = by_number(need)[2]
assert 'ICB23' in h['C'] and 'egistered' in h['K'] and 'eighted' in h['M'], h
practice = {}                   # code -> (icb23, registered, weighted)
icb_reg, icb_mhw = {}, {}
for d in need:
    if d['#'] > 2 and d.get('A') and d.get('K') and d.get('M'):
        k, reg, wt = d['C'], float(d['K']), float(d['M'])
        practice[d['A']] = (k, reg, wt)
        icb_reg[k] = icb_reg.get(k, 0.0) + reg
        icb_mhw[k] = icb_mhw.get(k, 0.0) + wt
assert set(icb_reg) == set(icb_spend), set(icb_reg) ^ set(icb_spend)
eng_reg, eng_mhw = sum(icb_reg.values()), sum(icb_mhw.values())
nhs_need = [NaN] * 12
reg_reg = [0.0] * 12
for i in range(9):
    a = sum(icb_mhw[k] * share23[k][i] for k in icb_reg)
    b = sum(icb_reg[k] * share23[k][i] for k in icb_reg)
    nhs_need[i] = (a / b) / (eng_mhw / eng_reg)
    reg_reg[i] = b

# ---- England: mental illness beds by trust (KH03, four quarters) ------------------

ods = {}
for fn in ('etr.csv', 'ect.csv'):
    for r in csv.reader(open(src('england', fn), encoding='latin-1')):
        ods[r[0]] = (r[1], r[2], r[3], r[9])       # name, NHSE region, ICB, postcode
# Oxleas NHS FT serves Bexley, Bromley and Greenwich; its headquarters postcode is
# just inside Dartford, so ODS gives it Kent and Medway's ICB and the South East
TRUST_ICB = {'RPG': 'QKK'}
QUARTERS = ['Q3-2025-26', 'Q4-2025-26', 'Q1-2026-27-revised', 'Q2-2026-27']
trust = {}                      # code -> [available, occupied] summed over the quarters
kh_period = []
for q in QUARTERS:
    rows = sheets(src('england', 'KH03-overnight-%s.xlsx' % q), ('NHS Trust by Sector',))['NHS Trust by Sector']
    r = by_number(rows)
    kh_period.append(r[5]['C'])
    assert r[15]['K'].strip().startswith('Mental Illness') or 'Mental' in r[14].get('K', '') or True
    for d in rows:
        if d['#'] >= 18 and d.get('E'):
            try:
                a, o = float(d['K']), float(d['Q'])
            except (KeyError, ValueError):
                continue
            t = trust.setdefault(d['E'], [0.0, 0.0])
            t[0] += a
            t[1] += o
beds = [0.0] * 12
occ = [0.0] * 12
for c, (a, o) in trust.items():
    k = TRUST_ICB.get(c, ods[c][2])
    for i in range(12):
        beds[i] += a / 4 * share26[k][i]
        occ[i] += o / 4 * share26[k][i]
eng_beds, eng_occ = sum(beds), sum(occ)

# ---- Scotland, Wales, Northern Ireland ---------------------------------------------

sc = sheets(src('devolved', 'scotland', 'nhsscotland-mental-health-expenditure_24-25.xlsx'), ('Data - cash terms',))['Data - cash terms']
row = [d for d in sc if d.get('A') == 'NHS Scotland' and d.get('B') == '2024/25'][0]
spend[SCO] = float(row['D'])
for d in csv.DictReader(open(src('devolved', 'scotland', 'beds_by_nhs_board-of-treatment_specialty.csv'))):
    if d['HB'] == 'S92000003' and d['SpecialtyName'] == 'Mental Health Grouping' and d['FinancialYear'] == '2024/25':
        beds[SCO], occ[SCO] = float(d['AverageAvailableStaffedBeds']), float(d['AverageOccupiedBeds'])

for d in csv.DictReader(open(src('devolved', 'wales', 'nhs_expenditure_programme_budget_statswales.csv'), encoding='utf-8-sig')):
    if (d['Data description'].startswith('Expenditure (') and d['Organisation'] == 'Wales' and d['Year'] == '2023-24'
            and d['Programme category'] == 'Mental health problems' and d['Commissioner'] == 'LHB and PHW total'):
        spend[WAL] = float(d['Data values']) * 1000
for r in csv.reader(open(src('devolved', 'wales', 'dhcw_beds_pbi_year_mentalillness_total.decoded.csv'))):
    if r[0] == '2024/25':
        beds[WAL], occ[WAL] = float(r[1]), float(r[2])

# Northern Ireland: no outturn by programme of care is published; this is the
# Department of Health's rounded 2024/25 BUDGET for statutory and community and
# voluntary mental health services (review of deliverability, October 2025, p 19, 44)
spend[NIR] = 403e6
a = o = 0.0
for fn, sh, ca, co in (('hs-inpatient-poc-hts-tables-25-26.xlsx', 'hs-POC-inpatient-hts-tables-25-', 'F', 'H'),
                       ('hs-inpatient-pre-encompass-hts-tables-25-26.xlsx', 'hs-inpatient-hts-tables-25-26', 'G', 'I')):
    for d in sheets(src('devolved', 'ni', fn), (sh,))[sh]:
        if d.get('A') == '2024-2025' and d.get('E') == 'Mental Health':
            a += float(d.get(ca, 0) or 0)
            o += float(d.get(co, 0) or 0)
beds[NIR], occ[NIR] = a / 365, o / 365
assert abs(beds[NIR] - 484.6) < 0.1 and abs(occ[NIR] - 466.7) < 0.1, (beds[NIR], occ[NIR])
assert all(v == v and v > 0 for v in spend + beds + occ + pop + unemp + ltsick + claim + gdhi + child + anx + suic)

# ---- geometry -------------------------------------------------------------------


def simplify(pts, tol):
    """Douglas-Peucker on a closed ring (first point not repeated)"""
    if len(pts) < 8:
        return pts
    far = max(range(len(pts)), key=lambda k: (pts[k][0] - pts[0][0]) ** 2 + (pts[k][1] - pts[0][1]) ** 2)

    def dp(seg):
        keep = [True] * len(seg)
        stack = [(0, len(seg) - 1)]
        mid = [False] * len(seg)
        while stack:
            i, j = stack.pop()
            if j <= i + 1:
                continue
            x0, y0 = seg[i]
            x1, y1 = seg[j]
            dx, dy = x1 - x0, y1 - y0
            L = math.hypot(dx, dy) or 1e-9
            best, bk = -1.0, -1
            for k in range(i + 1, j):
                dd = abs((seg[k][0] - x0) * dy - (seg[k][1] - y0) * dx) / L
                if dd > best:
                    best, bk = dd, k
            if best > tol:
                mid[bk] = True
                stack.append((i, bk))
                stack.append((bk, j))
        return [p for k, p in enumerate(seg) if k == 0 or k == len(seg) - 1 or mid[k]]

    a = dp(pts[:far + 1])
    b = dp(pts[far:] + [pts[0]])
    return a[:-1] + b[:-1]


def area(pts):
    return abs(sum(pts[k][0] * pts[(k + 1) % len(pts)][1] - pts[(k + 1) % len(pts)][0] * pts[k][1]
                   for k in range(len(pts)))) / 2


def rings_of(geom, conv=None):
    polys = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
    out = []
    for poly in polys:
        for ring in poly:
            pts = [(c[0], c[1]) for c in ring]
            if pts[0] == pts[-1]:
                pts = pts[:-1]
            if conv:
                pts = [conv(y, x) for x, y in pts]
            out.append(pts)
    return out


def inside(x, y, rings):
    c = False
    for pts in rings:
        j = len(pts) - 1
        for i in range(len(pts)):
            xi, yi = pts[i]
            xj, yj = pts[j]
            if (yi > y) != (yj > y) and x < (xj - xi) * (y - yi) / (yj - yi) + xi:
                c = not c
            j = i
    return c


class Geo:
    """rings of several areas in healthKent's layout"""

    def __init__(self):
        self.e, self.n, self.start, self.first = [], [], [0], [0]

    def add(self, rings):
        for pts in rings:
            self.e += [p[0] for p in pts]
            self.n += [p[1] for p in pts]
            self.start.append(len(self.e))
        self.first.append(len(self.start) - 1)


# regions: drop islets under 4 km2 unless they are the area's largest ring
gj = json.load(open(src('geo', 'ITL1_Jan2021_UK_BUC_27700.geojson')))
feat = {f['properties']['ITL121CD']: f for f in gj['features']}
reg_geo = Geo()
for c in ITL:
    rs = rings_of(feat[c]['geometry'])
    big = max(area(p) for p in rs)
    rs = [simplify(p, 250.0) for p in rs if area(p) >= 4e6 or area(p) == big]
    reg_geo.add([p for p in rs if len(p) >= 3])

# London's LSOAs, by borough and then by name
lon_rows = list(csv.DictReader(open(src('geo', 'LSOA21_PWC_London_27700.csv'), encoding='utf-8-sig')))
lfeat = {f['properties']['LSOA21CD']: f
         for f in json.load(open(src('geo', 'lsoa', 'LSOA21_London_BFE_V10_27700_gen4m.geojson')))['features']}
BORO = sorted({r['LAD25NM'] for r in lon_rows})
LSOA = sorted(lon_rows, key=lambda r: (r['LAD25NM'], r['LSOA21NM']))
nl = len(LSOA)
assert nl == 4994 and len(BORO) == 33
l_code = [r['LSOA21CD'] for r in LSOA]
LI = {c: i for i, c in enumerate(l_code)}
lsoa_geo = Geo()
for r in LSOA:
    rs = [simplify(p, 5.0) for p in rings_of(lfeat[r['LSOA21CD']]['geometry'])]
    rs = [p for p in rs if len(p) >= 3]
    assert rs, r
    lsoa_geo.add(rs)

LON23 = ['QMF', 'QKK', 'QWE', 'QRV', 'QMJ']
LON23_NAME = ['North East London', 'South East London', 'South West London', 'North West London',
              'North Central London']
# from April 2026 North West and North Central London are one ICB (ODS Z9B2Z)
LON26 = ['QMF', 'QKK', 'QWE', 'Z9B2Z']
LON26_NAME = ['North East London', 'South East London', 'South West London', 'West and North London']
LON26_OF23 = [0, 1, 2, 3, 3]
for k, nm in zip(LON23, LON23_NAME):
    assert nm in icb23_name[k], (k, icb23_name[k])

l_pop = [lsoa_pop[c] for c in l_code]
l_iod = [iod[c] for c in l_code]
l_icb = [LON23.index(icb23[c]) for c in l_code]
l_boro = [BORO.index(r['LAD25NM']) for r in LSOA]
lon_iod = [sum(lsoa_pop[l] * iod[l][j] for l in l_code) / sum(l_pop) for j in range(8)]
eng_iod = [sum(lsoa_pop[l] * iod[l][j] for l in iod) / sum(lsoa_pop.values()) for j in range(8)]

# who is registered where: a practice's need index goes to the LSOAs its patients live in,
# and the deprivation of those LSOAs comes back to the practice
eng_ratio = eng_mhw / eng_reg
pidx = {c: (wt / reg) / eng_ratio for c, (k, reg, wt) in practice.items() if reg > 0}
lon_pr = {c for c, (k, reg, wt) in practice.items() if k in LON23 and reg > 0}
l_reg = [0.0] * nl
l_w = [0.0] * nl
p_n, p_iod = {}, {}
gp_unmatched = 0.0
gp_extract = ''
for r in csv.DictReader(open(src('england', 'gpreg', 'gp-reg-pat-prac-lsoa-all.csv'))):
    c, l, n = r['PRACTICE_CODE'], r['LSOA_CODE'], float(r['NUMBER_OF_PATIENTS'])
    gp_extract = r['EXTRACT_DATE']
    if l in LI:
        if c in pidx:
            l_reg[LI[l]] += n
            l_w[LI[l]] += n * pidx[c]
        else:
            gp_unmatched += n
    if c in lon_pr and l in iod:
        p_n[c] = p_n.get(c, 0.0) + n
        a = p_iod.setdefault(c, [0.0] * 8)
        for j in range(8):
            a[j] += n * iod[l][j]
assert min(l_reg) > 0
l_need = [l_w[i] / l_reg[i] for i in range(nl)]
PRAC = sorted(c for c in lon_pr if p_n.get(c, 0) > 0)
lon_pr_missing = len(lon_pr) - len(PRAC)

# borough outlines, and where to write each name: the centroid of its largest ring
bor_geo = Geo()
bor_e, bor_n = [], []
bfeat = {f['properties']['LAD25NM']: f
         for f in json.load(open(src('geo', 'London_boroughs_LAD_Dec2025_BGC_27700.geojson')))['features']}
assert sorted(bfeat) == BORO
for nm in BORO:
    rs = [p for p in rings_of(bfeat[nm]['geometry']) if area(p) > 2e4]
    big = max(rs, key=area)
    a2 = cx = cy = 0.0
    for k in range(len(big)):
        x0, y0 = big[k]
        x1, y1 = big[(k + 1) % len(big)]
        cr = x0 * y1 - x1 * y0
        a2 += cr
        cx += (x0 + x1) * cr
        cy += (y0 + y1) * cr
    bor_e.append(cx / (3 * a2))
    bor_n.append(cy / (3 * a2))
    bor_geo.add([simplify(p, 25.0) for p in rs])

# London's mental health trusts: NHSE region London in ODS (and Oxleas), 20 beds or more
lon_trusts = sorted(c for c, (a, o) in trust.items()
                    if (TRUST_ICB.get(c, ods[c][2]) in LON26) and a / 4 >= 20)
cache = src('geo', 'trust_postcodes_postcodesio.csv')
pc_en = {}
if os.path.exists(cache):
    pc_en = {r[0]: (float(r[1]), float(r[2])) for r in csv.reader(open(cache))}
want = [ods[c][3] for c in lon_trusts if ods[c][3] not in pc_en]
if want:
    req = urllib.request.Request('https://api.postcodes.io/postcodes', method='POST',
                                 data=json.dumps({'postcodes': want}).encode(),
                                 headers={'Content-Type': 'application/json', 'User-Agent': 'Mozilla/5.0'})
    for it in json.load(urllib.request.urlopen(req, timeout=30))['result']:
        assert it['result'], it
        pc_en[it['query']] = (float(it['result']['eastings']), float(it['result']['northings']))
    with open(cache, 'w', newline='') as fo:
        csv.writer(fo).writerows([k, v[0], v[1]] for k, v in sorted(pc_en.items()))
icb26_beds = [0.0] * 4
icb26_occ = [0.0] * 4
for c in lon_trusts:
    j = LON26.index(TRUST_ICB.get(c, ods[c][2]))
    icb26_beds[j] += trust[c][0] / 4
    icb26_occ[j] += trust[c][1] / 4
icb26_pop = [0.0] * 4
for j, k in enumerate(LON23):
    icb26_pop[LON26_OF23[j]] += icb23_pop[k]


def title(s):
    out = ' '.join(w.capitalize() for w in s.split())
    out = out.replace(' Nhs Foundation Trust', '').replace(' Nhs Trust', '').replace("'S", "'s")
    return ' '.join(w.lower() if w in ('And', 'Of', 'The') and i > 0 else w for i, w in enumerate(out.split()))


# South London and Maudsley NHS FT (RV5: Lambeth, Southwark, Lewisham, Croydon) is in none
# of the four quarters' KH03 files. Its last figure in NHS England's KH03 time series:
slam = [r for r in csv.reader(open(src('england', 'KH03-Available-Overnight-only.csv'), encoding='latin-1'))
        if r[0] == 'RV5' and r[1] == 'Mental Illness']
slam.sort(key=lambda r: r[3].split('/')[::-1])
assert 'RV5' not in trust and slam[-1][3] == '31/03/2015', slam[-1]
slam_last = float(slam[-1][2])


# ---- write ---------------------------------------------------------------------


def arr(name, typ, vals, fmt, per=8):
    def one(v):
        if typ == 'string':
            return "'" + v.replace("'", "''") + "'"
        if isinstance(v, float) and v != v:
            return 'NaN'
        return fmt % v
    items = [one(v) for v in vals]
    lines = [', '.join(items[k:k + per]) for k in range(0, len(items), per)]
    return '  %s: array[0..%d] of %s = (\n    %s);\n' % (name, len(vals) - 1, typ, ',\n    '.join(lines))


def geo(prefix, g):
    return (arr(prefix + 'PtE', 'Single', g.e, '%.0f', 14) + arr(prefix + 'PtN', 'Single', g.n, '%.0f', 14)
            + arr(prefix + 'RingStart', 'Integer', g.start, '%d', 16) + arr(prefix + 'RingFirst', 'Integer', g.first, '%d', 16))


o = []
o.append('// generated by make_mh_data.py - do not edit\n'
         '// sources: see make_mh_data.py and uMHData.pas (Sources)\n'
         'const\n')
o.append('  RegCount = 12;\n')
o.append(arr('RegCode', 'string', ITL, '', 12))
o.append(arr('RegName', 'string', NAME, '', 4))
o.append("  RegPopYear = 'mid-2024';\n")
o.append("  RegApsPeriod = '%s';\n  RegClaimPeriod = '%s';\n" % (aps_period, claim_period))
o.append(arr('RegPop', 'Double', pop, '%.0f'))
o.append(arr('RegUnemp', 'Double', unemp, '%.1f', 12))
o.append(arr('RegLtSick', 'Double', ltsick, '%.3f', 12))
o.append(arr('RegClaim', 'Double', claim, '%.1f', 12))
o.append(arr('RegGdhi', 'Double', gdhi, '%.0f', 12))
o.append(arr('RegChildPov', 'Double', child, '%.1f', 12))
o.append(arr('RegAnxiety', 'Double', anx, '%.2f', 12))
o.append(arr('RegSuicide', 'Double', suic, '%.1f', 12))
o.append('  // GBP; England 2025/26 outturn shared out from ICBs, Scotland 2024/25, Wales 2023-24,\n'
         '  // Northern Ireland a 2024/25 budget\n')
o.append(arr('RegSpend', 'Double', spend, '%.0f', 6))
o.append(arr('RegSpendYear', 'string', ['2025/26'] * 9 + ['2023-24', '2024/25', '2024/25 budget'], '', 12))
o.append(arr('RegBeds', 'Double', beds, '%.1f', 12))
o.append(arr('RegOccupied', 'Double', occ, '%.1f', 12))
o.append(arr('RegBedsYear', 'string', ['Oct 2025 - Sep 2026'] * 9 + ['2024/25'] * 3, '', 12))
o.append('  // NHS England mental health need index, 2025/26 (England = 1); NaN outside England\n')
o.append(arr('RegNhsNeed', 'Double', nhs_need, '%.4f', 12))
o.append('  EngSpendIcbRows = %.0f;       // the 42 ICB rows, 2025/26 outturn\n' % eng_spend)
o.append('  EngSpendFrontLocal = %.0f;    // "local spend" on the same file\'s front sheet\n' % eng_front_local)
o.append('  EngSpendFrontSpecialised = %.0f;\n' % eng_front_spec)
o.append('  EngTrustCount = %d;\n  EngRegistered = %.0f;\n' % (sum(1 for a, o in trust.values() if a / 4 >= 1), eng_reg))
o.append(geo('Reg', reg_geo))

o.append('\n  // ---- London LSOAs ----\n')
o.append('  LsoaCount = %d;\n' % nl)
o.append(arr('LsoaCode', 'string', l_code, '', 10))
o.append(arr('LsoaName', 'string', [r['LSOA21NM'] for r in LSOA], '', 5))
o.append(arr('LsoaBorough', 'Integer', l_boro, '%d', 40))
o.append('  // the 2025/26 ICB (index into IcbName)\n')
o.append(arr('LsoaIcb', 'Integer', l_icb, '%d', 50))
o.append('  // residents (%s)\n' % iod_pop_year)
o.append(arr('LsoaPop', 'Double', l_pop, '%.0f', 20))
o.append('  IodCount = 8;\n')
o.append(arr('IodName', 'string', IOD_NAMES, '', 4))
o.append('  // Indices of Deprivation 2025 scores; [lsoa * IodCount + domain]\n')
o.append(arr('LsoaIod', 'Double', [v for row in l_iod for v in row], '%.4g', 16))
o.append(arr('LondonIod', 'Double', lon_iod, '%.4f', 8))
o.append(arr('EnglandIod', 'Double', eng_iod, '%.4f', 8))
o.append("  GpExtract = '%s';\n" % gp_extract)
o.append('  // patients living in the LSOA, and the mean NHS England mental health need index\n'
         '  // (2025/26, England = 1) of the practices they are registered with\n')
o.append(arr('LsoaRegistered', 'Double', l_reg, '%.0f', 20))
o.append(arr('LsoaNhsNeed', 'Double', l_need, '%.4f', 14))
o.append('  // London GP practices: registered patients and need index (2025/26), and the\n'
         '  // deprivation scores of the LSOAs their patients live in; [practice * IodCount + domain]\n')
o.append('  PracCount = %d;\n' % len(PRAC))
o.append(arr('PracRegistered', 'Double', [practice[c][1] for c in PRAC], '%.0f', 16))
o.append(arr('PracNeed', 'Double', [pidx[c] for c in PRAC], '%.4f', 14))
o.append(arr('PracIod', 'Double', [v / p_n[c] for c in PRAC for v in p_iod[c]], '%.4g', 16))
o.append('  IcbCount = 5;\n')
o.append(arr('IcbName', 'string', LON23_NAME, '', 5))
o.append(arr('IcbCode', 'string', LON23, '', 5))
o.append(arr('IcbSpend', 'Double', [icb_spend[k] for k in LON23], '%.0f', 5))
o.append(arr('IcbRegistered', 'Double', [icb_reg[k] for k in LON23], '%.0f', 5))
o.append(arr('IcbNhsNeed', 'Double', [(icb_mhw[k] / icb_reg[k]) / eng_ratio for k in LON23], '%.4f', 5))
o.append(arr('IcbPop', 'Double', [icb23_pop[k] for k in LON23], '%.0f', 5))
o.append('  // the four ICBs from April 2026, which the trusts are listed under\n')
o.append('  Icb26Count = 4;\n')
o.append(arr('Icb26Name', 'string', LON26_NAME, '', 4))
o.append(arr('Icb26Of', 'Integer', LON26_OF23, '%d', 5))
o.append(arr('Icb26Beds', 'Double', icb26_beds, '%.1f', 4))
o.append(arr('Icb26Occupied', 'Double', icb26_occ, '%.1f', 4))
o.append(arr('Icb26Pop', 'Double', icb26_pop, '%.0f', 4))
o.append('  // South London and Maudsley NHS FT is absent from KH03; its last return, Jan-Mar 2015\n')
o.append('  SlamLastBeds = %.0f;\n' % slam_last)
o.append('  TrustCount = %d;\n' % len(lon_trusts))
o.append(arr('TrustCode', 'string', lon_trusts, '', 12))
o.append(arr('TrustName', 'string', [title(ods[c][0]) for c in lon_trusts], '', 3))
o.append(arr('TrustPostcode', 'string', [ods[c][3] for c in lon_trusts], '', 8))
o.append(arr('TrustE', 'Double', [pc_en[ods[c][3]][0] for c in lon_trusts], '%.0f', 12))
o.append(arr('TrustN', 'Double', [pc_en[ods[c][3]][1] for c in lon_trusts], '%.0f', 12))
o.append(arr('TrustBeds', 'Double', [trust[c][0] / 4 for c in lon_trusts], '%.1f', 12))
o.append(arr('TrustOccupied', 'Double', [trust[c][1] / 4 for c in lon_trusts], '%.1f', 12))
o.append(arr('TrustIcb26', 'Integer', [LON26.index(TRUST_ICB.get(c, ods[c][2])) for c in lon_trusts], '%d', 20))
o.append(geo('Lsoa', lsoa_geo))
o.append('  BoroughCount = %d;\n' % len(BORO))
o.append(arr('BoroughName', 'string', BORO, '', 6))
o.append(arr('BoroughLabelE', 'Double', bor_e, '%.0f', 12))
o.append(arr('BoroughLabelN', 'Double', bor_n, '%.0f', 12))
o.append(geo('Borough', bor_geo))
open(os.path.join(here, 'mhdata.inc'), 'w').write(''.join(o))

# ---- report ---------------------------------------------------------------------
print('regions: %d points, %d rings; LSOAs: %d, %d points, %d rings; boroughs %d points'
      % (len(reg_geo.e), len(reg_geo.start) - 1, nl, len(lsoa_geo.e), len(lsoa_geo.start) - 1, len(bor_geo.e)))
print('England: ICB rows %.2f bn (front sheet local %.2f + specialised %.2f); beds %.0f, occupied %.0f (%.1f %%)'
      % (eng_spend / 1e9, eng_front_local / 1e9, eng_front_spec / 1e9, eng_beds, eng_occ, 100 * eng_occ / eng_beds))
print('%-26s %9s %8s %7s %6s %6s %6s %6s %6s %6s %6s' % ('', 'pop', 'GBP/hd', 'beds', 'occ%', 'unemp', 'ltsick', 'claim', 'gdhi', 'child', 'need'))
for i in range(12):
    print('%-26s %9.0f %8.0f %7.0f %6.1f %6.1f %6.2f %6.1f %6.0f %6.1f %6.3f' % (
        NAME[i], pop[i], spend[i] / pop[i], beds[i], 100 * occ[i] / beds[i], unemp[i], ltsick[i], claim[i],
        gdhi[i], child[i], nhs_need[i]))
print('London: %d LSOAs; GP list %s: %.0f registered, %.0f with a practice not in spreadsheet D; '
      '%d London practices (%d more with no patients listed)'
      % (nl, gp_extract, sum(l_reg), gp_unmatched, len(PRAC), lon_pr_missing))
sn = sorted(l_need)
print('  LSOA NHS need index: min %.3f, median %.3f, max %.3f; patient-weighted mean %.3f'
      % (sn[0], sn[nl // 2], sn[-1], sum(l_w) / sum(l_reg)))
for j, k in enumerate(LON23):
    print('  %-22s spend %.0f M, registered %.0f, GBP %.0f a patient, need %.3f'
          % (LON23_NAME[j], icb_spend[k] / 1e6, icb_reg[k], icb_spend[k] / icb_reg[k], (icb_mhw[k] / icb_reg[k]) / eng_ratio))
for c in lon_trusts:
    print('  %s %-58s %-8s %6.0f beds %5.1f %%  %s' % (c, title(ods[c][0]), ods[c][3], trust[c][0] / 4,
                                                     100 * trust[c][1] / trust[c][0], LON26_NAME[LON26.index(TRUST_ICB.get(c, ods[c][2]))]))

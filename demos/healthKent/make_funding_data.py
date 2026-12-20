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
# Generates fundingdata.inc for the healthKent demo: NHS England's 2025/26
# allocation formula by district - registered patients, the overall
# (core services) weighted population and the target allocation, summed
# over the GP practices of NHS Kent and Medway ICB (QKS) - for the memo's
# "NHS funding need" section.
#
# Source: NHS England, Supporting spreadsheets for 2025/26 allocations,
# "J - Overall weighted populations by ICB and GP practice 2025/26" (v1.1):
#   https://www.england.nhs.uk/publication/supporting-spreadsheets-for-2025-26-allocations/
#   https://www.england.nhs.uk/wp-content/uploads/2025/02/J--overall-weighted-populations-2025-to-2026.xlsx
# Sheets used: gp_index_2526 (GP code, ICB23, LAD21, registered population
# 2025/26, core services weighted population) and gp_calc_2526 (target
# allocation including the remoteness and PFI adjustments, GBP 000).
#
# A practice counts in the district the spreadsheet gives it (LAD21), not
# where each of its patients lives. The weighted population is normalised
# to England's registered population, so weighted / registered is the need
# index (England 1). The target allocation is for core services: hospital
# and community health services, prescribing and other primary care. GP
# contracts (primary medical care) and specialised services have their own
# formulas and are not in it.
#
# The workbook is read with the standard library only (zipfile + XML).
#
# Usage: python3 make_funding_data.py <J--overall-weighted-populations-2025-to-2026.xlsx>
# ---------------------------------------------------------------------------
import sys, os, re, zipfile
import xml.etree.ElementTree as ET

here = os.path.dirname(os.path.abspath(__file__))
ICB = 'QKS'
M = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
R = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}'
LAD = {'E07000105': 'Ashford', 'E07000106': 'Canterbury', 'E07000107': 'Dartford',
       'E07000108': 'Dover', 'E07000112': 'Folkestone and Hythe', 'E07000109': 'Gravesham',
       'E07000110': 'Maidstone', 'E06000035': 'Medway', 'E07000111': 'Sevenoaks',
       'E07000113': 'Swale', 'E07000114': 'Thanet', 'E07000115': 'Tonbridge and Malling',
       'E07000116': 'Tunbridge Wells'}


def sheets(path, wanted):
    z = zipfile.ZipFile(path)
    ss = [''.join(t.text or '' for t in si.iter(M + 't'))
          for si in ET.parse(z.open('xl/sharedStrings.xml')).getroot().findall(M + 'si')]
    rel = {r.get('Id'): r.get('Target') for r in ET.parse(z.open('xl/_rels/workbook.xml.rels')).getroot()}
    out = {}
    for s in ET.parse(z.open('xl/workbook.xml')).getroot().find(M + 'sheets'):
        if s.get('name') not in wanted:
            continue
        t = rel[s.get(R + 'id')].lstrip('/')
        rows = []
        for r in ET.parse(z.open(t if t.startswith('xl/') else 'xl/' + t)).getroot().iter(M + 'row'):
            d = {}
            for c in r.findall(M + 'c'):
                v = c.find(M + 'v')
                if v is not None:
                    d[re.match('[A-Z]+', c.get('r')).group()] = ss[int(v.text)] if c.get('t') == 's' else v.text
            rows.append(d)
        out[s.get('name')] = rows
    return out


def col(header, text):
    hits = [k for k, v in header.items() if v and v.strip().startswith(text)]
    if len(hits) != 1:
        sys.exit('column "%s": %d matches' % (text, len(hits)))
    return hits[0]


def main(path):
    wb = sheets(path, ('gp_index_2526', 'gp_calc_2526'))
    idx, calc = wb['gp_index_2526'], wb['gp_calc_2526']
    h = idx[1]
    cReg, cW = col(h, 'Registered population 2025/26'), col(h, 'Core Services weighted population')
    cIcb, cLad = col(h, 'ICB23'), col(h, 'LAD21')
    hc = calc[1]
    cT = col(hc, 'Target allocation including remoteness and PFI adjustment')
    target = {d['A']: float(d[cT]) for d in calc[2:] if d.get('A') and d.get(cT)}

    s = open(os.path.join(here, 'kentdata.inc')).read()
    m = re.search(r'DistrictName: array\[0\.\.(\d+)\] of string = \((.*?)\);', s, re.S)
    names = re.findall(r"'([^']*)'", m.group(2))
    tot = {n: [0, 0.0, 0.0, 0.0] for n in names}
    eng = [0, 0.0, 0.0, 0.0]
    for d in idx[2:]:
        if not d.get('A') or not d.get(cReg):
            continue
        v = (1, float(d[cReg]), float(d[cW]), target.get(d['A'], 0.0))
        for i in range(4):
            eng[i] += v[i]
        if d[cIcb] == ICB:
            n = LAD.get(d[cLad])
            if n is None:
                sys.exit('practice %s of %s is in %s, not a Kent and Medway district' % (d['A'], ICB, d[cLad]))
            for i in range(4):
                tot[n][i] += v[i]
    for n in names:
        t = tot[n]
        print('%-22s %3d %9.0f %9.0f %.3f %7.1f' % (n, t[0], t[1], t[2], t[2] / t[1], t[3] / 1000))
    print('England %d practices, %.0f registered, %.0f weighted, target %.1f m'
          % (eng[0], eng[1], eng[2], eng[3] / 1000))

    with open(os.path.join(here, 'fundingdata.inc'), 'w') as fh:
        fh.write('// generated by make_funding_data.py - do not edit\n')
        fh.write('// NHS England 2025/26 allocations, spreadsheet J (overall weighted populations by\n')
        fh.write('// ICB and GP practice), summed over NHS Kent and Medway ICB\'s practices by the\n')
        fh.write('// district the spreadsheet gives each practice (OGL v3)\n')
        fh.write('const\n')
        fh.write("  FundYear = '2025/26';\n")
        fh.write('  FundEnglandPractices = %d;\n' % eng[0])
        fh.write('  FundEnglandRegistered = %.0f;\n' % eng[1])
        fh.write('  FundEnglandTargetK = %.0f;      // core services target allocation, GBP 000\n' % eng[3])
        n = len(names) - 1
        fh.write('  // by district, in DistrictName order\n')
        fh.write('  FundPractices: array[0..%d] of Integer = (%s);\n' % (n, ', '.join('%d' % tot[x][0] for x in names)))
        fh.write('  FundRegistered: array[0..%d] of Double = (\n    %s);\n' % (n, ', '.join('%.1f' % tot[x][1] for x in names)))
        fh.write('  FundWeighted: array[0..%d] of Double = (\n    %s);\n' % (n, ', '.join('%.1f' % tot[x][2] for x in names)))
        fh.write('  FundTargetK: array[0..%d] of Double = (\n    %s);\n' % (n, ', '.join('%.1f' % tot[x][3] for x in names)))


if __name__ == '__main__':
    main(sys.argv[1])

# This file is part of newVM.
# Copyright (C) 2026 Howard Dent
# SPDX-License-Identifier: GPL-3.0-or-later
#
# A minimal .xlsx reader on the standard library (zipfile + XML), as in
# healthKent's make_funding_data.py: sheets(path, names) -> {name: [row]},
# each row a dict of column letters -> text. Row k of a sheet is list
# item k - 1 only when the sheet has no missing rows, so rows also carry
# their number under '#'.
import re, zipfile
import xml.etree.ElementTree as ET

M = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
R = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}'


def sheet_names(path):
    z = zipfile.ZipFile(path)
    return [s.get('name') for s in ET.parse(z.open('xl/workbook.xml')).getroot().find(M + 'sheets')]


def sheets(path, wanted):
    z = zipfile.ZipFile(path)
    ss = []
    if 'xl/sharedStrings.xml' in z.namelist():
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
            d = {'#': int(r.get('r'))}
            for c in r.findall(M + 'c'):
                v = c.find(M + 'v')
                col = re.match('[A-Z]+', c.get('r')).group()
                if v is not None:
                    d[col] = ss[int(v.text)] if c.get('t') == 's' else v.text
                elif c.get('t') == 'inlineStr':
                    d[col] = ''.join(t.text or '' for t in c.iter(M + 't'))
            rows.append(d)
        out[s.get('name')] = rows
    return out


def by_number(rows):
    return {d['#']: d for d in rows}


# ---- .ods (OpenDocument): sheets as lists of rows of cell texts ----
OT = '{urn:oasis:names:tc:opendocument:xmlns:table:1.0}'
OX = '{urn:oasis:names:tc:opendocument:xmlns:text:1.0}'


def ods_sheet(path, name, max_rows=400, max_cols=40):
    z = zipfile.ZipFile(path)
    out = []
    for tbl in ET.parse(z.open('content.xml')).getroot().iter(OT + 'table'):
        if tbl.get(OT + 'name') != name:
            continue
        for row in tbl.iter(OT + 'table-row'):
            cells = []
            for c in row.findall(OT + 'table-cell'):
                rep = int(c.get(OT + 'number-columns-repeated', '1'))
                txt = ' '.join(''.join(p.itertext()) for p in c.findall(OX + 'p'))
                cells.extend([txt] * min(rep, max_cols))
                if len(cells) >= max_cols:
                    break
            for _ in range(min(int(row.get(OT + 'number-rows-repeated', '1')), 3)):
                out.append(cells)
            if len(out) >= max_rows:
                break
    return out

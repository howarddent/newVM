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

# One weekday's bus timetable in and around Kent and Medway, as connections
# for pt_route.py.
#
# Source: DfT Bus Open Data Service, the South East region's GTFS (OGL),
#   https://data.bus-data.dft.gov.uk/timetable/download/gtfs-file/south_east/
#   -> itm_south_east_gtfs.zip (270 MB; feed of 2026-11-16, valid to 2027-10-03)
# Buses only: the feed has no National Rail.
#
# A connection is one vehicle going from one stop to the next. One is kept
# when both stops lie in the box round Kent and Medway's LSOAs (plus a margin)
# and it departs in the window. frequencies.txt (two trips in the region) is
# ignored.
#
# Usage: python3 pt_data.py <gtfs.zip> [yyyymmdd]  -> pt_connections.npz
import sys, os, io, csv, zipfile, datetime, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..'))
import make_drive_data as M

ZIP = sys.argv[1]
DATE = sys.argv[2] if len(sys.argv) > 2 else '20261124'      # a Tuesday
MARGIN = 8000                       # m round the LSOAs
T0, T1 = 6 * 3600, 14 * 3600        # connections departing in this window

z = zipfile.ZipFile(ZIP)
def rows(name):
    with z.open(name) as fh:
        yield from csv.DictReader(io.TextIOWrapper(fh, 'utf-8-sig'))

# ---- services running on DATE ---------------------------------------------------
day = datetime.datetime.strptime(DATE, '%Y%m%d').strftime('%A').lower()
active = set()
for r in rows('calendar.txt'):
    if r[day] == '1' and r['start_date'] <= DATE <= r['end_date']:
        active.add(r['service_id'])
for r in rows('calendar_dates.txt'):
    if r['date'] == DATE:
        (active.add if r['exception_type'] == '1' else active.discard)(r['service_id'])
trips = {}
for r in rows('trips.txt'):
    if r['service_id'] in active:
        trips[r['trip_id']] = len(trips)
print(DATE, day, 'services', len(active), 'trips', len(trips))

# ---- stops in the box ---------------------------------------------------------------
LE, LN = M.lsoa_labels()
E0, E1, N0, N1 = LE.min() - MARGIN, LE.max() + MARGIN, LN.min() - MARGIN, LN.max() + MARGIN
sid, sname, sxy = {}, [], []
for r in rows('stops.txt'):
    lat, lon = float(r['stop_lat'] or 0), float(r['stop_lon'] or 0)
    if not (50.7 < lat < 51.7 and -0.2 < lon < 1.6):
        continue
    e, n = M.to_bng(lat, lon)
    if E0 <= e <= E1 and N0 <= n <= N1:
        sid[r['stop_id']] = len(sname); sname.append(r['stop_name']); sxy.append((e, n))
print('stops in box', len(sname))

# ---- connections ------------------------------------------------------------------------
def secs(t):
    h, m, s = t.split(':'); return int(h) * 3600 + int(m) * 60 + int(s)

C = []          # (dep, arr, from, to, trip, pickup ok at from, drop-off ok at to)
prev = None     # previous row of the same trip: (trip, seq, stop, dep, pickup ok)
ntrips_kept = set()
for r in rows('stop_times.txt'):
    t = trips.get(r['trip_id'])
    if t is None:
        prev = None; continue
    s = sid.get(r['stop_id'], -1)
    arr, dep = secs(r['arrival_time']), secs(r['departure_time'])
    seq = int(r['stop_sequence'])
    if prev is not None and prev[0] == t and prev[1] < seq and prev[2] >= 0 and s >= 0 \
            and T0 <= prev[3] <= T1 and arr >= prev[3]:
        C.append((prev[3], arr, prev[2], s, t, prev[4], r['drop_off_type'] != '1'))
        ntrips_kept.add(t)
    prev = (t, seq, s, dep, r['pickup_type'] != '1')
C = np.array(C, dtype=np.int64)
print('connections', len(C), 'trips with any', len(ntrips_kept))
np.savez_compressed(os.path.join(here, 'pt_connections.npz'), C=C, sxy=np.array(sxy),
                    sname=np.array(sname), date=DATE, window=(T0, T1))

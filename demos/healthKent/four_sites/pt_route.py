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

# Bus-and-walk journey times from every LSOA to each hospital and to a new site,
# from pt_connections.npz (pt_data.py).
#
# Each hospital gets one reverse profile connection scan (Dibbelt et al.,
# "Connection Scan Algorithm"). For every stop it gives the earliest
# arrival at the hospital door for any departure time from that stop:
#   - connections are scanned latest first;
#   - a trip carries its best arrival so far;
#   - alighting takes the better of walking to the door and changing to
#     another stop within TRANSFER_M (or staying at the same stop, with
#     CHANGE_S to allow);
#   - pickup_type/drop_off_type 1 are honoured.
# An LSOA's journey leaving at time t is the best, over stops within
# ACCESS_M of its label point, of walking to the stop and then that stop's
# profile, or walking all the way if the hospital is within WALK_ONLY_M.
# Times are computed every STEP_MIN minutes from 07:00 to 10:00. A journey
# includes the wait at the first stop.
#
# Walking is straight-line distance x DETOUR at WALK_KMH.
#
# Usage: python3 pt_route.py [<name> <E> <N> [<door radius m> [<out.npz>]]]
#   -> pt_times.npz  J[target, lsoa, departure] minutes (inf: none by 14:00)
#   e.g. python3 pt_route.py "St Nicholas at Wade" 627547 167003   (new_site.py's road point)
import sys, os, bisect, numpy as np
from scipy.spatial import cKDTree
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..'))
import make_drive_data as M

WALK_KMH, DETOUR = 4.8, 1.3
ACCESS_M, EGRESS_M, TRANSFER_M, WALK_ONLY_M = 2000, 800, 400, 3000
CHANGE_S = 60
# Stops named after a hospital count as at its entrance (HOSPITAL_STOP_S on
# foot) if within HOSPITAL_STOP_M of the hospital's point. The drive model's
# hospital points are approximate: Tunbridge Wells Hospital's own stop is
# 1.1 km from it, outside EGRESS_M. K&C has no stop named after it.
HOSPITAL_STOPS = {'Darent Valley': 'Darent Valley Hospital', 'Medway Maritime': 'Medway Maritime Hospital',
                  'Maidstone': 'Maidstone Hospital', 'Tunbridge Wells': 'Tunbridge Wells Hospital',
                  'William Harvey': 'William Harvey Hospital', 'QEQM': 'QEQM Hospital'}
HOSPITAL_STOP_M, HOSPITAL_STOP_S = 1500, 120
DEPS = np.arange(7 * 3600, 10 * 3600 + 1, 5 * 60)
# The new site: name, BNG easting and northing, and optionally a radius in m within
# which today's stops count as at its entrance (routes assumed to stop at the door).
NEW = (sys.argv[1], float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else None
NEW_DOOR_M = float(sys.argv[4]) if len(sys.argv) > 4 else 0
OUT = sys.argv[5] if len(sys.argv) > 5 else 'pt_times.npz'
INF = 10 ** 9

def walk_s(d):
    return d * DETOUR / (WALK_KMH * 1000 / 3600)

d = np.load(os.path.join(here, 'pt_connections.npz'))
C, sxy, sname = d['C'], d['sxy'], d['sname']
C = C[np.argsort(-C[:, 0], kind='stable')]
ns, ntrip = len(sxy), int(C[:, 4].max()) + 1
tree = cKDTree(sxy)

foot = [[] for _ in range(ns)]           # (other stop, seconds), including itself
for a, b in tree.query_pairs(TRANSFER_M):
    w = int(walk_s(np.hypot(*(sxy[a] - sxy[b]))))
    foot[a].append((b, max(w, CHANGE_S))); foot[b].append((a, max(w, CHANGE_S)))
for a in range(ns):
    foot[a].append((a, CHANGE_S))

targets = [(h[0], *M.to_bng(h[2], h[3])) for h in M.HOSPITALS] + ([NEW] if NEW else [])
LE, LN = M.lsoa_labels(); L = np.c_[LE, LN]
acc = tree.query_ball_point(L, ACCESS_M)
accw = [np.array([walk_s(np.hypot(*(sxy[s] - L[i]))) for s in acc[i]]) for i in range(len(L))]

J = np.full((len(targets), len(L), len(DEPS)), np.inf)
cols = [C[:, k].tolist() for k in range(7)]
for ti, (name, te, tn) in enumerate(targets):
    egress = np.full(ns, INF, np.int64)
    for s in tree.query_ball_point((te, tn), EGRESS_M):
        egress[s] = int(walk_s(np.hypot(*(sxy[s] - (te, tn)))))
    if name in HOSPITAL_STOPS:
        for s in tree.query_ball_point((te, tn), HOSPITAL_STOP_M):
            if sname[s].startswith(HOSPITAL_STOPS[name]):
                egress[s] = min(egress[s], HOSPITAL_STOP_S)
    if NEW and name == NEW[0] and NEW_DOOR_M > 0:
        for s in tree.query_ball_point((te, tn), NEW_DOOR_M):
            egress[s] = min(egress[s], HOSPITAL_STOP_S)
    egress = egress.tolist()
    negdep = [[] for _ in range(ns)]      # -departure, ascending
    parr = [[] for _ in range(ns)]        # arrival at the door, descending
    T = [INF] * ntrip

    def query(s, t):
        k = bisect.bisect_right(negdep[s], -t)
        return parr[s][k - 1] if k else INF

    dep_, arr_, u_, v_, trip_, pk_, dk_ = cols
    for i in range(len(dep_)):
        arr, v, trip = arr_[i], v_[i], trip_[i]
        best = T[trip]
        if dk_[i]:
            e = arr + egress[v]
            if e < best: best = e
            for w, f in foot[v]:
                q = query(w, arr + f)
                if q < best: best = q
        T[trip] = best
        if pk_[i] and best < INF:
            u, dep = u_[i], dep_[i]
            pa = parr[u]
            if not pa or best < pa[-1]:
                nd = negdep[u]
                if nd and nd[-1] == -dep:
                    pa[-1] = best
                else:
                    nd.append(-dep); pa.append(best)
    reached = sum(1 for p in parr if p)
    for li in range(len(L)):
        dw = np.hypot(LE[li] - te, LN[li] - tn)
        direct = walk_s(dw) if dw <= WALK_ONLY_M else np.inf
        for k, t in enumerate(DEPS):
            best = t + direct
            for s, w in zip(acc[li], accw[li]):
                q = query(s, int(t + w))
                if q < best: best = q
            J[ti, li, k] = (best - t) / 60
    med = np.median(J[ti], axis=1)
    print('%-20s stops with a profile %5d  LSOA median journey: %.0f min (%.0f%% of LSOAs reach it)'
          % (name, reached, np.median(med[np.isfinite(med)]), 100 * np.isfinite(med).mean()), flush=True)

np.savez_compressed(os.path.join(here, OUT), J=J, names=np.array([t[0] for t in targets]),
                    deps=DEPS, date=d['date'])

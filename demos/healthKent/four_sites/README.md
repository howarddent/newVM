# Four hospitals for Kent and Medway, ~500,000 people each

Analysis of 2026-11-18. It is a side study and is not compiled into the
healthKent demo.

**The question:** choose four hospitals, each serving about a quarter of Kent
and Medway's 1,931,684 people (mid-2024), so that the total drive time to
them is as small as possible.
1. Choose four of the seven existing acute hospitals.
2. Choose four ideal locations, anywhere on Kent's road network.

## Method

- **Drive times** use the same road graph, speeds and joining rules as
  `make_drive_data.py`, imported from the folder above. That means 750,654
  nodes, 20 km/h access to the nearest non-trunk node, and the three speed
  scenarios: free-flow car, weekday morning peak and blue light.
- **Weights** are LSOA populations (`LsoaPop`), not admissions.
- **Times** are measured from each of the 1,107 LSOA label points:
  - to all 457,606 candidate sites, the non-trunk nodes on Kent's land, by
    forward Dijkstra;
  - to the seven hospitals, by reverse Dijkstra exactly as the demo does.
- **Allocation is capacitated.** Each LSOA goes, whole, to one site, and each
  site serves between (1 - tol) and (1 + tol) of P/4. The tolerance is 10 %
  (434,628 to 531,213 people) or 2.5 %. The allocation is a binary MILP
  (scipy `milp`, HiGHS) that minimises the sum of population x minutes.
- **Existing hospitals:** all 35 choices of 4 from 7. The unconstrained
  figure (everyone to the nearest of the four) is given beside each.
- **Ideal sites:** location-allocation. The script alternates the MILP
  allocation with each group's 1-median until neither changes. It starts
  from the five best existing sets and from ten random sets, then tries
  swapping each site for up to 300 random candidates within 8 km.

The figures are population-weighted mean minutes.

## Results: existing hospitals

The size band binds. At ±10 % the two northern hospitals take 27.5 % each
and the two eastern ones 22.5 %.

| Combination | Free-flow ±10 % | Peak | Blue light | Free-flow ±2.5 % |
|---|---|---|---|---|
| Darent Valley, Medway, William Harvey, QEQM | **17.68** | **22.26** | 14.61 | 18.24 |
| Darent Valley, Medway, Maidstone, K&C | 17.69 | 22.35 | **14.53** | **18.01** |
| Darent Valley, Medway, William Harvey, K&C | 17.76 | 22.36 | 14.69 | 18.03 |

- Darent Valley and Medway Maritime are in every best set.
- The east Kent pair is a near-tie, within about 0.1 min in every scenario:
  WHH with QEQM, or Maidstone with K&C.
- **No capacity limit:** the best set is Darent Valley, Maidstone, William
  Harvey and QEQM, at 16.67 / 20.96 / 13.61 min. But Maidstone then serves
  802,000 people (41.5 %) and QEQM 304,000 (15.7 %).

The best set at ±10 %, free-flow:

| Hospital | Population | Mean | Max |
|---|---|---|---|
| Darent Valley | 531,146 (27.5 %) | 18.1 | 40.3 |
| Medway Maritime | 531,186 (27.5 %) | 13.3 | 35.1 |
| William Harvey | 434,662 (22.5 %) | 19.6 | 44.5 |
| QEQM | 434,690 (22.5 %) | 20.6 | 42.4 |

## Results: ideal locations (±10 %)

The three scenarios give the same four sites, to within 0.5-3 km. These are
the free-flow run's sites. The times are free-flow / peak / blue light, with
the allocation held fixed.

| Site | Where | Population | Mean minutes |
|---|---|---|---|
| TQ 52621 67656 | Swanley, by the M25/A20; 7 km W of Darent Valley | 531,203 | 16.0 / 19.6 / 13.4 |
| TQ 74994 62617 | Bluebell Hill (A229) above Chatham; 6 km S of Medway Maritime | 531,145 | 11.5 / 14.3 / 9.5 |
| TR 00248 43764 | Ashford; ~4 km from William Harvey | 434,654 | 18.0 / 22.1 / 15.2 |
| TR 31136 65714 | Mid-Thanet near Minster; 6 km from QEQM | 434,682 | 16.5 / 20.4 / 13.2 |
| **All four** | | | **15.31 / 18.88 / 12.71** |

- Against the best existing four, that saves 2.4 min free-flow (13 %),
  3.4 min at peak (15 %) and 1.8-1.9 min on blue light.
- At ±2.5 % the Medway site moves back into Chatham, 1 km from Medway
  Maritime. At ±10 % it sits on Bluebell Hill so that it can reach south
  towards Maidstone. The four then give 15.84 / 19.81 / 13.13, against
  18.01 for the best existing four (Darent Valley, Medway, Maidstone, K&C).
- Three ideal sites sit close to existing hospitals: Chatham, Ashford and
  Thanet. The main difference is in the north-west, where the ideal site is
  at Swanley rather than Dartford.

## Follow-up: moving A&E from QEQM to Kent and Canterbury?

Added 2026-11-19. The question was whether, given today's A&E provision,
there is any case for moving A&E from QEQM to Canterbury.

- **Assumption:** A&E is at every acute site except K&C, so six in all.
- **Comparison:** drive time to the nearest A&E as now, with K&C in place of
  QEQM, and with both. The output is in `qeqm_vs_kch.txt`.

Whole Kent and Medway, mean minutes:

| | Free-flow | Peak | Blue light | Over 30 min, free-flow |
|---|---|---|---|---|
| A&E at QEQM (today) | 13.5 | 17.3 | 11.1 | 1.7 % |
| A&E at K&C instead | 14.0 | 17.9 | 11.4 | 6.2 % |
| Both | 12.1 | 15.5 | 9.9 | 1.1 % |

Weighted by expected MI + stroke admissions, the swap costs about 1.0 min
(free-flow 14.3 -> 15.3), against 0.5 min weighted by population. Thanet's
population is older and has more risk factors.

Free-flow, by district:

| District | Population | Today | K&C instead | Change |
|---|---|---|---|---|
| Thanet | 142,691 | 6.1 | 30.0 | +23.8 |
| Canterbury | 162,100 | 25.1 | 11.8 | -13.3 |
| Swale | 158,379 | 22.8 | 21.1 | -1.7 |
| Dover | 119,768 | 24.8 | 24.1 | -0.7 |

- **Losers:** 190,000 people would be worse off, by 19.5 min on average
  (24.8 at peak). That is essentially all of Thanet.
- **Gainers:** 257,000 would be better off, by 10.9 min on average (13.4 at
  peak), mostly in Canterbury.
- **No new long trips:** nobody passes 45 min free-flow either way, and blue
  light stays under 30 min everywhere.
- **Conclusion on travel time:** there is no case for a one-for-one swap.
  - The swap moves time from one area to another, loading it onto the most
    deprived district.
  - QEQM sits among Thanet's population, while Canterbury is central to east
    Kent only by distance.
  - Dover and Swale gain little, being already near William Harvey or Medway.
  - Keeping both sites would cut the county mean by 1.4 min and
    Canterbury's by 13.
- **What the model leaves out:** any case for Canterbury would rest on
  consolidating east Kent's emergency care on one site (the East Kent
  reconfiguration options), on staffing, or on the specialist services
  already at K&C. Capacity, waits, public transport and ambulance
  turnaround are not modelled.

## Follow-up: moving A&E from QEQM to St Nicholas at Wade?

Added 2026-11-19. This compares today's six A&Es with a new site at
St Nicholas at Wade in place of QEQM.

- **The site** is the St Nicholas-at-Wade roundabout, where the Thanet Way
  (A299) meets the A28: 51.3562 N, 1.2667 E, TR 275 670. Its road point is
  35 m away.
- **Output** is in `stnicholas.txt`; slides are in
  `stnicholas_slides/stnicholas_ae.pptx`.
- **Sarre:** an earlier version of this section used Sarre (TR 258 649),
  2.7 km to the south-west, in error. `new_site.py` reproduces it exactly
  with `"Sarre" 51.3335 1.2420`. Its figures are given below for
  comparison.

Whole Kent and Medway, mean minutes to the nearest A&E:

| | Free-flow | Peak | Blue light | Over 30 min, peak |
|---|---|---|---|---|
| QEQM (today) | 13.5 | 17.3 | 11.1 | 15.2 % |
| St Nicholas instead | 13.0 | 16.5 | 10.6 | 7.7 % |
| K&C instead | 14.0 | 17.9 | 11.4 | 14.6 % |
| QEQM and K&C | 12.1 | 15.5 | 9.9 | 6.6 % |

By district, free-flow (weekday peak in brackets):

| District | Today | St Nicholas | Over 30 min at peak |
|---|---|---|---|
| Canterbury | 25.1 (32.1) | 15.7 (19.6) | 63 % -> 2 % |
| Dover | 24.8 (30.6) | 22.9 (27.8) | 62 % -> 32 % |
| Swale | 22.8 (28.7) | 22.5 (28.2) | 43 % -> 37 % |
| Thanet | 6.1 (8.7) | 10.9 (14.1) | 0 % -> 0 % |

- **Gainers and losers:** 272,000 people would be quicker, by 7.0 min on
  average, and 119,000 slower, by 6.6 min.
- **Thanet's longest trip** rises from 14 to 16 min free-flow, and from 18 to
  22 min at peak.
- **Admission weighting:** weighted by expected admissions, St Nicholas is
  0.5-0.9 min better than today.
- **Against a move to K&C:** St Nicholas keeps 9.4 of the 13.3 min that
  Canterbury residents would gain with K&C. It costs Thanet 4.8 min, against
  23.8 with K&C.
- **Against Sarre:** St Nicholas is better in every scenario: county means
  13.0 / 16.5 / 10.6 min against 13.2 / 16.7 / 10.8. Thanet loses 4.8 min
  rather than 6.7, and Canterbury still gains 9.4 rather than 9.2, because the
  roundabout joins the Thanet Way as well as the A28.

## Follow-up: QEQM, St Nicholas at Wade or K&C by bus

Added 2026-11-19. This repeats the comparison above by bus and on foot.

- **Timetables:** DfT Bus Open Data, South East GTFS (OGL), for Tuesday
  24 November 2026. There is no rail: National Rail timetables need a login.
- **Journeys:** leaving every 5 min from 07:00 to 10:00, to whichever A&E in
  the set is quickest. An LSOA's figure is the median of those journeys.
  - Each journey includes the wait at the first stop.
  - Walking is straight-line distance x 1.3 at 4.8 km/h: up to 2 km to the
    first stop, 400 m between stops, and 800 m from the last stop to the
    door.
  - A stop named after a hospital counts as at its entrance.
- **Means** cap an LSOA's median at 180 min.
- **The site has no bus stop.** The nearest are the Netherhale Farm stops
  on the A28, about 500 m away. They are served by the 8, 8A and 8X
  (Canterbury-Thanet) and the 36.
- **Two versions** are given:
  - stops as today, with the walk from Netherhale Farm (`stnicholas_bus.txt`);
  - every stop within 650 m treated as at the entrance, as if those routes
    called at the hospital (`stnicholas_bus_door.txt`, from
    `pt_route.py ... 650 pt_times_door.npz`).

Whole Kent and Medway, population-weighted:

| | Mean min | Over 60 min | Over 90 min |
|---|---|---|---|
| QEQM (today) | 76.1 | 53.4 % | 35.9 % |
| St Nicholas, stops as today | 74.6 | 56.4 % | 33.1 % |
| St Nicholas, buses at the door | 73.1 | 53.3 % | 31.5 % |
| K&C instead | 71.1 | 53.7 % | 26.4 % |
| QEQM and K&C | 66.1 | 46.9 % | 20.9 % |

By district, mean minutes (share with a median over 60 min):

| District | Today | St Nicholas | at the door | K&C |
|---|---|---|---|---|
| Canterbury | 104.6 (100 %) | 78.6 (86 %) | 72.5 (58 %) | 54.0 (43 %) |
| Dover | 140.5 (100 %) | 127.4 (100 %) | 121.8 (100 %) | 89.2 (81 %) |
| Folkestone and Hythe | 118.4 (100 %) | 111.7 (100 %) | 109.0 (100 %) | 86.8 (93 %) |
| Swale | 120.3 (100 %) | 119.1 (100 %) | 118.5 (100 %) | 112.9 (98 %) |
| Thanet | 38.9 (8 %) | 65.6 (64 %) | 60.1 (54 %) | 104.8 (100 %) |

- **The ranking reverses from driving.**
  - By car, St Nicholas beats today and K&C beats neither.
  - By bus, K&C has the best county mean, because Canterbury is east Kent's
    bus hub: Dover, Folkestone and Herne Bay services meet there.
  - St Nicholas is only slightly better than today, and with stops as today
    more people are over an hour away (56 % against 53 %).
- **Thanet's cost is far larger by bus.**
  - St Nicholas: +27 min (+21 with buses at the door). 91,000 Thanet
    residents would be over an hour away (77,000), against 11,000 today.
  - K&C: +66 min, and all 143,000 over an hour.
- **Gainers and losers:**
  - St Nicholas makes 360,000 people better off by 21 min and 141,000 worse
    off by 32 min (at the door: 379,000 by 25, and 134,000 by 28).
  - K&C makes 400,000 better off by 48 min and 149,000 worse off by 64 min.
- **Against Sarre:** by bus St Nicholas is a little worse (Sarre 72.9 min,
  with 82,000 Thanet residents over an hour). Sarre's stops are at the
  junction, while St Nicholas's are a 500 m walk away. With buses at the
  door the two are about level.
- **Caveats:**
  - Rail is missing. It would help journeys to Canterbury and Ashford most
    (Thanet-Canterbury, Dover-Canterbury, the high-speed line), and K&C and
    William Harvey more than St Nicholas, which has no station.
  - The routes are today's. A hospital at St Nicholas would probably change
    the bus network, which this cannot anticipate.

## Files

- `times.py <scenario>` writes `T<sc>.npy` and `meta<sc>.npz`.
  - `T<sc>.npy` holds LSOA to site minutes: 1107 x 457606 float32, 2 GB.
    Both files are git-ignored. On this machine all three scenarios' copies
    (5.7 GB) are kept in `~/data/healthKent-src/four_sites/sites/`, with the
    working copies of the scripts and their logs. Run `new_site.py` and the
    slide `map.py` from there.
  - Each scenario runs 1,107 Dijkstras over the full graph.
- `opt.py <scenario> [tol]` runs both optimisations, with tol defaulting to
  0.10.
  - It prints to stdout; that output is saved as `opt<sc>_<tol>.txt`.
  - It writes the ideal sites to `ideal<sc>_<tol>.npz`.
  - The ideal-site search is the slow part.
- `summ.py <ideal...npz>` gives each ideal set's sites, nearest towns and
  times in all three scenarios, with the allocation fixed. Its output for the
  four runs is in `summary.txt`.
- `qeqm_vs_kch.py` runs the A&E comparison above from `meta<sc>.npz`. It
  needs `~/data/healthKent-src/cvd/lsoa_events.csv` for the admission
  weights. Its output is `qeqm_vs_kch.txt`.
- `new_site.py <name> <lat> <lon>` compares today, a new site in place of
  QEQM, K&C, and QEQM plus K&C by car. It needs `T<sc>.npy` as well as
  `meta<sc>.npz`. St Nicholas at Wade:
  `python3 new_site.py "St Nicholas at Wade" 51.3562 1.2667 > stnicholas.txt`.
- The bus analysis runs in three steps:
  - `pt_data.py <gtfs.zip> [yyyymmdd]` writes one day's bus connections in
    and around Kent to `pt_connections.npz`. The GTFS is
    `~/data/healthKent-src/pt/itm_south_east_gtfs.zip`.
  - `pt_route.py <name> <E> <N> [<door m> [<out.npz>]]` writes every LSOA's
    journey times to each hospital and to the new site in `pt_times.npz`.
    It uses reverse profile connection scans and takes about 20 s. St
    Nicholas's road point is 627547 167003.
  - `pt_new_site.py [<times.npz>]` writes the comparison, here to
    `stnicholas_bus.txt` and `stnicholas_bus_door.txt`.
- `stnicholas_slides/` holds the deck:
  - `stnicholas_ae.pptx`, twelve slides with speaker notes, three of them by
    bus;
  - `map.py`, which draws `map_freeflow.png`, `map_peak.png` and
    `map_bus.png` (needs `T<sc>.npy`, `meta<sc>.npz` and `pt_times.npz`);
  - `build.py`, which builds the deck with python-pptx:
    `python3 build.py stnicholas_ae.pptx`.

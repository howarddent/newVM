{
  This file is part of newVM.
  Copyright (C) 2026 Howard Dent
  SPDX-License-Identifier: GPL-3.0-or-later

  newVM is free software: you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free
  Software Foundation, either version 3 of the License, or (at your
  option) any later version. It is distributed WITHOUT ANY WARRANTY; see
  the file LICENSE at the top of the repository for details.
}

unit uMHData;

{*******************************************************************************

     The mentalHealthUK demo's data and arithmetic. mhdata.inc (written by
     make_mh_data.py, whose header says where every number comes from) holds
     the published figures and the boundaries; this unit turns them into
     the measures the two maps show. Call InitMHData once, after
     InitializeCBLAS.

     THE UK'S 12 REGIONS (RegMeasure)
       Funding   mental health spend a head of population. England's is NHS
                 England's 2025/26 outturn by ICB, shared out to the regions;
                 Scotland, Wales and Northern Ireland publish their own
                 figures on different definitions and years (Northern
                 Ireland's is a budget), so the three are indicative only.
       Beds      average available mental illness beds per 100,000 people.
       Occupancy average occupied / average available.
       Need      a socio-economic need index, UK = 1 (below).
       Funding and beds against need: the region's share of the UK's spend
                 (or beds) over its share of the UK's need-weighted
                 population. 1 = the UK's money spread by need.

     THE SOCIO-ECONOMIC NEED INDEX (regions)
       Five factors published on one definition for all 12 regions:
       unemployment, long-term sickness among people aged 16-64, the
       claimant rate, gross disposable household income a head (low income
       = more need) and children in relative low income. Each is
       standardised (z-score over the 12 regions), the five are averaged
       with RegFactorWeight, and the average is put on NHS England's scale
       by a straight-line fit to its own mental health need index for the
       nine English regions (LeastSquares, newVMlapack): need = a + k zbar.
       The index is then divided by its population-weighted mean, so the
       UK is 1. It is an illustration of the method, not a formula anyone
       allocates by: nine points, and a correlation printed in the memo.

     LONDON'S 4,994 LSOAs (LsoaMeasure)
       Deprivation  the Indices of Deprivation 2025, published by LSOA.
       Need      two indices, England = 1.
                 Through GP lists: NHS England publishes its mental health
                 need index by GP practice, and the numbers registered at
                 each practice from each LSOA. An LSOA's index is the mean
                 of its residents' practices' indices. It is real data but
                 blurred: a practice draws on many LSOAs.
                 Modelled: across London's practices, the practice's index
                 regressed on six deprivation domain scores of the LSOAs
                 its patients live in (weighted by list size), then applied
                 to each LSOA's own scores. This is need from
                 socio-economic factors at the LSOA's own resolution.
       Funding   is published by ICB only: each LSOA takes the spend a
                 registered patient of its ICB. Against need, that figure
                 (London = 1) is divided by the LSOA's modelled need
                 (London = 1).
       Beds and occupancy are by trust; the fill is the trusts of each of
                 the four ICBs of April 2026 over its population, and the
                 trusts are drawn at their headquarters.
       Boroughs  population-weighted means of the LSOA figures, for the
                 memo's table.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math, newVM, newVMlapack;

{$I mhdata.inc}

type
  TMeasureScale = (msSequential, msDiverging);
  TMeasureInfo = record
    Name: string;
    Units: string;
    Scale: TMeasureScale;
    Scheme: Integer;         // 0 greens (money), 1 blues (beds), 2 OrRd (pressure, need), 3 purples
    Decimals: Integer;
    Note: string;
  end;

const
  RegMeasureCount = 15;
  rmSpendHead = 0; rmBeds100k = 1; rmOccupancy = 2; rmNeed = 3; rmSpendVsNeed = 4; rmBedsVsNeed = 5;
  rmUnemp = 6; rmLtSick = 7; rmClaim = 8; rmGdhi = 9; rmChildPov = 10; rmNhsNeed = 11;
  rmAnxiety = 12; rmSuicide = 13; rmSpendNeedHead = 14;

  RegMeasureInfo: array[0..RegMeasureCount - 1] of TMeasureInfo = (
    (Name: 'Funding: mental health spend a head'; Units: 'GBP a head'; Scale: msSequential; Scheme: 0; Decimals: 0;
     Note: 'England 2025/26 outturn by ICB; Wales 2023-24; Scotland 2024/25; Northern Ireland a 2024/25 budget. Definitions differ between the four nations.'),
    (Name: 'Beds: mental illness beds per 100,000'; Units: 'beds per 100,000'; Scale: msSequential; Scheme: 1; Decimals: 1;
     Note: 'Average available overnight beds. NHS providers only; England Oct 2025 - Sep 2026, the others 2024/25.'),
    (Name: 'Occupancy of mental illness beds'; Units: '% occupied'; Scale: msSequential; Scheme: 2; Decimals: 1;
     Note: 'Average occupied over average available beds.'),
    (Name: 'Need: socio-economic index (UK = 1)'; Units: 'index, UK = 1'; Scale: msDiverging; Scheme: 0; Decimals: 3;
     Note: 'Five socio-economic factors, scaled to NHS England''s mental health need index. Modelled here.'),
    (Name: 'Funding against need (UK = 1)'; Units: 'share of spend / share of need'; Scale: msDiverging; Scheme: 0; Decimals: 2;
     Note: 'Above 1: more of the UK''s spend than of its need-weighted population. Blue = less than its need.'),
    (Name: 'Beds against need (UK = 1)'; Units: 'share of beds / share of need'; Scale: msDiverging; Scheme: 0; Decimals: 2;
     Note: 'Above 1: more of the UK''s beds than of its need-weighted population.'),
    (Name: 'Factor: unemployment rate'; Units: '% of the economically active, 16+'; Scale: msSequential; Scheme: 2; Decimals: 1;
     Note: 'Annual Population Survey.'),
    (Name: 'Factor: long-term sick, aged 16-64'; Units: '% of people aged 16-64'; Scale: msSequential; Scheme: 2; Decimals: 2;
     Note: 'Economically inactive because long-term sick, over all people aged 16-64. Annual Population Survey.'),
    (Name: 'Factor: claimant rate'; Units: '% of residents aged 16-64'; Scale: msSequential; Scheme: 2; Decimals: 1;
     Note: 'Claimant count, not seasonally adjusted.'),
    (Name: 'Factor: household income a head'; Units: 'GBP a head (GDHI, 2024)'; Scale: msSequential; Scheme: 3; Decimals: 0;
     Note: 'Gross disposable household income. Lower income counts as more need.'),
    (Name: 'Factor: children in low income'; Units: '% of children, after housing costs'; Scale: msSequential; Scheme: 2; Decimals: 1;
     Note: 'Children under 16 in relative low income families, year ending March 2025.'),
    (Name: 'NHS England mental health need index'; Units: 'index, England = 1'; Scale: msDiverging; Scheme: 0; Decimals: 3;
     Note: 'NHS England''s allocation formula, 2025/26. England only: the three other nations are grey.'),
    (Name: 'Outcome: high anxiety'; Units: '% of adults scoring 6-10'; Scale: msSequential; Scheme: 2; Decimals: 1;
     Note: 'ONS personal well-being, April 2022 - March 2023 (the latest). Not in the need index.'),
    (Name: 'Outcome: suicide rate'; Units: 'per 100,000, age-standardised'; Scale: msSequential; Scheme: 2; Decimals: 1;
     Note: '2025 registrations. Three publishers; small differences of definition. Not in the need index.'),
    (Name: 'Funding: spend a need-weighted head'; Units: 'GBP a need-weighted head'; Scale: msSequential; Scheme: 0; Decimals: 0;
     Note: 'Spend over population x need index.'));

  // the order of the combo box: the four things asked for, then what they are made of
  RegMeasureOrder: array[0..RegMeasureCount - 1] of Integer = (
    rmSpendHead, rmSpendNeedHead, rmSpendVsNeed, rmBeds100k, rmBedsVsNeed, rmOccupancy, rmNeed, rmNhsNeed,
    rmUnemp, rmLtSick, rmClaim, rmGdhi, rmChildPov, rmAnxiety, rmSuicide);

  RegFactorCount = 5;
  RegFactorName: array[0..RegFactorCount - 1] of string = (
    'unemployment', 'long-term sick', 'claimant rate', 'household income (low = need)', 'children in low income');
  // weights of the five factors in the average (any positive numbers; they are normalised)
  RegFactorWeight: array[0..RegFactorCount - 1] of Double = (1, 1, 1, 1, 1);

  LsoaMeasureCount = 14;
  lmModelNeed = 0; lmNhsNeed = 1; lmSpendPatient = 2; lmSpendVsNeed = 3; lmBeds100k = 4; lmOccupancy = 5;
  lmIod0 = 6;     // .. lmIod0 + 7

  LsoaMeasureInfo: array[0..LsoaMeasureCount - 1] of TMeasureInfo = (
    (Name: 'Need: modelled from deprivation'; Units: 'index, England = 1'; Scale: msDiverging; Scheme: 0; Decimals: 3;
     Note: 'London practices'' NHS need index regressed on the deprivation of their patients'' LSOAs, applied to each LSOA''s own scores. Modelled here.'),
    (Name: 'Need: NHS England index, through GP lists'; Units: 'index, England = 1'; Scale: msDiverging; Scheme: 0; Decimals: 3;
     Note: 'Mean 2025/26 mental health need index of the practices the LSOA''s residents are registered with. Blurred: a practice draws on many LSOAs.'),
    (Name: 'Funding: spend a registered patient (by ICB)'; Units: 'GBP a registered patient'; Scale: msSequential; Scheme: 0; Decimals: 0;
     Note: 'Published by ICB only: every LSOA of an ICB has the same figure. 2025/26 outturn.'),
    (Name: 'Funding against need (London = 1)'; Units: 'ICB spend a patient / modelled need'; Scale: msDiverging; Scheme: 0; Decimals: 2;
     Note: 'The ICB''s spend a patient (London = 1) over the LSOA''s modelled need (London = 1). Blue = less than its need. The spend is the ICB''s average, not what reaches the LSOA.'),
    (Name: 'Beds: per 100,000 (by 2026 ICB)'; Units: 'beds per 100,000'; Scale: msSequential; Scheme: 1; Decimals: 1;
     Note: 'Beds of the trusts ODS lists under each ICB. South London and Maudsley is absent from the returns, so South East London is understated.'),
    (Name: 'Occupancy (by 2026 ICB)'; Units: '% occupied'; Scale: msSequential; Scheme: 2; Decimals: 1;
     Note: 'Average occupied over average available beds of the ICB''s trusts.'),
    (Name: 'Deprivation: IMD score'; Units: 'score'; Scale: msSequential; Scheme: 2; Decimals: 1; Note: 'Index of Multiple Deprivation 2025, as published by LSOA.'),
    (Name: 'Deprivation: income'; Units: 'rate'; Scale: msSequential; Scheme: 2; Decimals: 3; Note: 'Share of people in income deprivation. IoD 2025.'),
    (Name: 'Deprivation: employment'; Units: 'rate'; Scale: msSequential; Scheme: 2; Decimals: 3; Note: 'Share of working-age people in employment deprivation. IoD 2025.'),
    (Name: 'Deprivation: education'; Units: 'score'; Scale: msSequential; Scheme: 2; Decimals: 1; Note: 'Education, skills and training. IoD 2025.'),
    (Name: 'Deprivation: health and disability'; Units: 'score'; Scale: msSequential; Scheme: 2; Decimals: 2; Note: 'Includes a mood and anxiety disorders indicator, so it is not used in the modelled need. IoD 2025.'),
    (Name: 'Deprivation: crime'; Units: 'score'; Scale: msSequential; Scheme: 2; Decimals: 2; Note: 'IoD 2025.'),
    (Name: 'Deprivation: housing and services'; Units: 'score'; Scale: msSequential; Scheme: 2; Decimals: 1; Note: 'Barriers to housing and services. IoD 2025.'),
    (Name: 'Deprivation: living environment'; Units: 'score'; Scale: msSequential; Scheme: 2; Decimals: 1; Note: 'IoD 2025.'));

  // Indices of Deprivation domains in the modelled need: all but the IMD itself (0)
  // and health and disability (4), which contains a mental health indicator
  ModelDomainCount = 6;
  ModelDomain: array[0..ModelDomainCount - 1] of Integer = (1, 2, 3, 5, 6, 7);

type
  TSourceEntry = record
    Name, Publisher, Period, Used, Url: string;
  end;

const
  Sources: array[0..19] of TSourceEntry = (
    (Name: 'Mental health finance backing data, Q4 2025/26'; Publisher: 'NHS England'; Period: '2025/26 outturn';
     Used: 'Mental health spend by ICB (sheet MHF(ii_a)): the 42 ICB rows, which include learning disability and dementia. They total more than the same file''s "local spend".';
     Url: 'https://www.england.nhs.uk/mental-health/taskforce/imp/mh-dashboard/'),
    (Name: 'Allocations 2025/26, spreadsheet D: mental health need'; Publisher: 'NHS England'; Period: '2025/26';
     Used: 'Registered patients and mental health need-weighted patients by GP practice and ICB: the NHS need index.';
     Url: 'https://www.england.nhs.uk/publication/supporting-spreadsheets-for-2025-26-allocations/'),
    (Name: 'KH03 bed availability and occupancy, overnight'; Publisher: 'NHS England'; Period: 'October 2025 - September 2026 (four quarters)';
     Used: 'Average available and occupied mental illness beds by NHS trust. No independent-sector beds. South London and Maudsley NHS FT is not in these returns.';
     Url: 'https://www.england.nhs.uk/statistics/statistical-work-areas/bed-availability-and-occupancy/'),
    (Name: 'Patients registered at a GP practice, by LSOA'; Publisher: 'NHS England'; Period: '1 October 2026';
     Used: 'How many of each LSOA''s residents are registered with each practice: carries the practice need index to LSOAs, and LSOA deprivation to practices. Later than the 2025/26 need index; 36 London practices in the index are no longer listed.';
     Url: 'https://digital.nhs.uk/data-and-information/publications/statistical/patients-registered-at-a-gp-practice'),
    (Name: 'Organisation Data Service: trusts'; Publisher: 'NHS England (ODS)'; Period: 'December 2026 extract';
     Used: 'Each trust''s ICB and headquarters postcode (placed with postcodes.io).';
     Url: 'https://www.odsdatasearchandexport.nhs.uk/'),
    (Name: 'English Indices of Deprivation 2025, File 7'; Publisher: 'MHCLG'; Period: '2025 (mid-2022 populations)';
     Used: 'Domain scores and populations by LSOA: London''s map directly; LSOA populations to share ICB figures between regions.';
     Url: 'https://www.gov.uk/government/statistics/english-indices-of-deprivation-2025'),
    (Name: 'Scottish Health Service Costs: mental health expenditure'; Publisher: 'Public Health Scotland'; Period: '2024/25';
     Used: 'Scotland''s spend: NHS boards'' net mental health expenditure. Excludes learning disability, GP and prescribing.';
     Url: 'https://publichealthscotland.scot/publications/scottish-health-service-costs/'),
    (Name: 'Beds by NHS board of treatment and specialty'; Publisher: 'Public Health Scotland'; Period: '2024/25';
     Used: 'Scotland''s beds and occupancy: the "Mental Health Grouping" of specialties. The State Hospital is not in it.';
     Url: 'https://www.opendata.nhs.scot/dataset/hospital-beds-information'),
    (Name: 'NHS expenditure by programme budget category'; Publisher: 'Welsh Government (StatsWales)'; Period: '2023-24 (the latest)';
     Used: 'Wales''s spend: category "Mental health problems", which includes dementia and children''s services.';
     Url: 'https://stats.gov.wales/'),
    (Name: 'NHS beds dashboard'; Publisher: 'Digital Health and Care Wales'; Period: '2024/25';
     Used: 'Wales''s beds and occupancy: specialty group "Mental Illness".';
     Url: 'https://dhcw.nhs.wales/'),
    (Name: 'Mental Health Strategy: review of deliverability 2026-2029'; Publisher: 'Department of Health (NI)'; Period: '2024/25';
     Used: 'Northern Ireland''s spend: a rounded BUDGET of about GBP 403 million, not outturn; it includes social care. No outturn by programme of care is published.';
     Url: 'https://www.health-ni.gov.uk/'),
    (Name: 'Hospital statistics: inpatient and day case activity'; Publisher: 'Department of Health (NI)'; Period: '2024/25';
     Used: 'Northern Ireland''s beds: programme of care "Mental Health". Old-age psychiatry beds sit under "Elderly Care" and are not counted.';
     Url: 'https://www.health-ni.gov.uk/topics/doh-statistics-and-research/hospital-activity-statistics'),
    (Name: 'Mid-year population estimates'; Publisher: 'ONS, NRS, NISRA (via NOMIS)'; Period: 'mid-2024';
     Used: 'Population of each region.'; Url: 'https://www.nomisweb.co.uk/datasets/pestsyoala'),
    (Name: 'Annual Population Survey'; Publisher: 'ONS (via NOMIS)'; Period: 'July 2025 - June 2026';
     Used: 'Unemployment rate; long-term sick among the economically inactive, put over all people aged 16-64.';
     Url: 'https://www.nomisweb.co.uk/datasets/apsnew'),
    (Name: 'Claimant count'; Publisher: 'ONS, DWP (via NOMIS)'; Period: 'November 2026';
     Used: 'Claimants as a share of residents aged 16-64.'; Url: 'https://www.nomisweb.co.uk/datasets/ucjsa'),
    (Name: 'Regional gross disposable household income'; Publisher: 'ONS'; Period: '2024';
     Used: 'GDHI a head by ITL1 region.';
     Url: 'https://www.ons.gov.uk/economy/regionalaccounts/grossdisposablehouseholdincome'),
    (Name: 'Children in low income families: local area statistics'; Publisher: 'DWP'; Period: 'year ending March 2025';
     Used: 'Children under 16 in relative low income after housing costs, by region.';
     Url: 'https://www.gov.uk/government/statistics/children-in-low-income-families-local-area-statistics-2022-to-2025'),
    (Name: 'Annual personal well-being estimates'; Publisher: 'ONS'; Period: 'April 2022 - March 2023';
     Used: 'Share of adults reporting high anxiety (6-10).';
     Url: 'https://www.ons.gov.uk/peoplepopulationandcommunity/wellbeing/datasets/headlineestimatesofpersonalwellbeing'),
    (Name: 'Suicide registrations'; Publisher: 'ONS; National Records of Scotland; NISRA'; Period: '2025 registrations';
     Used: 'Age-standardised suicide rate per 100,000.';
     Url: 'https://www.ons.gov.uk/peoplepopulationandcommunity/birthsdeathsandmarriages/deaths'),
    (Name: 'Boundaries and lookups'; Publisher: 'ONS Open Geography'; Period: 'ITL1 January 2021; LSOA 2021 (full resolution, V10); London boroughs December 2025';
     Used: 'Region, LSOA and borough outlines, LSOA to ICB and district to region lookups. LSOAs run to mid-river, so the Thames is not drawn.';
     Url: 'https://geoportal.statistics.gov.uk/'));

var
  RegMeasure: array[0..RegMeasureCount - 1, 0..RegCount - 1] of Double;
  RegNeed: array[0..RegCount - 1] of Double;        // socio-economic need index, UK = 1
  RegZ: array[0..RegCount - 1, 0..RegFactorCount - 1] of Double;
  RegFitA, RegFitK, RegFitR: Double;                 // need = a + k zbar; correlation, English regions
  UKPop, UKSpend, UKBeds, UKOccupied: Double;

  LsoaMeasure: array[0..LsoaMeasureCount - 1, 0..LsoaCount - 1] of Double;
  LsoaModelNeed: array[0..LsoaCount - 1] of Double;  // England = 1
  ModelCoef: array[0..ModelDomainCount] of Double;   // intercept, then the six domains
  ModelR2: Double;
  LondonSpendPatient, LondonNhsNeed, LondonModelNeed, LondonPop: Double;
  // boroughs: population-weighted means of their LSOAs
  BoroughPop, BoroughModelNeed, BoroughNhsNeed, BoroughImd: array[0..BoroughCount - 1] of Double;
  BoroughLsoas: array[0..BoroughCount - 1] of Integer;

procedure InitMHData;
function FormatMeasure(const Info: TMeasureInfo; V: Double): string;

implementation

function FormatMeasure(const Info: TMeasureInfo; V: Double): string;
begin
  if IsNan(V) then result := 'no data'
  else result := FormatFloat('#,##0' + Copy('.000', 1, Ord(Info.Decimals > 0) * (Info.Decimals + 1)), V);
end;

procedure InitRegions;
var
  i, j, n: Integer;
  m, sd, w, wsum, sx, sy, sxx, syy, sxy: Double;
  f: array[0..RegFactorCount - 1, 0..RegCount - 1] of Double;
  zbar: array[0..RegCount - 1] of Double;
  A, B, X: TVMobj;
  NeedPop: Double;
begin
  UKPop := 0; UKSpend := 0; UKBeds := 0; UKOccupied := 0;
  for i := 0 to RegCount - 1 do begin
    UKPop := UKPop + RegPop[i];
    UKSpend := UKSpend + RegSpend[i];
    UKBeds := UKBeds + RegBeds[i];
    UKOccupied := UKOccupied + RegOccupied[i];
    f[0, i] := RegUnemp[i];
    f[1, i] := RegLtSick[i];
    f[2, i] := RegClaim[i];
    f[3, i] := -RegGdhi[i];
    f[4, i] := RegChildPov[i];
  end;
  // z-scores over the 12 regions, then the weighted average
  wsum := 0;
  for j := 0 to RegFactorCount - 1 do wsum := wsum + RegFactorWeight[j];
  for i := 0 to RegCount - 1 do zbar[i] := 0;
  for j := 0 to RegFactorCount - 1 do begin
    m := 0;
    for i := 0 to RegCount - 1 do m := m + f[j, i];
    m := m / RegCount;
    sd := 0;
    for i := 0 to RegCount - 1 do sd := sd + Sqr(f[j, i] - m);
    sd := Sqrt(sd / RegCount);
    for i := 0 to RegCount - 1 do begin
      RegZ[i, j] := (f[j, i] - m) / sd;
      zbar[i] := zbar[i] + RegFactorWeight[j] / wsum * RegZ[i, j];
    end;
  end;
  // NHS England's need index for the English regions = a + k zbar, least squares
  n := 0;
  for i := 0 to RegCount - 1 do
    if not IsNan(RegNhsNeed[i]) then Inc(n);
  A := TVMobj.Create(n, 2);
  B := TVMobj.Create(n, 1);
  n := 0;
  sx := 0; sy := 0; sxx := 0; syy := 0; sxy := 0;
  for i := 0 to RegCount - 1 do
    if not IsNan(RegNhsNeed[i]) then begin
      A[n, 0] := 1;
      A[n, 1] := zbar[i];
      B[n, 0] := RegNhsNeed[i];
      sx := sx + zbar[i]; sy := sy + RegNhsNeed[i];
      sxx := sxx + Sqr(zbar[i]); syy := syy + Sqr(RegNhsNeed[i]); sxy := sxy + zbar[i] * RegNhsNeed[i];
      Inc(n);
    end;
  if LeastSquares(A, B, X) <> 0 then raise Exception.Create('InitRegions : the need fit failed');
  RegFitA := X[0, 0];
  RegFitK := X[1, 0];
  RegFitR := (n * sxy - sx * sy) / Sqrt((n * sxx - sx * sx) * (n * syy - sy * sy));
  // UK = 1: divide by the population-weighted mean
  w := 0;
  for i := 0 to RegCount - 1 do begin
    RegNeed[i] := RegFitA + RegFitK * zbar[i];
    w := w + RegPop[i] * RegNeed[i];
  end;
  for i := 0 to RegCount - 1 do RegNeed[i] := RegNeed[i] / (w / UKPop);
  NeedPop := 0;
  for i := 0 to RegCount - 1 do NeedPop := NeedPop + RegPop[i] * RegNeed[i];

  for i := 0 to RegCount - 1 do begin
    RegMeasure[rmSpendHead, i] := RegSpend[i] / RegPop[i];
    RegMeasure[rmBeds100k, i] := RegBeds[i] / RegPop[i] * 1e5;
    RegMeasure[rmOccupancy, i] := 100 * RegOccupied[i] / RegBeds[i];
    RegMeasure[rmNeed, i] := RegNeed[i];
    RegMeasure[rmSpendVsNeed, i] := (RegSpend[i] / UKSpend) / (RegPop[i] * RegNeed[i] / NeedPop);
    RegMeasure[rmBedsVsNeed, i] := (RegBeds[i] / UKBeds) / (RegPop[i] * RegNeed[i] / NeedPop);
    RegMeasure[rmUnemp, i] := RegUnemp[i];
    RegMeasure[rmLtSick, i] := RegLtSick[i];
    RegMeasure[rmClaim, i] := RegClaim[i];
    RegMeasure[rmGdhi, i] := RegGdhi[i];
    RegMeasure[rmChildPov, i] := RegChildPov[i];
    RegMeasure[rmNhsNeed, i] := RegNhsNeed[i];
    RegMeasure[rmAnxiety, i] := RegAnxiety[i];
    RegMeasure[rmSuicide, i] := RegSuicide[i];
    RegMeasure[rmSpendNeedHead, i] := RegSpend[i] / (RegPop[i] * RegNeed[i]);
  end;
end;

procedure InitLondon;
var
  i, j, k, b: Integer;
  A, Y, X: TVMobj;
  sw, w, ybar, ssTot, ssRes, pred, reg, s, wn: Double;
begin
  // across London's practices: need index on the deprivation of the patients' LSOAs,
  // weighted least squares (rows scaled by sqrt(registered patients))
  A := TVMobj.Create(PracCount, ModelDomainCount + 1);
  Y := TVMobj.Create(PracCount, 1);
  sw := 0; ybar := 0;
  for i := 0 to PracCount - 1 do begin
    w := Sqrt(PracRegistered[i]);
    A[i, 0] := w;
    for j := 0 to ModelDomainCount - 1 do A[i, j + 1] := w * PracIod[i * IodCount + ModelDomain[j]];
    Y[i, 0] := w * PracNeed[i];
    sw := sw + PracRegistered[i];
    ybar := ybar + PracRegistered[i] * PracNeed[i];
  end;
  ybar := ybar / sw;
  if LeastSquares(A, Y, X) <> 0 then raise Exception.Create('InitLondon : the need model failed');
  for j := 0 to ModelDomainCount do ModelCoef[j] := X[j, 0];
  ssTot := 0; ssRes := 0;
  for i := 0 to PracCount - 1 do begin
    pred := ModelCoef[0];
    for j := 0 to ModelDomainCount - 1 do pred := pred + ModelCoef[j + 1] * PracIod[i * IodCount + ModelDomain[j]];
    ssTot := ssTot + PracRegistered[i] * Sqr(PracNeed[i] - ybar);
    ssRes := ssRes + PracRegistered[i] * Sqr(PracNeed[i] - pred);
  end;
  ModelR2 := 1 - ssRes / ssTot;

  s := 0; reg := 0; wn := 0;
  for k := 0 to IcbCount - 1 do begin
    s := s + IcbSpend[k];
    reg := reg + IcbRegistered[k];
    wn := wn + IcbRegistered[k] * IcbNhsNeed[k];
  end;
  LondonSpendPatient := s / reg;
  LondonNhsNeed := wn / reg;
  LondonPop := 0; wn := 0;
  for i := 0 to LsoaCount - 1 do begin
    pred := ModelCoef[0];
    for j := 0 to ModelDomainCount - 1 do pred := pred + ModelCoef[j + 1] * LsoaIod[i * IodCount + ModelDomain[j]];
    LsoaModelNeed[i] := pred;
    LondonPop := LondonPop + LsoaPop[i];
    wn := wn + LsoaPop[i] * pred;
  end;
  LondonModelNeed := wn / LondonPop;

  for b := 0 to BoroughCount - 1 do begin
    BoroughPop[b] := 0; BoroughModelNeed[b] := 0; BoroughNhsNeed[b] := 0; BoroughImd[b] := 0;
    BoroughLsoas[b] := 0;
  end;
  for i := 0 to LsoaCount - 1 do begin
    k := LsoaIcb[i];
    LsoaMeasure[lmNhsNeed, i] := LsoaNhsNeed[i];
    LsoaMeasure[lmModelNeed, i] := LsoaModelNeed[i];
    LsoaMeasure[lmSpendPatient, i] := IcbSpend[k] / IcbRegistered[k];
    LsoaMeasure[lmSpendVsNeed, i] := (IcbSpend[k] / IcbRegistered[k] / LondonSpendPatient) / (LsoaModelNeed[i] / LondonModelNeed);
    LsoaMeasure[lmBeds100k, i] := Icb26Beds[Icb26Of[k]] / Icb26Pop[Icb26Of[k]] * 1e5;
    LsoaMeasure[lmOccupancy, i] := 100 * Icb26Occupied[Icb26Of[k]] / Icb26Beds[Icb26Of[k]];
    for j := 0 to IodCount - 1 do LsoaMeasure[lmIod0 + j, i] := LsoaIod[i * IodCount + j];
    b := LsoaBorough[i];
    Inc(BoroughLsoas[b]);
    BoroughPop[b] := BoroughPop[b] + LsoaPop[i];
    BoroughModelNeed[b] := BoroughModelNeed[b] + LsoaPop[i] * LsoaModelNeed[i];
    BoroughNhsNeed[b] := BoroughNhsNeed[b] + LsoaPop[i] * LsoaNhsNeed[i];
    BoroughImd[b] := BoroughImd[b] + LsoaPop[i] * LsoaIod[i * IodCount];
  end;
  for b := 0 to BoroughCount - 1 do begin
    BoroughModelNeed[b] := BoroughModelNeed[b] / BoroughPop[b];
    BoroughNhsNeed[b] := BoroughNhsNeed[b] / BoroughPop[b];
    BoroughImd[b] := BoroughImd[b] / BoroughPop[b];
  end;
end;

procedure InitMHData;
begin
  InitRegions;
  InitLondon;
end;

end.

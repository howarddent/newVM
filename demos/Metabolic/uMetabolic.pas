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

unit uMetabolic;

{*******************************************************************************

     The calculation behind the Metabolic demo: oxygen uptake, carbon
     dioxide output, respiratory quotient and metabolic rate of a
     ventilated patient from figures on the anaesthetic monitor, and the
     rise of the alveolar (end-tidal) PCO2 to expect during apnoea. No
     LCL and no newVM: plain Doubles.

     ALVEOLAR VENTILATION
       tidal volume        VT = minute volume / respiratory rate
       anatomical dead space  VD = 2.2 mL/kg (Radford's 1 mL/lb) of the
                           lesser of the actual and the predicted body
                           weight (Devine, from height and sex), so that
                           neither fat nor height alone enlarges it, plus
                           any apparatus dead space entered
       alveolar ventilation   VA = (VT - VD) x rate, taken as expired gas
                           at BTPS, as a ventilator reports it

     GAS EXCHANGE (mL/min STPD)
       The monitor's oxygen figures are taken as fractions of dry gas. The
       end-tidal PCO2 is taken as the alveolar partial pressure, so its
       dry fraction is PCO2 / (Pb - 6.27 kPa). End-tidal gas stands for
       mixed alveolar gas.
         VA(STPD, dry) = VA(BTPS) x (Pb - 6.27)/101.325 x 273.15/310.15
       The inspired alveolar volume differs from the expired by VO2 - VCO2;
       it is found from the balance of the inert gas (the Haldane
       transformation), everything that is not O2 or CO2 counting as inert:
         VAi = VAe x FA(inert) / Fi(inert)
         VO2  = VAi FiO2  - VAe FAO2
         VCO2 = VAe FACO2 - VAi FiCO2
       This needs inert gas in the mixture. Its error grows as 1/Fi(inert),
       and on 100 % oxygen VO2 cannot be found at all: below 5 % inert gas,
       or if the oxygen figures give no uptake, VO2 is instead ASSUMED from
       VCO2 at a respiratory quotient of 0.8 and marked as such. The range
       given for VO2 is what a rounding of each oxygen reading by half a
       percent would do.

     METABOLIC RATE
       Weir's abbreviated equation, kcal/day = 1.44 (3.941 VO2 + 1.106 VCO2)
       with the flows in mL/min, beside the Mifflin-St Jeor and
       Harris-Benedict predictions of the basal rate.

     EXPECTED RATE AT THIS TEMPERATURE, UNDER ANAESTHESIA
       The basal predictions are for an awake subject at 37 C. Two factors
       bring them to the patient on the table:
         temperature   Q10^((T - 37)/10) with Q10 = 2.3, about 8 % per
                       degree C of core temperature, as found in
                       anaesthetised and paralysed patients, who do not
                       shiver (an awake cold patient shivers and the rate
                       goes UP; fever in the awake adds rather more, about
                       13 % per degree)
         anaesthesia   1 - reduction/100; general anaesthesia with muscle
                       relaxation and ventilation lowers the oxygen uptake
                       by some 15 to 30 % (20 % is the starting value; enter
                       0 for an awake patient)
       The measured rate is shown against both the plain and the adjusted
       predictions. The gas exchange itself is not altered: the ventilator's
       volumes are taken as BTPS at 37 C whatever the patient's temperature.

     APNOEA
       With ventilation stopped the alveolar PCO2 first climbs to the mixed
       venous PCO2 and then rises with it as the body's stores fill:
         P(t) = P0 + dPv (1 - exp(-t/tau)) + r t
         dPv = VCO2 / (cardiac output x slope of blood's CO2 content)
         r   = VCO2 / (store capacity x weight)
       with cardiac output 3.0 L/min/m2 of body surface area, 50 mL CO2 per
       litre of blood per kPa (the physiological slope, Haldane effect
       included: about 6 mmHg venous-arterial difference at rest), tau 20 s
       and a store capacity of 6.75 mL/kg/kPa (0.9 mL/kg/mmHg, the body's
       quickly exchanging CO2 stores). A 70 kg adult making 200 mL/min then
       rises about 1.1 kPa in the first minute and 0.42 kPa (3.2 mmHg) a
       minute after, as measured in apnoeic anaesthetised patients (Eger and
       Severinghaus 1961; Stock et al. 1989: 12 mmHg then 3.4 mmHg/min).

     Every figure assumes a steady state: a stable end-tidal CO2 at constant
     ventilation for some minutes. An estimate for teaching, not a
     measurement.

*******************************************************************************}

{$mode objfpc}{$H+}

interface

uses
  Classes, SysUtils, Math;

const
  KPaPerMmHg = 0.1333224;
  WaterVapour37 = 6.275;       // kPa, saturated at 37 C
  DeadSpacePerKg = 2.2;        // mL/kg
  AssumedRQ = 0.8;
  MinInert = 0.05;             // least inert fraction for the Haldane transformation
  O2Rounding = 0.005;          // half a percent on each oxygen reading
  CardiacIndex = 3.0;          // L/min/m2
  BloodCO2Slope = 50.0;        // mL CO2 / L blood / kPa
  CO2StorePerKg = 6.75;        // mL CO2 / kg / kPa
  ApnoeaTau = 20.0 / 60.0;     // min
  MetabolicQ10 = 2.3;          // about 8 % per degree C, no shivering
  NormalTempC = 37.0;
  DefaultAnaesReduction = 20.0;// percent, general anaesthesia

type
  TSex = (sxMale, sxFemale);

  TMetInput = record
    Sex: TSex;
    AgeYr, WeightKg, HeightCm: Double;
    MinuteVolume: Double;      // L/min
    RespRate: Double;          // /min
    ApparatusDeadSpace: Double;// mL
    FiO2, EtO2: Double;        // percent
    EtCO2, FiCO2: Double;      // kPa
    Barometric: Double;        // kPa
    ApnoeaMin: Double;
    CoreTempC: Double;         // core body temperature
    AnaesReduction: Double;    // percent fall in metabolic rate under anaesthesia; 0 awake
  end;

  TMetResult = record
    Ok: Boolean;
    Error: string;
    Warnings: string;          // one per line
    PredictedWeight, BMI, BSA: Double;
    DeadSpaceMl, TidalMl, AlvTidalMl: Double;
    AlvVent: Double;           // L/min BTPS
    StpdFactor: Double;
    VCO2, VO2: Double;         // mL/min STPD
    VO2Lo, VO2Hi: Double;
    VO2Measured: Boolean;      // False: assumed from VCO2 at AssumedRQ
    RQ: Double;
    KcalDay, Watts: Double;
    MifflinKcal, HarrisKcal: Double;
    TempFactor, AnaesFactor: Double;   // on the basal predictions
    ExpectedFactor: Double;            // their product
    CardiacOutput: Double;     // L/min, assumed
    VenousStep: Double;        // kPa
    RiseRate: Double;          // kPa/min
  end;

function DefaultInput: TMetInput;
function Calculate(const Inp: TMetInput): TMetResult;
// Alveolar PCO2 (kPa) after TMin minutes of apnoea.
function ApnoeaPCO2(const Inp: TMetInput; const R: TMetResult; TMin: Double): Double;
procedure Describe(const Inp: TMetInput; const R: TMetResult; UseMmHg: Boolean;
  Lines: TStrings);
function PressureText(KPa: Double; UseMmHg: Boolean): string;

implementation

var
  FS: TFormatSettings;

function Fmt(V: Double; Digits: Integer): string;
begin
  Result := FloatToStrF(V, ffFixed, 15, Digits, FS);
end;

function PressureText(KPa: Double; UseMmHg: Boolean): string;
begin
  if UseMmHg then
    Result := Fmt(KPa / KPaPerMmHg, 1) + ' mmHg'
  else
    Result := Fmt(KPa, 2) + ' kPa';
end;

function DefaultInput: TMetInput;
begin
  Result.Sex := sxMale;
  Result.AgeYr := 50;
  Result.WeightKg := 75;
  Result.HeightCm := 175;
  Result.MinuteVolume := 6.0;
  Result.RespRate := 12;
  Result.ApparatusDeadSpace := 0;
  Result.FiO2 := 50;
  Result.EtO2 := 44;
  Result.EtCO2 := 5.0;
  Result.FiCO2 := 0;
  Result.Barometric := 101.3;
  Result.ApnoeaMin := 5;
  Result.CoreTempC := NormalTempC;
  Result.AnaesReduction := DefaultAnaesReduction;
end;

procedure Warn(var R: TMetResult; const S: string);
begin
  if R.Warnings <> '' then R.Warnings := R.Warnings + LineEnding;
  R.Warnings := R.Warnings + S;
end;

function Calculate(const Inp: TMetInput): TMetResult;
var
  HeightM, DryP, VAstpd, FiO2, FAO2, FACO2, FiCO2, FiN, Base: Double;

  // inspired alveolar volume over expired, from the inert gas balance
  function InspOverExp(AFiO2, AFAO2: Double): Double;
  begin
    Result := (1 - AFAO2 - FACO2) / (1 - AFiO2 - FiCO2);
  end;

  function VO2Of(AFiO2, AFAO2: Double): Double;
  begin
    Result := VAstpd * (AFiO2 * InspOverExp(AFiO2, AFAO2) - AFAO2);
  end;

begin
  Result := Default(TMetResult);

  if (Inp.WeightKg <= 0) or (Inp.HeightCm <= 0) or (Inp.RespRate <= 0)
    or (Inp.MinuteVolume <= 0) then
  begin
    Result.Error := 'Weight, height, minute volume and respiratory rate must all be above zero.';
    Exit;
  end;
  DryP := Inp.Barometric - WaterVapour37;
  if DryP <= 0 then
  begin
    Result.Error := 'Barometric pressure is below the vapour pressure of water.';
    Exit;
  end;
  if (Inp.AnaesReduction < 0) or (Inp.AnaesReduction >= 100) then
  begin
    Result.Error := 'The reduction for anaesthesia must be from 0 to below 100 %.';
    Exit;
  end;

  // body size
  HeightM := Inp.HeightCm / 100;
  if Inp.Sex = sxMale then Base := 50.0 else Base := 45.5;
  Result.PredictedWeight := Max(Base + 0.91 * (Inp.HeightCm - 152.4), 20.0);
  Result.BMI := Inp.WeightKg / Sqr(HeightM);
  Result.BSA := 0.007184 * Power(Inp.WeightKg, 0.425) * Power(Inp.HeightCm, 0.725);

  // alveolar ventilation
  Result.TidalMl := 1000 * Inp.MinuteVolume / Inp.RespRate;
  Result.DeadSpaceMl := DeadSpacePerKg * Min(Inp.WeightKg, Result.PredictedWeight)
    + Inp.ApparatusDeadSpace;
  Result.AlvTidalMl := Result.TidalMl - Result.DeadSpaceMl;
  if Result.AlvTidalMl <= 0 then
  begin
    Result.Error := Format('The tidal volume (%.0f mL) is no larger than the estimated '
      + 'dead space (%.0f mL): no alveolar ventilation.',
      [Result.TidalMl, Result.DeadSpaceMl]);
    Exit;
  end;
  Result.AlvVent := Result.AlvTidalMl * Inp.RespRate / 1000;
  Result.StpdFactor := DryP / 101.325 * 273.15 / 310.15;
  VAstpd := 1000 * Result.AlvVent * Result.StpdFactor;   // mL/min, dry

  // gas fractions of dry gas
  FiO2 := Inp.FiO2 / 100;
  FAO2 := Inp.EtO2 / 100;
  FACO2 := Inp.EtCO2 / DryP;
  FiCO2 := Inp.FiCO2 / DryP;
  if (FACO2 <= FiCO2) then
  begin
    Result.Error := 'The end-tidal CO2 must be above the inspired CO2.';
    Exit;
  end;
  if FiO2 + FiCO2 > 1 then
  begin
    Result.Error := 'Inspired oxygen and CO2 add up to more than 100 %.';
    Exit;
  end;
  if FAO2 + FACO2 > 1 then
  begin
    Result.Error := 'End-tidal oxygen and CO2 add up to more than 100 %.';
    Exit;
  end;

  FiN := 1 - FiO2 - FiCO2;
  Result.VO2Measured := FiN >= MinInert;
  if Result.VO2Measured then
  begin
    Result.VCO2 := VAstpd * (FACO2 - FiCO2 * InspOverExp(FiO2, FAO2));
    Result.VO2 := VO2Of(FiO2, FAO2);
    Result.VO2Lo := VO2Of(FiO2 - O2Rounding, FAO2 + O2Rounding);
    Result.VO2Hi := VO2Of(Min(FiO2 + O2Rounding, 1 - FiCO2 - MinInert / 2),
      Max(FAO2 - O2Rounding, 0));
    if Result.VO2 <= 0 then
    begin
      Result.VO2Measured := False;
      Warn(Result, 'The oxygen readings give no oxygen uptake: the end-tidal oxygen '
        + 'is too close to (or above) the inspired.');
    end
    else if FiN < 0.2 then
      Warn(Result, Format('Only %.0f %% of the inspired gas is inert, so the oxygen '
        + 'uptake is very sensitive to the oxygen readings.', [100 * FiN]));
  end
  else
  begin
    Result.VCO2 := VAstpd * (FACO2 - FiCO2);
    Warn(Result, 'Too little inert gas in the inspired mixture to find the oxygen '
      + 'uptake from the inspired and end-tidal oxygen (it cannot be found on 100 % oxygen).');
  end;
  if not Result.VO2Measured then
  begin
    Result.VO2 := Result.VCO2 / AssumedRQ;
    Result.VO2Lo := Result.VO2;
    Result.VO2Hi := Result.VO2;
    Warn(Result, Format('Oxygen uptake ASSUMED from the CO2 output at a respiratory '
      + 'quotient of %.1f.', [AssumedRQ]));
  end;
  Result.RQ := Result.VCO2 / Result.VO2;
  if Result.VO2Measured and ((Result.RQ < 0.67) or (Result.RQ > 1.3)) then
    Warn(Result, Format('A respiratory quotient of %.2f is outside the range of '
      + 'metabolism (0.7 to 1.0, a little above when over-fed): not a steady state, '
      + 'or the oxygen readings or the dead space are out.', [Result.RQ]));
  if Result.AlvTidalMl < 0.4 * Result.TidalMl then
    Warn(Result, 'Less than 40 % of each breath reaches the alveoli: the result '
      + 'leans heavily on the dead space estimate.');

  // metabolic rate
  Result.KcalDay := 1.44 * (3.941 * Result.VO2 + 1.106 * Result.VCO2);
  Result.Watts := Result.KcalDay * 4184 / 86400;
  if Inp.Sex = sxMale then
  begin
    Result.MifflinKcal := 10 * Inp.WeightKg + 6.25 * Inp.HeightCm - 5 * Inp.AgeYr + 5;
    Result.HarrisKcal := 66.473 + 13.7516 * Inp.WeightKg + 5.0033 * Inp.HeightCm
      - 6.755 * Inp.AgeYr;
  end
  else
  begin
    Result.MifflinKcal := 10 * Inp.WeightKg + 6.25 * Inp.HeightCm - 5 * Inp.AgeYr - 161;
    Result.HarrisKcal := 655.0955 + 9.5634 * Inp.WeightKg + 1.8496 * Inp.HeightCm
      - 4.6756 * Inp.AgeYr;
  end;

  // what to expect of this patient: colder (or hotter) and anaesthetised
  Result.TempFactor := Power(MetabolicQ10, (Inp.CoreTempC - NormalTempC) / 10);
  Result.AnaesFactor := 1 - Inp.AnaesReduction / 100;
  Result.ExpectedFactor := Result.TempFactor * Result.AnaesFactor;
  if (Inp.CoreTempC < 36) and (Inp.AnaesReduction = 0) then
    Warn(Result, 'The temperature factor assumes no shivering: an awake patient '
      + 'this cold shivers, and the metabolic rate rises instead.');

  // apnoea
  Result.CardiacOutput := CardiacIndex * Result.BSA;
  Result.VenousStep := Result.VCO2 / (Result.CardiacOutput * BloodCO2Slope);
  Result.RiseRate := Result.VCO2 / (CO2StorePerKg * Inp.WeightKg);
  Result.Ok := True;
end;

function ApnoeaPCO2(const Inp: TMetInput; const R: TMetResult; TMin: Double): Double;
begin
  Result := Inp.EtCO2 + R.VenousStep * (1 - Exp(-TMin / ApnoeaTau)) + R.RiseRate * TMin;
end;

procedure Describe(const Inp: TMetInput; const R: TMetResult; UseMmHg: Boolean;
  Lines: TStrings);
var
  W: TStringList;
  i, n: Integer;
  t: Double;
  S: string;

  procedure Row(const AName, AValue: string);
  begin
    Lines.Add(Format('  %-28s %s', [AName, AValue]));
  end;

  procedure ApnoeaRow(TMin: Double);
  var
    P: Double;
  begin
    P := ApnoeaPCO2(Inp, R, TMin);
    Lines.Add(Format('  %6s min   %-12s (+%s)', [Fmt(TMin, 1),
      PressureText(P, UseMmHg), PressureText(P - Inp.EtCO2, UseMmHg)]));
  end;

begin
  if not R.Ok then
  begin
    Lines.Add('Cannot calculate:');
    Lines.Add('  ' + R.Error);
    Exit;
  end;

  Lines.Add('--- Patient');
  Row('Body mass index', Fmt(R.BMI, 1) + ' kg/m2');
  Row('Predicted body weight', Fmt(R.PredictedWeight, 1) + ' kg');
  Row('Body surface area', Fmt(R.BSA, 2) + ' m2');

  Lines.Add('');
  Lines.Add('--- Alveolar ventilation');
  Row('Tidal volume', Fmt(R.TidalMl, 0) + ' mL');
  Row('Dead space (estimated)', Fmt(R.DeadSpaceMl, 0) + ' mL  ('
    + Fmt(100 * R.DeadSpaceMl / R.TidalMl, 0) + ' % of the breath)');
  Row('Alveolar tidal volume', Fmt(R.AlvTidalMl, 0) + ' mL');
  Row('Alveolar minute volume', Fmt(R.AlvVent, 2) + ' L/min BTPS  ('
    + Fmt(R.AlvVent * R.StpdFactor, 2) + ' STPD)');

  Lines.Add('');
  Lines.Add('--- Gas exchange (STPD)');
  Row('CO2 output, VCO2', Fmt(R.VCO2, 0) + ' mL/min  ('
    + Fmt(R.VCO2 / Inp.WeightKg, 2) + ' mL/kg/min)');
  if R.VO2Measured then
  begin
    Row('O2 uptake, VO2', Fmt(R.VO2, 0) + ' mL/min  ('
      + Fmt(R.VO2 / Inp.WeightKg, 2) + ' mL/kg/min, '
      + Fmt(R.VO2 / R.BSA, 0) + ' mL/min/m2)');
    Row('  if O2 readings +-0.5 %', Fmt(R.VO2Lo, 0) + ' to ' + Fmt(R.VO2Hi, 0) + ' mL/min');
    Row('Respiratory quotient', Fmt(R.RQ, 2) + '  (' + Fmt(R.VCO2 / R.VO2Hi, 2)
      + ' to ' + Fmt(R.VCO2 / Max(R.VO2Lo, 1e-9), 2) + ')');
  end
  else
  begin
    Row('O2 uptake, VO2', Fmt(R.VO2, 0) + ' mL/min  ASSUMED, not measured');
    Row('Respiratory quotient', Fmt(R.RQ, 2) + '  assumed');
  end;

  Lines.Add('');
  Lines.Add('--- Metabolic rate (Weir)');
  Row('Energy expenditure', Fmt(R.KcalDay, 0) + ' kcal/day  ('
    + Fmt(R.KcalDay / Inp.WeightKg, 1) + ' kcal/kg/day)');
  Row('', Fmt(R.Watts, 0) + ' W  (' + Fmt(R.Watts / R.BSA, 0) + ' W/m2)');
  Row('Predicted basal, Mifflin', Fmt(R.MifflinKcal, 0) + ' kcal/day  (measured is '
    + Fmt(100 * R.KcalDay / R.MifflinKcal, 0) + ' %)');
  Row('Predicted basal, Harris-B.', Fmt(R.HarrisKcal, 0) + ' kcal/day  (measured is '
    + Fmt(100 * R.KcalDay / R.HarrisKcal, 0) + ' %)');
  Row('Adjusted for', Fmt(Inp.CoreTempC, 1) + ' C: x' + Fmt(R.TempFactor, 2)
    + ';  anaesthesia (-' + Fmt(Inp.AnaesReduction, 0) + ' %): x' + Fmt(R.AnaesFactor, 2)
    + ';  together x' + Fmt(R.ExpectedFactor, 2));
  Row('Expected, Mifflin', Fmt(R.MifflinKcal * R.ExpectedFactor, 0)
    + ' kcal/day  (measured is '
    + Fmt(100 * R.KcalDay / (R.MifflinKcal * R.ExpectedFactor), 0) + ' %)');
  Row('Expected, Harris-B.', Fmt(R.HarrisKcal * R.ExpectedFactor, 0)
    + ' kcal/day  (measured is '
    + Fmt(100 * R.KcalDay / (R.HarrisKcal * R.ExpectedFactor), 0) + ' %)');

  Lines.Add('');
  Lines.Add('--- Apnoea: estimated alveolar (end-tidal) PCO2');
  Row('Start', PressureText(Inp.EtCO2, UseMmHg));
  Row('Rise to mixed venous', PressureText(R.VenousStep, UseMmHg)
    + '  over the first minute');
  Row('Then', PressureText(R.RiseRate, UseMmHg) + ' per minute');
  Row('Assumed cardiac output', Fmt(R.CardiacOutput, 1) + ' L/min');
  Lines.Add('');
  ApnoeaRow(0.5);
  n := Min(Trunc(Inp.ApnoeaMin + 1e-9), 30);
  for i := 1 to n do
    ApnoeaRow(i);
  t := Inp.ApnoeaMin;
  if (t > 0.5) and (Abs(t - n) > 1e-6) then
    ApnoeaRow(t);

  if R.Warnings <> '' then
  begin
    Lines.Add('');
    Lines.Add('--- Cautions');
    W := TStringList.Create;
    try
      W.Text := R.Warnings;
      for S in W do
        Lines.Add('  ' + S);
    finally
      W.Free;
    end;
  end;

  Lines.Add('');
  Lines.Add('Assumes a steady state, end-tidal gas equal to mixed');
  Lines.Add('alveolar gas, and minute volume as expired gas at BTPS.');
  Lines.Add('An estimate for teaching, not a measurement.');
end;

initialization
  FS := DefaultFormatSettings;
  FS.DecimalSeparator := '.';
  FS.ThousandSeparator := #0;

end.

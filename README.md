# MotorSense: Every Motor, Its Own Meter

Sensorless adaptive observers that estimate the torque, speed, losses and pumped water of SME motors and pumps from the supply voltage and current alone, then act on the drive to cut the loss.

Yuva Yodha × Schneider Electric Hackathon, Problem Statement 4 (Smart Manufacturing), prototype phase.
Team lead: Sowmya S, M.S. Electrical Engineering, IIT Madras.

## What is in this repository

| File | What it does |
|---|---|
| `matlab/MotorSense_IPMSM_v2.m` | Builds the Simulink model `MotorSense_IPMSM_model_v2.slx`, runs it and prints the loss table. IPMSM-2 (the low-loss, low-cost machine), four rows: A Id* = 0 + encoder, B MTPA-ME + encoder, C Id* = 0 + observer, D MTPA-ME + observer (MotorSense). |
| `matlab/MotorSense_IM_v2.m` | Builds `MotorSense_IM_model_v2.slx`: induction motor on a V/f drive. Row A without the observer (rated flux), Row B with the MotorSense observer (adaptive full-order observer + adaptive ESO), flux ratio and slip compensation. |
| `matlab/MotorSense_Pumps.m` | Plain MATLAB. Solar pump with the same IPMSM on real seasonal sun (Coimbatore); grid farm pump energy per hectare; motor and pump data from two published SME audits. |
| `results/` | Comparison figures produced by the three files. |
| `docs/` | Architecture diagram; design artifacts (dashboard, WhatsApp/voice/controller mockups, data model, sensor kit, service design). |
| `data/results_summary.json` | The numbers used in the deck and the form. |

## How to run (MATLAB R2020b or newer with Simulink)

```matlab
bdclose all; clear all
R = MotorSense_IPMSM_v2;   % 2-6 min: builds, opens and runs the model, prints the table
R = MotorSense_IM_v2;      % 3-8 min
R = MotorSense_Pumps;      % < 1 min, no Simulink needed
```

Without Simulink: `R = MotorSense_IPMSM_v2('script')` and `R = MotorSense_IM_v2('script')` run the same block code as a plain loop.

## Results you should see

IPMSM-2, motor loss (W):

| Row | 50% load, 500 rpm | 100% load, 500 rpm | 100% load, 1000 rpm |
|---|---|---|---|
| A Id* = 0 + encoder | 55.6 | 186.1 | 233.4 |
| B MTPA-ME + encoder | 52.4 | 155.3 | 194.9 |
| C Id* = 0 + observer | 55.9 | 188.2 | 235.6 |
| D MotorSense | 52.5 | 155.4 | 194.9 (−16.5%) |

Induction motor, motor loss (W): 20% load 150 rad/s 7,725 → 4,717 (−38.9%); 20% load 100 rad/s 4,790 → 3,235 (−32.5%); 50% load 10,432 → 9,915 (−5.0%); full load 20,533 → 20,629 (flux stays rated).

Pumps (`MotorSense_Pumps.m`):
- Solar pump, 1.2 kWp, Coimbatore: 16,019 → 16,376 m³ of water a year (+2.2%), motor loss 464 → 424 kWh/yr.
- Grid farm pump, 5 HP, vegetables at 500 mm, 30 m head: 1,481 → 933 kWh per hectare-crop once the pump MotorSense flags is fixed (BEE AgDSM: −37%).
- Indore food unit (BEE audit): 82.06 kW of motors draw 56.87 kW; three of five motors run near half load.
- Surat textile unit: transfer pump 3 is 23% wire-to-water against 32–34% for the others.

## Method sources

1. Y. Yu et al., Deadbeat-direct torque and flux control for speed-sensorless induction motor drives using an adaptive full-order observer, IEEE PRECEDE 2021.
2. Y. Zuo et al., An adaptive active disturbance rejection control strategy for speed-sensorless induction motor drives, IEEE Trans. Transp. Electrif., 2022.
3. X. Zou et al., Sensorless control of PMSM based on an adaptive exponential reaching-law sliding-mode observer, IEEE SLED 2025.

## Data sources

BEE baseline energy audit, Rama Agro Industries, Indore food cluster (DESL, 2015) · Vyas and Bhale, ICAER 2013 (Surat textile pumps) · BEE/EESL AgDSM (IEA policy database) · PeerJ 2023 (21 million pumps, 187 TWh) · Kerala Energy Management Centre pump study (27.6%) · MNRE solar pump specifications · PM-KUSUM progress (MNRE, 2026) · profilesolar.com (NASA POWER), Coimbatore · FAO indicative crop water needs · CEA CO₂ baseline database.

## Limits

All motor results are simulation (average inverter, plant Rs +20%, 1% sensor noise). Pump results are calculations on published field data. The next step is a TMS320F28379D bench against a torque transducer (IEC 60034-2-1).

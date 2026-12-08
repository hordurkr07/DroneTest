# Power and flight time

Mission-level energy model: a full search flight is simulated in 0.5 s steps, from arming and takeoff
through a lawnmower search, return home and landing. It covers propeller and motor operating points,
forward-flight aerodynamics, battery voltage sag and cold-temperature derating.

**Baseline:** 6S2P Li-ion 9000 mAh (Molicel P45B), 1848 g take-off mass, 5 °C, 4 m/s wind, search at
30 m and 6 m/s over a 400 × 400 m area, return home at 30 % charge.

| | |
|---|---|
| Flight time | **24.8 min** |
| Search time | **23.6 min** (8.5 km of search track) |
| Hover | 336 W, 15.4 A, 10,800 rpm, 40 % throttle |
| Search (6 m/s) | 295 W, 13.5 A |
| Full throttle | 115 A, 2.0 kW (pack rated 90 A continuous) |
| Thrust-to-weight | 3.4 |
| Lowest voltage | 20.2 V (3.37 V/cell) |
| Energy used | 124 Wh |

![One flight](images/flight.png)

## Temperature and wind

![Temperature and wind](images/temperature_wind.png)

* **Cold** is the main limit: search time drops from 27.4 min at 20 °C to 18.4 min at −15 °C (usable
  capacity 9.0 → 5.9 Ah, plus higher internal resistance). Packs are kept warm until takeoff.
* **Wind** up to about 10 m/s slightly *increases* endurance: forward flight needs less power than
  hover (translational lift). Above that, drag dominates and the return leg into a headwind costs more.
  Gusts and turbulence are not modelled.

## Power budget

![Power breakdown](images/power_breakdown.png)

The motors take 96 % of the power. The Pi 5, both cameras and the servo add 9.2 W, and the FC, GPS
and receiver add 2.6 W. Together the electronics cost about 1 minute of search time.

## Battery choice

![Batteries](images/batteries.png)

The Li-ion pack gives 55 % more search time than the heaviest LiPo option, for 130 g more. Li-ion's
lower current rating is not a problem here: the search draws 13–16 A against a 90 A rating. Short
full-throttle bursts (115 A) exceed it and are kept to a few seconds.

## Mass budget

| Item | g |
|---|---|
| Printed frame (PETG + TPU feet and latch) | 441 |
| Screws, nuts, standoffs | 30 |
| Motors ×4 | 220 |
| Propellers ×4 | 48 |
| SpeedyBee 55 A 4-in-1 ESC | 14 |
| SpeedyBee F405 V4 flight controller | 9 |
| Raspberry Pi 5 + Active Cooler | 67 |
| Camera Module 3 Wide | 4 |
| Topdon TC001 thermal camera | 30 |
| Tilt servo | 12 |
| GPS + compass (M10Q-5883) | 12 |
| Receiver + antenna | 4 |
| 5 V regulator | 3 |
| Capacitor | 6 |
| Wires, XT60, USB cable | 45 |
| Backup strap | 8 |
| Strobe | 15 |
| Battery (6S2P P45B) | 880 |
| **Total** | **1848** |

## Hand check (hover, 5 °C)

| | |
|---|---|
| Ideal (momentum theory) rotor power, T^1.5 / √(2ρA) | 154 W |
| Shaft power from the prop coefficients | 264 W → figure of merit 0.58 |
| Electrical power, motors + ESC | 324 W → drive efficiency 82 % |

A figure of merit around 0.5–0.65 is typical for small propellers, so the prop data is consistent
with momentum theory.

## Model

* **Propeller:** static Ct = 0.11, Cp = 0.05 for a 7×4 prop.
* **Motor:** 1300 KV, 0.055 Ω, 0.8 A no-load. ESC efficiency 95 %.
* **Forward flight:** momentum theory with Glauert's induced-velocity correction, plus body drag with
  CdA = 0.02 m². Climb is handled with momentum theory. The search legs average over upwind,
  downwind and crosswind headings; the return home assumes a headwind.
* **Battery:** open-circuit voltage from a Li-ion discharge curve, minus I·R sag (36 mΩ pack + 4 mΩ
  leads). Below 20 °C, resistance rises 4 % and usable capacity falls 1 % per °C.
* **Electronics:** Pi 5 7.5 W, cameras 0.4 + 0.35 W, servo 0.4 W, FC/GPS/RX on their own rail, with
  regulator losses.

It's a planning model; expect it to be within 10–20 % of real flights. Once the drone flies, the
coefficients get calibrated against ArduPilot logs (current, voltage, rpm).

## Files

* [`power_model.mjs`](power_model.mjs): the model (the same code that runs in the 3D viewer).
* [`run_power.mjs`](run_power.mjs): runs every scenario above and writes [`results.json`](results.json).
  Run it with `node run_power.mjs`.

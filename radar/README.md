# Radar cross section (RCS)

How big the drone looks to a radar, computed from the CAD model with physical optics. RCS is given
in dBsm: 0 dBsm = 1 m², and every −10 dBsm is ten times smaller.

![X band polar plots](images/polar_x_band.png)

## Results

Average (all directions around the drone) / typical (median), in dBsm. The radar angle is how far
the radar is below the drone, looking up at it.

| Band | 0° (level) | 5° | 15° | 30° | 60° |
|---|---|---|---|---|---|
| L 1.3 GHz | −22.9 / −26.1 | −23.1 / −27.0 | −23.3 / −27.4 | −23.0 / −24.5 | −19.2 / −20.9 |
| S 3 GHz | −19.5 / −22.9 | −19.8 / −23.2 | −20.3 / −21.4 | −21.6 / −23.2 | −17.5 / −18.5 |
| **X 10 GHz** | **−14.7 / −17.6** | **−15.4 / −19.0** | **−19.7 / −20.8** | **−22.2 / −25.3** | **−24.6 / −26.2** |
| Ku 16 GHz | −13.2 / −15.7 | −14.6 / −18.1 | −17.4 / −20.7 | −17.5 / −24.6 | −14.8 / −20.8 |
| Ka 35 GHz | −10.2 / −14.9 | −15.4 / −17.4 | −19.9 / −25.1 | −23.3 / −26.7 | −22.7 / −25.9 |
| W 77 GHz | −4.8 / −10.4 | −15.7 / −19.4 | −16.9 / −23.1 | −23.5 / −28.3 | −22.8 / −27.5 |

Drone as it flies: propellers on, FPV add-on off, camera pod at 45°.

**The radar angle matters more than the band.** With the radar level with the drone, the flat vertical
faces of the battery tray, circuit boards and plates face it squarely and give bright flashes (the spikes
in the plots). From 30° below, those faces no longer point at the radar and the X-band average drops by
7.5 dB, from −14.7 to −22.2 dBsm. A ground radar looking up at a drone in the air sees the lower, rounder
pattern.

![All bands](images/polar_all_bands.png)

## Where the echo comes from

Share of the average echo power, radar 15° below:

| Part | X band (10 GHz) | W band (77 GHz) |
|---|---|---|
| Printed frame (PETG) | 26 % | 19 % |
| Motors | 25 % | 3 % |
| Electronics (FC, ESC, Pi, GPS, receiver) | 18 % | 4 % |
| Battery (12 round 21700 cells) | 16 % | 36 % |
| Wires | 11 % | 37 % |
| Camera pod | 3 % | 1 % |
| Propellers | 0 % | 0 % |

![Echo on the 3D model](images/echo_3d.png)

At X band no single part dominates, so hiding one does little: wrapping the battery in radar-absorbing
material (−15 dB) lowers the average by only 0.6 dB. Printed plastic is not invisible to radar either:
a 2 mm PETG wall reflects about 31 % of the wave amplitude at 10 GHz (5 % at 1.3 GHz).

## Compared with real drones

![Comparison](images/compare.png)

At X band this drone looks about as big to a radar as a large bird, and at the small end of measured
consumer drones. Detection range scales with the 4th root of the RCS, so the RCS has to drop 16 times to
halve the range at which a radar sees it.

Sources:
1. Semkin et al., *Analyzing Radar Cross Section Signatures of Diverse Drone Models at mmWave Frequencies*, IEEE Access 2020 ([link](https://par.nsf.gov/servlets/purl/10379104)): typical drones −15 to −20 dBsm at X band.
2. Ezuma et al., *Compact-Range RCS Measurements and Modeling of Small Drones at 15 GHz and 25 GHz* ([link](https://arxiv.org/pdf/1911.05926)): DJI Phantom 4 Pro −15.0 dBsm average at 15 GHz.
3. TNO report on birds as radar targets, 1996 ([link](https://apps.dtic.mil/sti/pdfs/ADA321060.pdf)): about −20 dBsm for large birds at 10 GHz.

## Validation

Before running the drone, the code was checked against shapes with exact answers:

![Plate validation](images/validation_plate.png)

| Test (10 GHz) | This code | Exact |
|---|---|---|
| 10 × 10 cm metal plate, head-on | 1.3982 m² | 1.3982 m² (4πA²/λ²) |
| Same plate, −30° to +30° | within 0.26 dB everywhere above −40 dBsm | sinc² pattern |
| Metal sphere, r = 10 cm | 0.0328 m² | 0.0314 m² (πr²), 0.2 dB |
| Plate hidden behind a bigger plate | 0 | 0 |

## Method and limits

* **Physical optics:** every triangle of the CAD model that faces the radar reflects according to its
  area, angle and material. All the reflections are added with their phases, which is why the plots are
  spiky. The phase integral over each triangle is computed exactly, so large flat faces are correct at
  any frequency.
* **Shadowing:** triangles hidden behind metal (seen from the radar) are left out, found by ray tracing
  (Embree). Plastic does not hide anything behind it.
* **Materials:**
  * Metal (motors, battery cells, circuit boards, cameras, connectors, wires) reflects fully.
  * GPS, servo and strobe are partly plastic and count as 40–60 %.
  * Printed PETG is a 2 mm dielectric wall (εr = 2.7, tan δ = 0.01).
* **Directions:** 360 directions (1° steps) × 5 radar angles × 6 bands × 3 camera-pod angles.
* **Limits:**
  * At L and S band the drone is only a few wavelengths across, so physical optics is rough there (about
    ±3–5 dB).
  * Edge diffraction, multiple bounces between parts and the spinning propellers (micro-Doppler) are not
    included.
  * Without a measurement in a radar test chamber, treat these as estimates within a few dB.

All numbers are in [`results.json`](results.json). The code is [`rcs.py`](rcs.py):
* `python rcs.py test` runs the validation checks.
* `python rcs.py` computes the drone from the parts made by
  [`../../source/build_drone.py`](../../source/build_drone.py), in about 3 minutes.

It needs `numpy`, `trimesh` and `embreex`.

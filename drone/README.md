# Drone: 3D model

7-inch quadcopter with a 3D-printed PETG frame, a tilting colour + thermal camera pod (30-90° down),
a slide-in 6S2P Li-ion battery tray, PETG landing legs with TPU feet and a GPS mast.
About 1.82 kg ready to fly, 441 g of it printed parts. Units are millimetres; +X is forward (nose),
+Y left, +Z up.

## Folders
| folder | what it is | open it with |
|---|---|---|
| `print/` | one STL per printed part, ready for the slicer | PrusaSlicer, Bambu Studio, Cura |
| `cad/` | the same parts as STEP (exact geometry, editable) | Fusion, FreeCAD, Onshape, SolidWorks |
| `assembly/drone_assembly.glb` | the whole drone in colour, wires included | Windows 3D Viewer, Blender, any glTF viewer |
| `assembly/drone_assembly.stl` | the whole drone in one STL (GitHub shows it in 3D in the browser) | anything |
| `assembly/parts/` | every part (printed and bought) in its assembled position, incl. the optional FPV add-on | CAD / Blender |
| `source/` | the Python (CadQuery) script that generates everything | see below |
| `specs.json` | masses, sizes, balance point, ground clearance | |

## Print list
| part | qty | material | g each | how to print |
|---|---|---|---|---|
| lower_plate | 1 | PETG | 43 | flat on the bed, nut pockets up, no supports |
| upper_plate | 1 | PETG | 41 | flat on the bed, nut pockets up, no supports |
| arm | 4 | PETG | 33 | flat side down, 4 walls, 15% gyroid |
| leg | 4 | PETG | 14 | on its side (blade flat) so layers run along the blade, 4 walls |
| foot | 4 | TPU 95A | 3 | sole on the bed, 3 walls, 20% infill, glue onto the leg |
| canopy | 1 | PETG | 45 | upside down; rain lips need small (tree) supports |
| gps_mast | 1 | PETG | 11 | base on the bed, 4 walls |
| gps_pod | 1 | PETG | 5 | base on the bed |
| pod_mount | 1 | PETG | 16 | flange on the bed, cheeks up, no supports |
| camera_cradle | 1 | PETG | 10 | back plate on the bed; the rain hood needs a small support |
| battery_tray | 1 | PETG | 69 | upside down, 4 walls; XT60 holder needs a small support |
| battery_latch | 1 | TPU 95A | 2 | flat base on the bed |

## Regenerating the model
```bash
cd source
pip install -r requirements.txt
python build_drone.py          # about 1.5 minutes; writes ../build/ (STL, STEP, report)
```
All dimensions are parameters at the top of `build_drone.py`.

# 04B — 19-Hole Injector Plate 3D CAD (`.STL`) & Steady-State Thermal Analysis

![19-Hole Injector Plate 3D STL & Thermal Comparison](results/injector_plate_thermal_study.png)

## What Is This?
Bonus companion to Project 4's regenerative cooling jacket: a **watertight 3D impinging-style injector faceplate** sized directly to Project 2's **`5 kN @ 30 bar LOX/LCH4`** chamber (`Dc = 75.63 mm`, `t = 12.0 mm`, `ΔP = 6.0 bar = 20% of Pc`, `Cd = 0.70`):
- **LOX ring (outer):** `12 × Ø2.44 mm` orifices (`V = 22.7 m/s`, `1.452 kg/s`)
- **LCH4 ring (inner):** `6 × Ø2.55 mm` orifices (`V = 37.3 m/s`, `0.484 kg/s`)
- **Central pilot/igniter port:** `1 × Ø5.00 mm`

## 3D Steady-State Thermal Results (`8,800` cells, `q'' = 4.2 MW/m²`)
| Alloy | `k` [W/m·K] | Limit [K] | Peak Hot Face [K] | Avg Hot Face [K] | Margin [K] | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Inconel 718** | 19 | 1000 | **`2,150.9 K`** | `1,705.4 K` | `-1,150.9 K` | **OVERHEAT** |
| **CuCrZr** | 320 | 850 | **`392.3 K`** | `367.2 K` | **`+457.7 K`** | **SAFE** |
| **GRCop-42** | 310 | 950 | **`396.1 K`** | `370.3 K` | **`+553.9 K`** | **SAFE (Best)** |

## Open in ParaView / CAD (3 Clicks)
- **Raw 3D CAD (`.STL`):** Open [`injector_plate_3d.stl`](injector_plate_3d.stl) (`3,672 triangles`, watertight) in **ParaView**, **Windows 3D Viewer**, **Fusion 360**, **Onshape**, or **FreeCAD**.
- **3D Glowing Temperature Field in ParaView:**
  1. `File → Open…` → select [`injector_thermal_cucrzr.vtk`](injector_thermal_cucrzr.vtk) (or [`injector_thermal_inconel.vtk`](injector_thermal_inconel.vtk)) → **`Apply`**.
  2. Color dropdown: pick **`Temperature_K`**.
  3. Drag to rotate in 3D and inspect the cold cryo rings around all 19 drilled holes vs. the hot outer rim!

## How to Reproduce
```bash
python build_3d_injector_stl_and_heat_check.py
```

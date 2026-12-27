# How Project 5 Works — The Complete 8th-Grader Guide
Project: `05-axial-blade-aero-structural` (Axial Compressor Blade Aero-Structural Study)

> What this document is for:  
> Remember Project 1's jet engine compressor? We zoomed inside one single spinning metal blade (`Stage 1` of the High-Pressure Compressor), drew it in real 3D `.STL`, blew air past it in OpenFOAM 14, and checked whether spinning at 12,000 RPM rips it off!



1. The Big Idea in One Picture

Swing a bucket of water around your head on a string:
- The faster you spin it, the harder the string pulls (centrifugal force)!
- Now replace the bucket with a 54-gram titanium blade spinning 200 times every single second (`12,000 RPM`!) inside a jet engine!


          TIP (r = 280 mm, speed = 352 m/s — faster than Mach 1!)
            /  /   <-- twisted flat (stagger 61.5 deg) & thin (5%)
           /  /
          |  |     <-- pulls UP toward tip (centrifugal force!)
         /  /      <-- pushed SIDEWAYS by air (aero bending!)
        /  /
       ===         <-- ROOT (r = 180 mm, thick 10%, MAXIMUM STRESS = 126.6 MPa!)
     [HUB DISK]


Where did our numbers come from? Straight from Project 1's `saved_jet_engine_numbers_for_project5.json`:
- Station 13 (right behind the giant fan): `T01 = 303.6 K`, `P01 = 67.25 kPa`.
- Total HPC pressure ratio is `18.51`, split across 10 stages: $18.51^{1/10} = \mathbf{1.339}$ per stage (`ΔP = 22.8 kPa`)!



 2. Why Do Compressor Blades Twist From Bottom to Top?

Think of a spinning merry-go-round:
- Near the center (hub, `r = 180 mm`): blade speed is `U = 226 m/s`.
- Near the edge (tip, `r = 280 mm`): blade speed is `U = 352 m/s` (55% faster!).

Meanwhile, incoming air enters straight forward (`V1 = 165 m/s`) at *every* radius.  
So to slice smoothly into the wind without stalling, the blade twists along its height (free-vortex design: $r \cdot V_{\theta 2} = \text{constant}$):
- Hub (`r = 180 mm`): steep angle `stagger = 41.6°`
- Mid (`r = 230 mm`): medium `stagger = 54.3°`
- Tip (`r = 280 mm`): flat angle `stagger = 61.5°`

(Check `results/blade_3d_twist_and_velocity_triangles.png` — you can literally see the 3 stacked airfoil slices twisting!)



 3. File-by-File Breakdown

- `blade_study/velocity_triangles_and_blade_angles.py` — Calculates `U`, `W1`, `W2`, `β1`, `β2`, stagger, camber, and stage pressure rise across 9 radial slices from hub to tip.
- `blade_study/build_3d_twisted_blade_stl.py` — Generates curved NACA-65-style airfoils, rotates each slice by its stagger angle, connects them with triangles, caps root & tip, and saves `results/twisted_compressor_blade_3d.stl`.
- `blade_study/blade_materials_and_stress.py` — Calculates centrifugal pull, aerodynamic bending, tip stretch, safety factor, and 1st bending vibration frequency (`Mode 1`).
- `create_openfoam_3d_blade_aero_case.py` — Imports `twisted_compressor_blade_3d.stl` into OpenFOAM 14 `snappyHexMesh` and runs turbulent `k-ω SST` air flow around the blade!
- `tests/check_blade_physics_math.py` — 4 automated unit tests checking free-vortex work, hand-calc centrifugal match, Ti vs Inconel, and `.STL` generation.



 4. The 3 Big Stress Formulas (Simple Version!)

 A. Centrifugal Pull (The #1 Load!)
Add up the pull of every slice of metal above radius `r`:
$$\sigma_{\text{cf}}(r) = \frac{\rho \omega^2}{A(r)} \int_r^{r_{\text{tip}}} A(r') \, r' \, dr'$$
- At the tip (`r = r_tip`): nothing above it → `0 MPa`!
- At the root (`r = r_hub`): holds up the ENTIRE blade → `101.2 MPa` for Ti-6Al-4V!
- Hand-calc check: Using average blade area gave `105.0 MPa` (`3.7%` match!).

 B. Aerodynamic Bending (Sideways Air Push)
The blade acts like a diving board bolted to the hub, pushed sideways by the `22.8 kPa` pressure rise across the stage:
- At the root: `25.4 MPa` (4× smaller than centrifugal pull!).
- Total root stress (`Ti-6Al-4V`): `101.2 + 25.4 =` `126.6 MPa` vs. yield strength `880 MPa` → Safety Factor = `6.95`!

 C. Why Did Titanium Beat Inconel?
- Inconel 718 is *stronger* (`1,035 MPa` vs `880 MPa`), BUT it weighs 1.85× more (`99 g` vs `54 g` per blade!).
- So spinning Inconel at `12,000 RPM` pulls with `187 MPa` instead of `101 MPa` — dropping its safety factor down to `4.87`!
- *(Engineers only switch to Inconel/nickel alloys in the hot back stages & turbine, where aluminum & titanium soften from heat!)*

 D. Tip Stretch & Campbell Diagram (Don't Hit the Wall or Vibrate!)
- Tip stretch: Pulling a rubber band makes it longer — our titanium blade stretches by `0.055 mm` (about half a hair's width — completely safe inside a `~0.5–1.0 mm` casing clearance!).
- Campbell Diagram (`results/campbell_diagram_resonance_check.png`): Just like pushing a swing at the exact right beat makes it swing wildly (resonance), a spinning blade can shatter if its natural wiggle frequency (`548 Hz` at `12,000 RPM`) crosses a multiple of rotor speed (`1E, 2E, 3E...`). Notice the dashed orange line (`12,000 RPM`) sits safely *between* `2E (400 Hz)` and `3E (600 Hz)`!


 5. How to Open in ParaView
1. 3D Stress Blade: Open `results/blade_3d_stress_ti6al4v.vtk` → `Apply` → color by `Total_Stress_MPa` (blazing hot root, cool blue tip!).
2. Raw 3D CAD: Open `results/twisted_compressor_blade_3d.stl` in Windows 3D Viewer, Fusion 360, Onshape, or ParaView.
3. 3D OpenFOAM Air Flow: Open `openfoam_blade_3d/blade_aero.foam` → `Apply` → switch time to latest → add `Filters → Common → Slice` (`Normal = Z` at `Z = 0.23` mid-span!) → color by `U` or `p`.
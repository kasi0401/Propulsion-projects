# How Project 4 Works — The Complete 8th-Grader Guide
Project: `04-regen-cooling-cht` (Regenerative Cooling Channel Thermal / CHT Analysis)

> What this document is for:  
> This guide walks through every equation, alloy choice, channel redesign, 2D heat map, and OpenFOAM 14 CHT setup in Project 4 using plain English and simple math—so you can explain how real rocket engines stop themselves from melting!



  1. The Big Idea in One Picture

Inside our 5 kN @ 30 bar LOX/LCH4 rocket (from Projects 2 & 3), the fire burns at `3,378 K`.  
Steel melts around `1,700 K`. Copper melts around `1,350 K`! So why doesn’t the rocket vanish in 1 second?

Secret: Carve tiny tunnels (48 cooling channels) right inside the metal wall and pump freezing-cold liquid methane fuel (`115 K`!) through them *before* it gets sprayed into the combustor! That's called regenerative cooling — the fuel keeps the wall alive AND pre-heats itself for better burning!


  HOT GAS (3378 K) >
  =========================================  <-- Inner liner wall (t_w = 0.8 mm)
   [ LCH4 ]  | RIB |  [ LCH4 ]  | RIB |     <-- 48 coolant tunnels (h = 1.0 mm)
  =========================================  <-- Outer closeout jacket (1.8 mm)

  Direction of flow (COUNTER-FLOW!):
    Hot fire moves:  Chamber (left)  >  Throat (x=0)  >  Nozzle Exit (right)
    Cold LCH4 moves: Nozzle Exit (115 K) > Throat (213 K) > Chamber (~350 K)
 

- Why counter-flow? Coldest fresh methane (`115 K`) enters at the exit where it's easy, stays super cold (`213 K`) at the blazing-hot throat, and takes all the captured heat straight back into the combustion chamber!
- Why `50 bar` coolant pressure? Methane's critical pressure is `45.99 bar`. Keeping it above `46 bar` stops it from forming insulating vapor bubbles (film boiling — the #1 way a cooling channel suddenly explodes!).



  2. Why Does the Wall Get Hottest Right at the Throat?

Common trick question in interviews! You'd think the big combustion chamber is hottest — it *does* have the highest gas temperature (`3,378 K`).  
Wait: heat transfer depends on how fast and how densely gas scrapes the wall (`mass flux = ρ × V`).
- Inside the wide chamber, gas is hot but slow.
- Right at the pinched throat (`x = 0`), gas is squeezed tight AND roaring at Mach 1 — blasting up to `27.4 MW/m²` (that's ~27,000 toaster ovens packed onto 1 square meter!).



  3. File-by-File Breakdown

- `regen_cooling/metal_alloys_and_methane_coolant.py` — Properties for Inconel 718, CuCrZr, GRCop-42, and 50-bar supercritical LCH4.
- `regen_cooling/heating_and_cooling_along_nozzle.py` — Exact SI Bartz (1957) hot-gas heating + Gnielinski coolant cooling + counter-flow axial marching + Darcy–Weisbach pressure drop.
- `regen_cooling/throat_wall_2d_heat_map_solver.py` — Real 2D finite-volume conduction solver for one symmetric half-channel slice at the throat (captures the rib fin effect!).
- `regen_cooling/create_openfoam_3d_cooling_files.py` — Builds a conformal 3D 2-region OpenFOAM 14 CHT case (`fluid` LCH4 + `metal` CuCrZr with `coupledTemperature` interface faces!).
- `tests/check_cooling_heat_math.py` — 4 automated unit tests (peak at throat, Gnielinski range, Inconel vs copper, `0.0000%` energy balance!).
- `run_cooling_channel_material_comparison.py` — Connects directly to Project 2 (`saved_rocket_specs_for_projects3_and_4.json`) and Project 3 (`rao_bell_contour_cad.csv`), runs Rev-1 vs  Rev-2, draws all 3 plots, saves `material_trade_summary.csv` & `saved_cooling_channel_numbers.json`.



  4. The 3 Core Heat-Transfer Formulas Explained Simply

 # Formula 1: Thermal Resistance Network (Like Resistors in Series!)
Heat travels from the fire → through the metal wall → into the cold methane. Just like electrical current:
$$q'' = \frac{T_{aw} - T_{\text{coolant}}}{\underbrace{\frac{1}{h_g}}_{\text{hot gas film}} + \underbrace{\frac{t_w}{k_w}}_{\text{metal wall}} + \underbrace{\frac{1}{h_{c,\text{eff}}}}_{\text{coolant film}}}$$
Look at that middle term `t_w / k_w`!
- If you make the wall THICKER (`t_w` goes up) → heat gets stuck inside the wall → hot-gas face gets HOTTER! *(Counter-intuitive, but TRUE — check the right-hand plot in `material_trade_comparison.png`!)*
- If `k_w` is LOW (`Inconel 718: k = 19` vs `CuCrZr: k = 320` — 17× worse!) → the wall acts like a thick winter blanket holding fire right against the inner surface!

 # Formula 2: Bartz (1957) Correlation (`h_g` — How Hard the Fire Heats the Wall)
$$h_g = \left[\frac{0.026}{D_t^{0.2}}\left(\frac{\mu^{0.2} c_p}{Pr^{0.6}}\right)_0 \left(\frac{P_c}{c^*}\right)^{0.8}\left(\frac{D_t}{r_c}\right)^{0.1}\right]\left(\frac{A_t}{A}\right)^{0.9}\sigma$$
Look at the `(A_t / A)^0.9` term!
- Right at the throat, `A = A_t` → `(1.0)^0.9 = 1.0` (MAXIMUM!)
- Inside the wide chamber (`A = 4 A_t`) → `(0.25)^0.9 = 0.287` (~3.5× less heating!)

 # Formula 3: Gnielinski Correlation (`h_c` — How Fast Methane Carries Heat Away)
Inside each tiny rectangular tunnel (hydraulic diameter $D_h = \frac{2 w h}{w + h}$):
- Reynolds number: $Re = \frac{\rho v D_h}{\mu}$ (measures how turbulent/swirly the coolant is!)
- Friction factor (Petukhov): $f = (0.79 \ln Re - 1.64)^{-2}$
- Nusselt number → `h_c = Nu × k_c / D_h`
- Pressure drop (Darcy–Weisbach): $\Delta P = f \frac{ds}{D_h} \frac{1}{2} \rho v^2$
- Fin efficiency (`η_fin`): Those vertical metal ribs between channels touch cold methane on their *sides* — acting just like radiator fins on a car or motorcycle! That boosts effective cooling area!



  5. Our Real Redesign Story: Rev-1 → Rev-2 (Interview Gold!)

When we ran our first naive design (Rev-1) — `36` tall channels (`h = 3.0 mm`, `t_w = 1.2 mm`):
- Pressure drop was only `0.02 bar` (coolant was crawling lazily!).
- Result: CuCrZr hit `1,138.8 K` (`289 K` OVER its `850 K` limit — FAIL!).

How we fixed it (Rev-2):
- Switched to `48` sleek, low-height channels (`h = 1.0 mm`, `t_w = 0.8 mm`, `t_rib = 1.0 mm`).
- Coolant sped up ~3× → `h_c` jumped `13,586 → 36,446 W/(m²·K)` at only `0.42 bar` pressure drop!

| Alloy | Thermal Cond. `k` | Temp Limit | Peak `q''` | 1D Peak `T_wg` | 2D Peak `T_wg` | Margin | Result |
| : | :: | :: | :: | :: | :: | :: | :: |
| Inconel 718 | `19 W/m·K` | `1,000 K` | `18.5 MW/m²` | `1,482.7 K` | `1,480.6 K` | `-482.7 K` | OVERHEAT |
| CuCrZr | `320 W/m·K` | `850 K` | `27.4 MW/m²` | `853.3 K` | `755.8 K` | `-3 K` (1D) / `+94 K` (2D) | SAFE (2D) |
| GRCop-42 | `310 W/m·K` | `950 K` | `27.4 MW/m²` | `855.3 K` | — | `+94.7 K` | SAFE (Winner!) |

*Cool 2D insight:* Notice why CuCrZr dropped ~98 K from 1D (`853 K`) to 2D (`756 K`): our 2D solver spreads heat sideways into the wide solid throat rib, whereas `Inconel 718`'s low conductivity traps heat vertically right under the hot face (`1,483 K` vs `1,481 K` — barely moves!).



  6. How Our Real 3D OpenFOAM 14 CHT Case Works (`openfoam_cht_cucrzr/`)

CHT = Conjugate Heat Transfer = solving fluid flow (`fluid`: liquid methane) AND solid heat conduction (`metal`: CuCrZr liner + rib + closeout) *at the exact same time* so heat naturally flows across the shared metal/coolant wall!

- Mesh: 4,928 structured hex cells split by `splitMeshRegions`:
  - `fluid` region: 1,280 cells (half coolant channel)
  - `metal` region: 3,648 cells (inner liner + rib + outer closeout)
  - `metal_to_fluid` interface: 416 coupled faces using OpenFOAM 14's `coupledTemperature` boundary condition!
- Hot face (`bottomHot`, `z = 0`): OpenFOAM 14's `externalTemperature` BC applying our exact Bartz throat values (`h = 10,890 W/m²·K`, `T_aw = 3,280 K`)!
- Solver: `foamMultiRun` (`fluid` Navier–Stokes + energy coupled to `metal` solid heat conduction).

 # Huge Real-CFD Proof: Laminar vs. Turbulent (`k-ω SST`)!
We ran the exact same 3D mesh twice in OpenFOAM 14:
1. Laminar coolant (no swirling eddies): finished in `36 s` → CuCrZr peaked at `1,556.9 K` (`+707 K` OVER the 850 K limit — melts!).
2. Turbulent `k-ω SST` coolant (real mixing!): finished in `48 s` → `bottomHot` hot-gas surface peaked at `674.7 K` (`608.1 K` at inlet → `674.7 K` at exit, `+175.3 K` SAFE margin!).
- Turning on turbulence dropped the metal wall temperature by `882 K`! *(That's why rocket engineers add high flow speed and even tiny roughness bumps inside cooling channels to guarantee turbulent mixing!)*

 # How to Open Your Real 3D CHT in ParaView
1. Open ParaView → `File → Open…` → select `04-regen-cooling-cht/openfoam_cht_cucrzr/cht.foam` → Apply.
2. Switch time to `0.5` and color by `T`.
3. Use Filters → Slice (`Normal = X`) to cut straight across the channel and watch heat pour around the CuCrZr rib into the freezing LCH4!



 

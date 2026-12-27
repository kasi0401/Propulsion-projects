# How Project 3 Works — The Complete 8th-Grader Guide
 Project:  `03-de-laval-nozzle-cfd` (De Laval Nozzle Design & Compressible CFD)

>  What this document is for:   
> This guide explains  every single shape, shock wave, formula, mesh study, and CFD file  in Project 3 in plain English—so you can explain exactly how a rocket nozzle accelerates hot gas past Mach 1 and how real CFD works!



  1. The Big Idea in One Picture

Remember pinching a garden hose to make water shoot faster?  
 Weird twist with supersonic gas:  once hot gas hits  Mach 1 (the speed of sound)  inside the narrow pinch ( throat ), pinching *more* doesn't make it faster—you have to  WIDEN the pipe  like a trumpet bell!

 
  Chamber (slow, hot, 30 bar)    Throat (Mach 1.0)     Diverging Bell (Mach 2.76!)
  +------------------------+
  |   --->   --->   --->    \
  |                          >   | (x = 0) |   /---___  ===> FAST SUPERSONIC JET!
  |   --->   --->   --->    /    r = 18.9 mm   \___---       (P = 101.3 kPa, ~1 atm)
  +------------------------+
        subsonic (M < 1)          choked!            supersonic (M > 1)
 

Why is it called a *De Laval* nozzle?  Named after Gustaf de Laval, who discovered in 1888 that an  hourglass shape  (converging → throat → diverging) breaks the sound barrier smoothly.
Where do our dimensions come from?  Straight from  Project 2's `results/saved_rocket_specs_for_projects3_and_4.json` :
Throat diameter `Dt = 37.81 mm` (`Rt = 18.91 mm`)
Exit diameter `De = 82.55 mm` (`Re = 41.27 mm`, area ratio `ε = Ae/At = 4.765`)
Chamber `Pc = 30 bar`, `Tc = 3378.1 K`, `γ = 1.2045`, `R = 410.14 J/(kg·K)`



  2. File-by-File Breakdown

Map of `03-de-laval-nozzle-cfd/`:
`nozzle_design/nozzle_wall_shape_generators.py` — Draws 3 nozzle shapes ( 15° conical ,  80% Rao parabolic bell ,  2D MoC minimum-length ) and exports CAD CSVs.
 `nozzle_design/supersonic_flow_and_shock_math.py` — Exact math for Mach number, pressure, Prandtl–Meyer waves,  normal shocks ,  Summerfield flow separation , and  `y+ = 1` mesh cell height .
 `nozzle_design/mini_1d_shock_cfd_solver.py` — A real time-marching  finite-volume shock-capturing Euler CFD solver  (Rusanov flux) written in pure NumPy!
 `nozzle_design/create_openfoam_nozzle_files.py` — Builds a ready-to-run  OpenFOAM 5° wedge case  (`openfoam_case/`) and writes  `OPTIONAL_ansys_fluent_checklist.md` .
 `tests/check_nozzle_and_shock_math.py` — 8 automated math tests checking every formula against textbook answers.
 `run_nozzle_shapes_and_1d_checks.py` — Ties everything together, runs the 3-level mesh study, and saves all plots & handoff JSON.


  3. Three Nozzle Shapes Compared (`nozzle_design/nozzle_wall_shape_generators.py`)

All three shapes share the  exact same throat (`x = 0`) and exit radius :

 # Shape 1: 15° Conical Baseline
The simplest possible rocket nozzle: a straight cone opening at `15°` half-angle after a smooth `0.382 × Rt` circular arc at the throat.
-  Pros:  Super easy to machine/weld.
-  Cons:  Long and heavy (`L_div = 84.42 mm`), and gas leaving at a `15°` tilt wastes a bit of sideways push!

 # Shape 2: 80% Rao Parabolic Bell (The Modern Standard!)
Instead of a straight cone, we curve the wall like a  smooth parabola  — opening *steeply* near the throat (`θn = 22.65°`) and then gently curving back inward toward the exit (`θe = 13.96°`).
-  Why "80%"?  It is  80% as long  as the 15° cone (`66.78 mm` vs `84.42 mm` —  saves 17.6 mm of heavy metal !).
-  How did we avoid sharp kinks?  Using a  quadratic Bezier curve  between:
  - Start point `N` (end of throat arc, slope `tan θn`)
  - End point `E` (exit lip, slope `tan θe`)
  - Control point `Q` = exact point where those two tangent lines cross!
  $$B(t) = (1-t)^2 N + 2(1-t)t Q + t^2 E \qquad (0 \le t \le 1)$$
-  Divergence factor (`λ = (1 + cos θe) / 2`):  Measures how straight the exhaust points.
  - 15° Conical: `λ = 0.9830` (1.70% sideways loss)
  - Rao 80% Bell: `λ = 0.9852` (1.48% sideways loss —  shorter AND slightly more efficient! )

 # Shape 3: 2D Method of Characteristics (MoC) Minimum-Length Nozzle
When supersonic air turns a corner, tiny  Mach waves  ripple out at angle $\mu = \arcsin(1/M)$ (like V-shaped boat wakes!).
- Using the  Prandtl–Meyer function `ν(M)` , we track two families of waves (`C+` and `C-`) bouncing off the centerline and back to the wall.
- Keeping `θ + ν = const` along `C-` and `θ - ν = const` along `C+` lets us  draw the exact curved wall that cancels every reflection wave , giving a  shortest-possible shock-free exit at `M = 2.758` (`θ_max = 28.10°`) !


  4. Exact Compressible Flow & Shock Math (`nozzle_design/supersonic_flow_and_shock_math.py`)

 # A. Area–Mach Equation (How Pipe Width Controls Speed)
Every axial position `x` has an area ratio $A/A^* = (r(x)/R_t)^2$. The exact gas-dynamics law connects that width to Mach number `M`:
$$\frac{A}{A^*} = \frac{1}{M}\left[\frac{2}{\gamma+1}\left(1 + \frac{\gamma-1}{2}M^2\right)\right]^{\frac{\gamma+1}{2(\gamma-1)}}$$
Because this equation gives  two  answers for every `A/A* > 1`, Python picks the  subsonic branch (`M < 1`)  before the throat (`x < 0`) and the  supersonic branch (`M > 1`)  after the throat (`x > 0`).

 # B. Normal Shock Waves (Rankine–Hugoniot Jump)
If outside air pressure (`Pa`) pushes *way* too hard back into the nozzle, the supersonic flow slams into a paper-thin invisible wall called a  normal shock :
- Speed  crashes  from supersonic (`M1 > 1`) to subsonic (`M2 < 1`)!
- Pressure & temperature  jump UP  violently!
- Total pressure  `P0` drops  (energy wasted as heat/noise — bad for thrust!).

For our exact nozzle (`ε = 4.765`, `Me = 2.758`), the pressure thresholds are:
-  `Pe_isen = 101.3 kPa`  → Perfect sea-level match (`Ideally Expanded`!)
-  `P_lip_shock = 832.6 kPa`  → Outside pressure high enough to park a normal shock right at the exit lip!
-  `P_sub_exit = 2971.8 kPa`  → So high that the nozzle unchokes completely!

 # C. The 4 Flow Regimes We Tested
| Regime | Outside `Pa` | `NPR = Pc/Pa` | What Happens? |
| :--- | :---: | :---: | :--- |
|  Under-Expanded  | `20 kPa` (high altitude!) | `150.0` | Exit pressure (`101 kPa`) > outside (`20 kPa`) → plume  puffs outward  into expansion fans + shock diamonds! |
|  Ideally Expanded  | `101.3 kPa` (sea level!) | `29.6` | Exit pressure (`101 kPa`) = outside (`101 kPa`) →  straight happy plume , peak sea-level efficiency! |
|  Over-Expanded  | `350 kPa` | `8.57` | Outside pressure squishes the plume inward →  Summerfield separation  predicted at  `x = 50.7 mm` ! |
|  Internal Normal Shock  | `1500 kPa` | `2.00` | Outside pressure pushes a  standing normal shock INSIDE the bell  at  `x = 32.3 mm` ! |

 # D. Summerfield Criterion (When Flow Peels Off the Wall)
Inside an over-expanded nozzle, if wall pressure drops way below outside air, outside air  creeps backward along the wall  and peels the jet off ( boundary layer separation  — huge side-loads that can rip a nozzle apart!).  
The quick engineering rule of thumb ( Summerfield, 1948 ):
$$P_{\text{wall}} \le 0.40 \cdot P_a \implies \text{Expect separation!}$$

 # E. Why `y+ = 1` Matters (`0.98 µm`!)
Near the metal wall, air slows down to zero speed due to stickiness ( boundary layer ). To accurately predict *separation* with the `k-ω SST` turbulence model, the very first mesh cell touching the wall must be tiny:
- Dimensionless wall distance: $y^+ = \frac{\rho u_\tau \Delta y}{\mu} \approx 1.0$
- For our hot, high-speed throat (`Re_D` very high), our formula gives  `Δy₁ = 0.98 µm`  (about  1/70th the width of a human hair !).


  5. Our Real Quasi-1D Euler CFD Solver (`nozzle_design/mini_1d_shock_cfd_solver.py`)

Instead of just trusting algebra, we wrote a  real shock-capturing finite-volume CFD solver  that slices the nozzle into `N` little boxes (`80`, `160`, and `320` cells!) and steps Newton's laws forward in time:
-  Mass  ($\rho A$)
-  Momentum  ($\rho u A$, pushed by pressure force $P \, dA/dx$ on the sloping wall!)
-  Total Energy  ($E A$)

At every wall between two neighboring boxes, the  Rusanov (local Lax–Friedrichs) flux  computes how much mass, momentum, and energy flows left-to-right  without blowing up even across a sharp shock wave! 

 # What is a Mesh Independence Study (and Why Do Recruiters LOVE It)?
If you use too few boxes, your answer is blurry. So we run  Coarse (`80`), Medium (`160`), and Fine (`320`)  meshes:
- As `N` doubles, the numerical error shrinks steadily toward the exact theoretical Mach curve (`2.758`), proving our simulation doesn't depend on grid size!
- On the  shock-capturing test (`Pa = 1500 kPa`) , the Euler CFD solver *discovers the standing normal shock automatically* right where Rankine–Hugoniot theory predicted it — slightly smeared over ~4–6 grid cells (classic 1st-order Rusanov numerical diffusion!).

  6. How to Run the Full 2D Axisymmetric CFD Next

We already exported  everything  you need for real 2D swirling/viscous boundary-layer CFD:
1.  CAD Splines:  Import `results/rao_bell_contour_cad.csv` into Fusion 360 / SolidWorks / Onshape.
2.  OpenFOAM (Linux/WSL2): 
    bash
   cd openfoam_case
   blockMesh
   rhoCentralFoam          # OpenFOAM.org v11+: foamRun -solver shockFluid
   paraFoam                # Inspect Mach, pressure, and shock contours!
    
3.  ANSYS Fluent Student:  Follow [`OPTIONAL_ansys_fluent_checklist.md`](OPTIONAL_ansys_fluent_checklist.md) line by line — exact pressures, gas properties, `k-ω SST`, and `y+ = 1` first-layer height (`0.98 µm`) are already filled in!


  

01 gas turbine cycle sim  (1D Parametric Gas Turbine Cycle Simulator)

> What this document is for:
> This guide walks through every single file, formula, number, decision, and test in Project 1 using plain English and simple math—so 

 
1. The Big Idea in One Picture

A jet engine pushes an airplane forward using Newton's Third Law:  throw air backward fast, and the engine gets pushed forward. 


  Single-Spool Turbojet (like a fighter jet or early airliner):

  AIR   [0]      [2]          [3]          [4]         [5]      [9]
   > |  INLET | COMPRESSOR | COMBUSTOR |  TURBINE  | NOZZLE | ===> FAST HOT JET
       | (slows)|  (squishes)|  (burns)  | (pinwheel)| (squirt)|
                  ^                          |
                  +   spinning shaft  -+

  Two-Spool Turbofan (like a modern Boeing/Airbus airliner):

  AIR   [0]   [2]   [13]        -> BYPASS NOZZLE [19] ==> BIG SLOW AIR
   > |INLET| FAN |
                    + > [13] HPC [3] COMB [4] HPT [45] LPT [5] CORE NOZZLE [9] ==> SMALL HOT JET
                                ^                |        |
                                +-- inner shaft -+        |
                     ^                                    |
                     +   -- outer shaft     +
 

-  Why "1D"?  We track air along *one* direction: front to back, room by room ( stations ). We don't model swirling 3D air around individual blades yet (that comes in Project 5!).
-  Why "Parametric"?  We let Python automatically try *dozens* of combinations of pressure ratio, temperature, and bypass ratio so we can draw trade-off graphs instead of guessing.
-  Why is there no Station 1?  Aerospace engineers follow a standard numbering rule ( ARP755 ): `0` = far-away sky, `1` = inlet front lip, `2` = face of the fan/compressor. In a 1D calculator nothing burns or spins between `0` and `2`, so total temperature stays identical and we jump straight to `2`.

 

  2. Meet the 4 Core Words You Need Before Reading Any Formula

1.  Static vs. Total (Stagnation) Temperature (`T` vs `T0`) and Pressure (`P` vs `P0`) 
   - Imagine sticking your hand out of a moving car window. The air outside might be chilly ( static `T` ), but the air that  stops  against your palm squeezes slightly and warms up ( total `T0` and `P0` ).
   - Inside jet engine calculators, almost every station tracks `T0` and `P0` because they bundle *both* the heat energy and the moving energy together!
2.  Specific Heat (`cp`) 
   - How many Joules of energy it takes to warm  1 kg of gas by 1 Kelvin (1°C) .
   - Cold air: `cp = 1004.5 J/(kg·K)`. Hot smoky exhaust: `cp = 1148.0 J/(kg·K)` (hot gases with water vapor and CO₂ soak up slightly more heat per degree!).
3.  Specific Heat Ratio (`gamma`, written $\gamma$) 
   - A number that describes how "bouncy" or compressible a gas is.
   - Cold air: `gamma = 1.40`. Hot exhaust: `gamma = 1.33`.
   - The gas constant `R` comes straight from `cp` and `gamma`:
     $$R = c_p \cdot \frac{\gamma - 1}{\gamma}$$
     For cold air: $1004.5 \times \frac{0.4}{1.4} = 287.0\text{ J/(kg·K)}$.
4.  Efficiency (`eta`, written $\eta$) and Pressure Recovery (`pi`, written $\pi$) 
   - Real machines aren't magical. Friction steals energy!
   - `eta = 0.87` means  87% useful ,  13% wasted as extra heat/friction .
   - `pi = 0.95` means  95% of the pressure survived ,  5% got lost  to bumps/drag.

 

  3. File-by-File Breakdown

Here is the folder map of `01-gas-turbine-cycle-sim/`:
- `cycle_sim/sky_temperature_and_pressure.py` — Tells us how cold and thin the sky is at any altitude.
- `cycle_sim/air_math_and_nozzle_speed.py` — Shared math helpers + the exhaust nozzle calculator.
- `cycle_sim/single_shaft_turbojet_engine.py` — Room-by-room single-spool turbojet (with optional afterburner).
- `cycle_sim/two_shaft_airliner_turbofan_engine.py` — Room-by-room two-spool turbofan + optimal fan pressure finder.
- `tests/check_jet_engine_math.py` — 8 automated math tests proving our code matches textbook physics.
- `run_jet_engine_graphs_and_tables.py` — Runs sweeps, draws 3 plots, and saves CSV/JSON outputs in `results/`.

 

  4. Deep Dive: `cycle_sim/sky_temperature_and_pressure.py` (The Sky Calculator)

Airliners fly around  11,000 meters (36,000 ft)  where the air is freezing and super thin. The International Standard Atmosphere (ISA) is the world's agreed-upon average sky.

 # Inputs & Constants
- Sea level (`h = 0 m`): `T0_SL = 288.15 K` (15°C), `P0_SL = 101,325 Pa` (1 atm).
- Lapse rate `LAPSE_TROP = 0.0065 K/m`: every meter you climb up to 11 km, air cools by `0.0065 K`.
- Gravity `G0 = 9.80665 m/s²`, air constant `R_AIR = 287.05287 J/(kg·K)`.

 # Step-by-Step Formulas
 For `0 m ≤ h ≤ 11,000 m` (Troposphere — where weather happens): 
1. Temperature drops in a straight line:
   $$T = 288.15 - 0.0065 \cdot h$$
   At `h = 11,000 m`: $T = 288.15 - 71.5 = \mathbf{216.65\text{ K}}$ (`-56.5°C`!).
2. Pressure drops using gravity & temperature:
   $$P = 101325 \cdot \left(\frac{T}{288.15}\right)^{\frac{g_0}{R \cdot 0.0065}}$$
   Since $\frac{9.80665}{287.05287 \times 0.0065} = 5.25588$, at 11 km: $P = \mathbf{22{,}632\text{ Pa}}$ (~22% of sea-level pressure!).

 For `11,000 m < h ≤ 20,000 m` (Lower Stratosphere — constant cold layer): 
- Temperature stays flat at `216.65 K`.
- Pressure shrinks exponentially:
  $$P = P_{11} \cdot e^{-\frac{g_0 (h - 11000)}{R \cdot 216.65}}$$

 Density & Speed of Sound (for both layers): 
- Density (Ideal Gas Law): $\rho = \frac{P}{R \cdot T}$
- Speed of sound: $a = \sqrt{\gamma \cdot R \cdot T}$
  - At sea level: $a = \sqrt{1.4 \times 287.05 \times 288.15} = \mathbf{340.3\text{ m/s}}$
  - At 11 km: $a = \sqrt{1.4 \times 287.05 \times 216.65} = \mathbf{295.1\text{ m/s}}$ (sound travels slower in cold air!)

 

  5. Deep Dive: `cycle_sim/air_math_and_nozzle_speed.py` (Gas Rules & The Nozzle)

 # A. Turning Flight Speed into Heat & Pressure
When an airplane flies at Mach number `M` (where `M = airplane_speed / speed_of_sound`):
$$T_0 = T \left(1 + \frac{\gamma - 1}{2} M^2\right), \qquad P_0 = P \left(\frac{T_0}{T}\right)^{\frac{\gamma}{\gamma - 1}}$$
Notice why supersonic planes get hot on the nose: at `M = 2.0`, $1 + 0.2 \times 4 = 1.8$ — the stopped air is  80% hotter  than the outside sky!

 # B. Supersonic Inlet Penalty (`mil_e_5008b_inlet_recovery`)
- At  subsonic  speed (`M ≤ 1.0`), air enters smoothly: `eta_r = 1.0`.
- At  supersonic  speed (`1.0 < M ≤ 5.0`), shock waves form at the mouth and waste pressure using the classic military jet formula  MIL-E-5008B :
  $$\eta_r = 1 - 0.075 (M - 1)^{1.35}$$

 # C. The Exhaust Nozzle Solver (`solve_nozzle`)
A nozzle is a  squeezing pipe  that turns high pressure (`P0`) and heat (`T0`) into  exhaust speed (`V_e`) .
The code checks one big question:  Is the pipe "choked"? 

Think of a crowd leaving a stadium through a doorway. Once people are running out shoulder-to-shoulder at  the speed of sound (`Mach = 1.0`) , pushing harder from behind can't make them run *through a shrinking door* any faster than Mach 1. That's called  choking !

The  critical pressure ratio  that triggers choking is:
$$\left(\frac{P^*}{P_0}\right) = \left(1 - \frac{1}{\eta_n}\cdot\frac{\gamma - 1}{\gamma + 1}\right)^{\frac{\gamma}{\gamma - 1}}$$
*(For a perfect nozzle with `eta_n = 1.0` and cold air `gamma = 1.4`, `P0 / P* = 1.893` — so if inside pressure is nearly 2× outside pressure, it chokes!)*

-  Case 1: Choked (High Pressure, `P0_eff / P_ambient ≥ critical`) 
  - Exit Mach is locked at  `M_e = 1.0` .
  - Exit static temperature: $T_e = T_0 \cdot \frac{2}{\gamma + 1}$
  - Exit static pressure: $P_e = P_{0,\text{eff}} \cdot (P^*/P_0)$ *(still HIGHER than outside air `P_a`!)*
  - Exit speed: $V_e = \sqrt{\gamma R T_e}$
  - Extra leftover pressure pushes too! So  gross thrust per kg/s of air  is:
    $$\frac{F_g}{\dot{m}} = V_e + \frac{P_e - P_a}{\rho_e V_e}$$
-  Case 2: Unchoked (Lower Pressure) 
  - Gas expands all the way down until $P_e = P_a$ (so the pressure term is zero!).
  - Ideal cold exit temp: $T_{e,s} = T_0 (P_a / P_{0,\text{eff}})^{\frac{\gamma - 1}{\gamma}}$
  - Real exit temp (with nozzle efficiency $\eta_n$): $T_e = T_0 - \eta_n (T_0 - T_{e,s})$
  - Speed (energy conservation: dropped heat turns into speed!): $V_e = \sqrt{2 c_p (T_0 - T_e)}$
  - Gross thrust per kg/s: just $V_e$.
-  Bonus option `nozzle_type="cd_ideal"`:  Models a fancy  converging-diverging  nozzle (widens back out like a rocket bell) so it always expands all the way to $P_e = P_a$, even above Mach 1. We use this to compare against closed-form textbook equations!

 

  6. Deep Dive: `cycle_sim/single_shaft_turbojet_engine.py` (Single-Spool Turbojet)

Here is  one complete worked example  matching every line of `run_turbojet`:
- Inputs: `M = 0.85`, `altitude = 11,000 m`, `OPR = 20`, `TIT = 1600 K`.
- Efficiencies: `eta_c = 0.87`, `eta_t = 0.89`, `eta_b = 0.98`, `eta_m = 0.99`, `pi_d = 0.98`, `pi_b = 0.95`, `pi_n = 0.98`.

| Step | What Happens Physically | Formula | Exact Result |
| :  | :  | :  | :  |
|  Sky  | Outside air & plane speed | ISA + $V_0 = M \cdot a_0$ | `T_a = 216.65 K`, `P_a = 22.63 kPa`, `V0 = 250.8 m/s` |
|  St. 0 → 2 (Inlet)  | Air rams in, slows down, loses 2% pressure to friction | $P_{02} = \pi_d P_{00}$, $T_{02} = T_{00}$ | `T02 = 247.96 K`, `P02 = 35.6 kPa` |
|  St. 2 → 3 (Compressor)  | Blades squish air  20× tighter  (gets hot like a bike pump!) | $P_{03} = \text{OPR} \cdot P_{02}$, $\tau_c = 1 + \frac{\text{OPR}^{(\gamma_c-1)/\gamma_c} - 1}{\eta_c}$ | `T03 = 633.73 K`, `P03 = 711.4 kPa` |
|  Compressor Bill  | Energy needed per 1 kg of air | $w_c = c_{p,c}(T_{03} - T_{02})$ |  `387,506 J/kg`  |
|  St. 3 → 4 (Combustor)  | Burn *just enough* fuel to hit the metal blade limit ( 1600 K ) | $f = \frac{c_{p,t} T_{04} - c_{p,c} T_{03}}{\eta_b Q_R - c_{p,t} T_{04}}$ | `T04 = 1600.0 K`, `P04 = 675.9 kPa`,  `f = 0.02978`  |
|  St. 4 → 5 (Turbine)  | Hot gas pays back `w_c` to spin the compressor | $T_{05} = T_{04} - \frac{w_c}{\eta_m(1+f)c_{p,t}}$ | `T05 = 1268.9 K`, `P05 = 232.6 kPa` |
|  St. 5 → 9 (Nozzle)  | Choked straw shoots gas out at `Mach 1.0` | `solve_nozzle(...)` | `T09 = 1268.9 K`, `T9 = 1089.2 K`, `V9 = 642.4 m/s` |

 # Why is `T04` picked instead of calculated?
Because the turbine blades right at Station 4 are the hottest spinning metal in the engine! Engineers start with *"what's the hottest temperature our metal blades can survive without melting?"* (`TIT = 1600 K`), and then solve backward for how much fuel `f` gets them there (only ~ 3 grams of fuel per 100 grams of air! ).

 # Where does the Turbine exit pressure `P05` come from?
Once we know how much temperature dropped (`T05 / T04`), we invert the compressor-style efficiency equation:
$$\pi_t = \frac{P_{05}}{P_{04}} = \left[1 - \frac{1}{\eta_t}\left(1 - \frac{T_{05}}{T_{04}}\right)\right]^{\frac{\gamma_t}{\gamma_t - 1}}$$
Notice a super cool sanity check built into line 173: if you pick a crazy high `OPR` with a low `TIT`, the inside of the bracket becomes `≤ 0` — meaning the turbine physically cannot extract enough energy to keep the compressor spinning, so `_infeasible(...)` catches it!

 # Optional Afterburner (Station 5 → 7)
Fighter jets dump *extra* fuel into the leftover hot air behind the turbine (`T07` up to ~2000 K). It adds massive thrust, but eats tons of fuel (`f_ab`) because the pressure at St. 5 is already much lower than inside the main combustor!

 # The Final Scoreboard (Thrust, TSFC, and 3 Efficiencies)
-  Specific Thrust (`F / m_dot_0`):  How many Newtons of push you get from  1 kg/s  of incoming air:
  $$\frac{F}{\dot{m}_0} = (1 + f_{\text{tot}})\frac{F_{g,9}}{\dot{m}_9} - V_0 = \mathbf{816.7\text{ N·s/kg}}$$
  *(You subtract `V0` because air entered already moving at 250.8 m/s — you only get credit for speeding it up!)*
-  TSFC (Thrust-Specific Fuel Consumption):  Fuel eaten per unit of thrust ( lower = better! ):
  $$\text{TSFC} = \frac{f_{\text{tot}}}{F/\dot{m}_0} \times 10^6 = \mathbf{36.46\text{ g/(kN·s)}}$$
-  Thermal Efficiency (`η_th = 40.8%`):  How well the campfire turned fuel heat ($Q_R = 43\text{ MJ/kg}$) into moving jet power.
-  Propulsive Efficiency (`η_p = 39.2%`):  How well that moving jet pushed the plane forward. It's *low* here because shooting a skinny jet at `642 m/s` behind a `251 m/s` airplane wastes lots of leftover wind energy behind you!
-  Overall Efficiency (`η_o = 16.0%`):  Always equals $\eta_{th} \times \eta_p = 0.408 \times 0.392$!

 

  7. Deep Dive: `cycle_sim/two_shaft_airliner_turbofan_engine.py` (The Modern Airliner Secret!)

Remember why our turbojet had terrible propulsive efficiency (`39%`)? It pushed a  small amount of air super fast .  
A  turbofan  fixes that by sticking a  giant fan  on the front. Most air (`alpha` =  Bypass Ratio, BPR ) skips the campfire completely and just gets gently pushed by the fan!

-  Inner shaft (fast, hot):   HPT  (`4 → 45`) spins  HPC  (`13 → 3`).
-  Outer shaft (slower, giant):   LPT  (`45 → 5`) spins  Fan  (`2 → 13`) for *all* air `(1 + alpha)`.
- Because the fan pushes `(1 + alpha)` times as much air, its work per kg of *core* air is:
  $$w_{\text{fan}} = (1 + \alpha) c_{p,c} (T_{013} - T_{02})$$
-  Two nozzles (`core` at St. 9 + `bypass` at St. 19): 
  $$\frac{F}{\dot{m}_0} = \frac{1}{1+\alpha}\left[(1+f)\frac{F_{g,9}}{\dot{m}_9} + \alpha \frac{F_{g,19}}{\dot{m}_{19}} - (1+\alpha)V_0\right]$$
-  What does `find_optimal_fpr()` do?   
  If the fan squishes bypass air *too softly*, bypass air lags behind; *too hard*, and the turbine steals too much power from the core. The function tries  160–220 Fan Pressure Ratios  and picks the exact one giving the  lowest TSFC ! (For an *ideal* frictionless turbofan, math proves the best answer happens when bypass jet speed equals core jet speed: $V_{19} / V_9 = 1.0$!)

 # Real Saved Design Point (`results/design_point_stations.csv` — `BPR=8, OPR=35, TIT=1600 K, M=0.85, 11 km`)

| Station | Name | `T0` [K] | `P0` [kPa] |
| : : | :  | : : | : : |
| `0` | Freestream sky | 247.96 | 36.30 |
| `2` | Fan face | 247.96 | 35.57 |
| `13` | Fan exit (`FPR = 1.891`) | 303.56 | 67.25 |
| `3` | HPC exit (`OPR = 35`) | 752.74 | 1245.01 |
| `4` | Combustor exit (`TIT`) | 1600.00 | 1182.76 |
| `45` | HPT exit (drove HPC) | 1213.26 | 335.32 |
| `5` | LPT exit (drove Fan) | 782.40 | 45.67 |
| `9` | Core nozzle exit | 782.40 | 44.98 |
| `19` | Bypass nozzle exit | 303.56 | 66.24 |

 Compare Turbojet vs. Turbofan at the exact same speed & height! 
-  Turbojet (`OPR=20`):  TSFC =  36.46 g/(kN·s) , $\eta_p = 39.2\%$, $\eta_o = 16.0\%$
-  Turbofan (`BPR=8, OPR=35`):  TSFC =  17.91 g/(kN·s)  ( HALF the fuel!! ), $\eta_p = 74.5\%$, $\eta_o = 32.6\%$ ( DOUBLE overall efficiency!! ), and  80.2% of total thrust  comes from the giant bypass fan!

*(And `results/saved_jet_engine_numbers_for_project5.json` saves this exact design point to feed into  Project 5  later!)*

 

  8. How We Proved Our Code Isn't Lying (`tests/check_jet_engine_math.py`)

We wrote  8 automated unit tests  (`python -m unittest discover -s tests -p check_*.py -v`), all passing in  0.015 s :
1.  ISA accuracy:  Sea level matches `288.15 K, 101,325 Pa`; 11 km matches `216.65 K, 22,632 Pa`.
2.  Nozzle choking continuity:  Just below vs. just above choking gives smooth thrust with no sudden glitch.
3.  Closed-form textbook check (`validation_parity.csv`):  In an ideal engine (`eta=pi=1`, tiny fuel), our station-by-station code matches Mattingly's exact algebra formula:

| Case | Sim `F/m_dot` | Exact `F/m_dot` | Error | Sim `η_th` | Exact `η_th` |
| :  | : : | : : | : : | : : | : : |
| M=0.0, 0 km, OPR=12, TIT=1400 K | 911.7258 | 911.7156 |  0.00111%  | 0.50834 | 0.50834 |
| M=0.85, 11 km, OPR=16, TIT=1500 K | 853.4264 | 853.4132 |  0.00154%  | 0.60431 | 0.60431 |
| M=1.5, 11 km, OPR=10, TIT=1650 K | 799.7860 | 799.7705 |  0.00194%  | 0.64279 | 0.64279 |
| M=2.0, 15 km, OPR=8, TIT=1750 K | 752.2326 | 752.2160 |  0.00220%  | 0.69331 | 0.69331 |

4.  Efficiency identity:  Confirms `η_o == η_th × η_p` to 10 decimal places.
5.  Zero-bypass check:  Setting `BPR = 0` on the turbofan matches the turbojet within ~2% (tiny shift from splitting compression/expansion across two spools).
6.  Ideal optimal velocity ratio:  Minimum TSFC in an ideal turbofan hits `V19 / V9 ≈ 0.995` (textbook exact value is `1.000`!).
7.  Afterburner trend:  Turning it on raises *both* thrust and TSFC.
8.  Safety guards:  Asking for impossible inputs (`TIT ≤ T03` or `OPR ≤ FPR`) cleanly returns `feasible=False`.

 

  9. How to Read the 3 Saved Plots (`results/`)

1.  `carpet_plot_turbojet.png`:   
   Each colored curve is one constant `TIT` (fire temperature). Each gray dashed line is one constant `OPR`. Moving  right  = more push; moving  down  = fewer cookies eaten. Notice why higher `OPR` cuts fuel (`TSFC` goes down), and why higher `TIT` boosts thrust (`moves right`)!
2.  `bpr_trade_study_turbofan.png`:   
   Shows 4 charts at once as Bypass Ratio climbs from `0.5 → 12`:
   - Fuel use drops from  ~30 → ~17 g/(kN·s) .
   - Specific thrust drops from  ~600 → ~120 N·s/kg  *(that's why modern airliner engines are HUGE in diameter!)*.
   - Optimal FPR shrinks smoothly while bypass thrust climbs past  85% .
   - Propulsive efficiency shoots up from  45% → 80% .
3.  `ts_diagram.png`:   
   Temperature vs. Entropy (a classic thermometer-vs-messiness map). Compare the turbofan core (`St. 0 → 2 → 13 → 3 → 4 → 45 → 5`) against the turbojet (`OPR=35`). Notice how the turbofan's extra  LPT  stage drops `St. 5` all the way down to  782 K  because it gave its energy to the giant bypass fan!

 

 

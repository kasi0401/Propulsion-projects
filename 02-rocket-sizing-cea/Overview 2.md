# How Project 2 Works
(Rocket Engine Sizing & Propellant Trade Study)

>  What this document is for:   
> This guide walks through  every single file, chemistry idea, formula, number, decision, and test  in Project 2 using plain English and simple math—so you can explain *every* piece of it yourself to a classmate, teacher, or rocket-company interviewer!

 

  1. The Big Idea in One Picture

A rocket is like a jet engine,  except there is NO air in space —so it carries both  fuel  AND  oxidizer  in its own tanks!

 
  [ OXIDIZER TANK ]   [ FUEL TANK ]
     (e.g. LOX)       (e.g. LCH4)
          \               /
           v             v
       +       --+
       |  COMBUSTION CHAMBER   |  --> Fire burns at Tc = 3378 K, Pc = 30 bar!
       |    (Dc = 75.6 mm)     |      (Creates hot light gas molecules)
       +   --+   --+
                    \         /
                     > (===) <    --> THROAT (Dt = 37.8 mm, pinched tight, Mach 1!)
                    /         \
                   /           \
                  /   TRUMPET   \  --> EXIT (De = 82.6 mm, wide bell, supersonic!)
                 /     BELL      \
                +     --+
                         |
                         v
                 WHOOSH! 5,000 N of push!
 

 What Project 2 actually builds: 
1. A  mini chemistry lab in Python  (our own version of NASA CEA!) that predicts how hot the fire gets and what gases come out for  3 different rocket fuels : `LOX/RP-1`, `LOX/LCH4`, and `90% HTP/RP-1`.
2. A  ruler / sizing calculator  that converts those fire numbers into exact  millimeter blueprints  for a  5,000 N (5 kN)  rocket engine at  30 bar  chamber pressure!
3. A  `results/saved_rocket_specs_for_projects3_and_4.json`  file that feeds those exact blueprints directly into  Project 3 (Nozzle CFD)  and  Project 4 (Cooling Channels) !

 

  2. Meet the 6 Core Rocket Words Before Reading Any Formula

1.  O/F Ratio (Oxidizer-to-Fuel Mass Ratio):   
   Your recipe! `O/F = 3.0` means  3 kg of oxygen  for every  1 kg of methane fuel .
2.  Chamber Temperature (`Tc`) & Pressure (`Pc`):   
   How hot and how tightly squished the fire is inside the main chamber.
   - `30 bar` = `3,000,000 Pa` =  ~30× normal room air pressure  (about like a scuba tank's first stage or 300 m underwater!).
3.  Molar Mass (`M`, in `g/mol`):   
   How *heavy* the exhaust gas molecules are on average.  Lighter gas flies FASTER  at the same temperature!  
   *(Think throwing a ping-pong ball vs. a bowling ball with the same energy — the lighter one moves way faster!)*
4.  Characteristic Velocity (`c*`, pronounced "c-star", in `m/s`):   
   Measures  how good the combustion chamber & propellant are  (ignoring the nozzle bell!).
   $$c^* = \frac{P_c A_t}{\dot{m}} \propto \sqrt{\frac{T_c}{M}}$$
   Higher `Tc` and lower `M` → bigger `c*` → better rocket!
5.  Thrust Coefficient (`CF`):   
   Measures  how good the nozzle bell is  at turning chamber pressure into push:
   $$C_F = \frac{F}{P_c A_t}$$
6.  Specific Impulse (`Isp`, in seconds):   
   The  fuel-economy scoreboard  of rockets! Think: *"How many seconds can 1 pound of propellant push with 1 pound of force?"* (Higher `Isp` = way better!)
   $$I_{sp} = \frac{c^* \cdot C_F}{g_0} = \frac{F}{\dot{m} \cdot g_0}$$
   where $g_0 = 9.80665\text{ m/s}^2$ is Earth's gravity.

 

  3. Why Didn't We Just Use `rocketcea` Directly?

When we checked Python on this Windows computer (Python 3.14), `rocketcea` wasn't installed (and on Windows it needs a Fortran compiler, which usually fails unless you're in Linux/WSL2).

Instead of giving up or faking data with lookup tables, we built  the actual physics solver that NASA CEA uses under the hood  ( Gibbs free energy minimization  across the 8 main combustion gases!) using pure Python + SciPy —  AND  we left a hook (`rocketcea_compare()` in `combustion_chemistry_solver.py`) so that if you ever run it on Linux/WSL2 with `rocketcea` installed, it automatically cross-checks live against NASA CEA!

 

  4. File-by-File Breakdown

Map of `02-rocket-sizing-cea/`:
- `rocket_sizing/rocket_fuel_ingredients.py` — Ingredient cards for LOX, LCH4, RP-1, and 90% HTP.
- `rocket_sizing/hot_exhaust_gas_data.py` — Energy, heat capacity, and entropy data for 8 combustion gases.
- `rocket_sizing/combustion_chemistry_solver.py` — Finds the exact chemical soup, chamber temp `Tc`, and expansion temp `Te`.
- `rocket_sizing/rocket_dimensions_and_thrust.py` — Computes `c*`, `CF`, `Isp`, gas viscosity, and physical millimeter dimensions.
- `tests/check_rocket_math_and_chemistry.py` — 5 automated tests verifying chemistry, math, and NASA CEA parity.
- `run_rocket_fuel_comparison_and_rocket_dimensions_and_thrust.py` — Compares all 3 propellants, sizes the 5 kN engine, saves plots, CSVs, and `saved_rocket_specs_for_projects3_and_4.json`.

 

  5. Deep Dive: `rocket_sizing/rocket_fuel_ingredients.py` (The Ingredients)

Each ingredient card stores  5 things :
1.  Atomic recipe  (`C`, `H`, `O` atoms per molecule)
2.  Molar mass  (`kg/mol`)
3.  Stored chemical energy  (`enthalpy_f_j_mol`, measured at injection temperature — cold liquid LOX & LCH4 have extra cooling baked in!)
4.  Liquid density  (`kg/m³` — how bulky the fuel tank must be!)
5.  Typical `L*`  (characteristic chamber length — how long the fire needs to stay inside to finish burning completely!)

| Propellant Pair | Oxidizer (Density) | Fuel (Density) | Typical `L*` | Vibe / Trade-off |
| :  | :  | :  | : : | :  |
|  LOX / RP-1  | Liquid O₂ (`1141 kg/m³`) | Kerosene (`810 kg/m³`) | `1.15 m` | Dense tanks, classic workhorse (Falcon 9 / Saturn V), leaves soot |
|  LOX / LCH4  | Liquid O₂ (`1141 kg/m³`) | Liquid Methane (`423 kg/m³`) | `1.05 m` | Highest `Isp` of the 3, burns super clean (Starship / Terran R) |
|  90% HTP / RP-1  | 90% H₂O₂ + 10% H₂O (`1390 kg/m³`) | Kerosene (`810 kg/m³`) | `1.25 m` | Super dense & storable (room temp!), cooler fire, lower `Isp` |

*How did we represent 90% HTP?* By mixing 90% `H2O2(L)` + 10% `H2O(L)` by weight in 1 kg, counting total H atoms, total O atoms, and weighted enthalpy of formation!  
*How is RP-1 represented?* Standard NASA CEA formula `C1 H1.9423` (average kerosene hydrocarbon ratio).

 

  6. Deep Dive: `rocket_sizing/hot_exhaust_gas_data.py` (The 8 Fire Gases)

When carbon (`C`), hydrogen (`H`), and oxygen (`O`) burn at 2,700–3,600 K, the fire is  so hot  that even water (`H2O`) and carbon dioxide (`CO2`) partly rip apart ( dissociate )!  
So our combustion soup contains  8 possible gas species :
`CO2`, `CO`, `H2O`, `H2`, `O2`, `OH`, `H`, `O`

For each gas, we store its  NASA-7 polynomial  (`a1` through `a7` from GRI-Mech 3.0, valid from 1000 K to 5000 K):
- Heat capacity: $\frac{C_p^\circ}{R} = a_1 + a_2 T + a_3 T^2 + a_4 T^3 + a_5 T^4$
- Enthalpy (heat energy): $\frac{H^\circ}{RT} = a_1 + \frac{a_2}{2}T + \frac{a_3}{3}T^2 + \frac{a_4}{4}T^3 + \frac{a_5}{5}T^4 + \frac{a_6}{T}$
- Entropy (messiness/spread): $\frac{S^\circ}{R} = a_1 \ln T + a_2 T + \frac{a_3}{2}T^2 + \frac{a_4}{3}T^3 + \frac{a_5}{4}T^4 + a_7$

*(Below 1000 K, we stitch a smooth straight-line `Cp(T)` down to exact NIST-JANAF values at 298.15 K so `Cp`, `H`, and `S` stay continuous with zero sudden jumps!)*

 

  7. Deep Dive: `rocket_sizing/combustion_chemistry_solver.py` (The Mini NASA CEA Brain)

 # Step A: Count the Atoms Entering (`_mixture_elements_and_enthalpy`)
Given 1 kg of total propellants and ratio `O/F`:
$$m_{\text{fuel}} = \frac{1}{1 + O/F}, \qquad m_{\text{ox}} = \frac{O/F}{1 + O/F}$$
Convert kg → moles (`mass / molar_mass`), add up total `C`, `H`, `O` atoms ( conservation of atoms — atoms can't disappear! ), and add up total starting energy `h_in`.

 # Step B: Find the Winning Chemical Soup (`solve_tp_equilibrium`)
At any temperature `T` and pressure `P`, nature ALWAYS settles into the mix of those 8 gases that has the  lowest Gibbs free energy `G`  (think: a marble rolling down to the bottom of a bowl!):
$$\frac{G}{RT} = \sum_{i=1}^{8} n_i \left(\frac{G_i^\circ(T)}{RT} + \ln\frac{n_i}{n_{\text{tot}}} + \ln\frac{P}{P^\circ}\right)$$
We tell `scipy.optimize.minimize(..., method="SLSQP")`:
-  Minimize  `G / RT`
-  Rule 1:  Keep total `C`, `H`, and `O` atoms *exactly* equal to what went in!
-  Rule 2:  Every gas amount `n_i` must be `≥ 0`!

 # Step C: Find the Chamber Temperature `Tc` (`solve_chamber_equilibrium`)
Because the fire burns with no heat escaping ( adiabatic ), the  energy of the hot gas products MUST equal the starting energy of the cold propellants :
$$H_{\text{products}}(T_c, P_c) = H_{\text{reactants}}$$
Python uses  `brentq`  (a super fast smart guessing game between `900 K` and `4600 K`) until both sides match to within `0.01 K`!

 # Step D: Frozen vs. Shifting Expansion (`solve_isentropic_expansion`)
As the hot gas blasts out the nozzle from  30 bar → 1 bar , it cools dramatically. Two textbook models bracket reality:
-  Frozen Flow:  Pretends the gas molecules stay "locked" (same chemical mix from throat to exit). Slightly under-predicts `Isp`.
-  Shifting Equilibrium:  Lets atoms  recombine back into `H2O` and `CO2`  as they cool, releasing bonus heat inside the bell! To find exit temperature `Te`, we keep entropy constant (`S(Te, Pe) = S(Tc, Pc)`) using `brentq`, and then:
  $$V_{e,\text{shift}} = \sqrt{2 \cdot \left(h_{\text{chamber}} - h_{\text{exit}}\right)}$$
  *(Real rocket engines land right between frozen and shifting!)*

 

  8. Deep Dive: `rocket_sizing/rocket_dimensions_and_thrust.py` (From Fire Numbers to Millimeters!)

 # Step A: Characteristic Velocity `c*`, `CF`, and `Isp`
Using the  Vandenkerckhove function  $\Gamma(\gamma) = \sqrt{\gamma}\left(\frac{2}{\gamma+1}\right)^{\frac{\gamma+1}{2(\gamma-1)}}$:
- Ideal `c*`: $c^* = \frac{\sqrt{R_s T_c}}{\Gamma(\gamma)}$
- Ideal frozen thrust coefficient (optimally expanded so $P_e = P_a$):
  $$C_{F,\text{frozen}} = \Gamma(\gamma) \sqrt{\frac{2\gamma}{\gamma-1}\left[1 - \left(\frac{P_a}{P_c}\right)^{\frac{\gamma-1}{\gamma}}\right]}$$
- Ideal expansion area ratio ($\epsilon = A_e / A_t$):
  $$\epsilon = \frac{\Gamma(\gamma)}{\sqrt{\frac{2\gamma}{\gamma-1}\left(\frac{P_a}{P_c}\right)^{2/\gamma}\left[1 - \left(\frac{P_a}{P_c}\right)^{\frac{\gamma-1}{\gamma}}\right]}}$$
-  Bulk density  (weighted average tank density) and  Density-`Isp` :
  $$\rho_{\text{bulk}} = \frac{1 + O/F}{\frac{1}{\rho_f} + \frac{O/F}{\rho_{\text{ox}}}}, \qquad \text{Density-}I_{sp} = \rho_{\text{bulk}} \cdot I_{sp}$$
  *(Why care? Booster rockets push through thick air, so a  smaller, denser tank  means way less aerodynamic drag and lighter metal!)*

 # Step B: Real-World Efficiency Factors (`eta_cstar`, `eta_cf`)
No real engine is 100% ideal (spray isn't perfectly mixed, walls lose heat, bell nozzle pushes slightly sideways). We apply realistic student/small-engine factors:
- `eta_cstar = 0.96` → `c*_del = 0.96 × 1812.54 = 1740.04 m/s`
- `eta_cf = 0.97` → `CF_del = 0.97 × 1.5300 = 1.4841`
- Delivered `Isp` = `1740.04 × 1.4841 / 9.80665` =  `263.33 s` !

 # Step C: Exact Blueprint Dimensions for Our 5 kN LOX/LCH4 Engine (`O/F = 3.0`, `Pc = 30 bar`)

| Step | Formula | Real Result (`results/sizing_summary.csv`) |
| :  | :  | :  |
|  Total mass flow  | $\dot{m} = \frac{F}{I_{sp,\text{del}} \cdot g_0} = \frac{5000}{263.33 \times 9.80665}$ |  `1.9362 kg/s`  |
|  Fuel & Ox split  | $\dot{m}_f = \frac{\dot{m}}{1 + 3.0}$, $\dot{m}_{ox} = 3 \cdot \dot{m}_f$ |  `0.4841 kg/s` LCH4 ,  `1.4522 kg/s` LOX  |
|  Throat Area & Diameter  | $A_t = \frac{\dot{m} \cdot c^*_{\text{del}}}{P_c} = \frac{1.9362 \times 1740.04}{3{,}000{,}000}$ | `A_t = 1.123×10⁻³ m²` →  `D_t = 37.81 mm`  |
|  Exit Area & Diameter  | $A_e = \epsilon \cdot A_t = 4.7653 \times A_t$ |  `D_e = 82.55 mm`  (`Ae/At = 4.765`) |
|  Chamber Diameter  | Contraction ratio `Ac/At = 4.0` → $D_c = 2 \cdot D_t$ |  `D_c = 75.63 mm`  |
|  Chamber Volume & Length  | $V_c = L^* \cdot A_t = 1.05 \times A_t$, $L_c = V_c / A_c$ | `V_c = 1.179 L` →  `L_c = 262.5 mm`  |

 # Step D: Transport Properties for Projects 3 & 4 (`estimate_transport_properties`)
To run CFD (Project 3) and calculate wall heating (Project 4), we need  viscosity  ($\mu$ — how "syrupy" the gas is) and  Prandtl number  ($Pr$ — how fast heat spreads vs. friction):
-  Bartz (1957) viscosity converted to SI units (`Pa·s`): 
  $$\mu = 1.184 \times 10^{-7} \cdot M_{\text{g/mol}}^{0.5} \cdot T_c^{0.6} = \mathbf{6.982 \times 10^{-5}\text{ Pa·s}}$$
  *(Note: A unit test caught an English-to-SI unit mismatch early on — fixing this prevented a 4× error before Project 4!)*
-  Eucken Prandtl number:  $Pr = \frac{4\gamma}{9\gamma - 5} = \mathbf{0.8249}$
-  Thermal conductivity:  $k = \frac{\mu c_p}{Pr} = \mathbf{0.2045\text{ W/(m·K)}}$

 

  9. Why Peak `Isp` Always Happens  Fuel-Rich ! (Favorite Interview Question)

Check `results/isp_cstar_tc_vs_of.png`!
-  Peak `Tc`  happens right near *stoichiometric* (perfect oxygen-to-fuel match).
-  Peak `Isp` & `c*`  happen  fuel-rich  (extra fuel, less oxygen — e.g., `O/F ≈ 3.0` instead of `4.0` for LOX/LCH4!).
-  Why?  Remember $c^* \propto \sqrt{T_c / M}$. Extra unburned fuel leaves behind light  `H2`  (`2 g/mol`) and  `CO`  (`28 g/mol`) instead of heavy  `CO2`  (`44 g/mol`). That lighter exhaust accelerates faster and beats the small drop in temperature!
-  Bonus:  Cooler walls and fewer destructive free `O2`/`OH` radicals make regenerative cooling (Project 4) much safer!

 

  10. How We Proved Our Code Isn't Lying (`tests/check_rocket_math_and_chemistry.py`)

All  5 unit tests pass in 0.457 s  (`python -m unittest discover -s tests -p check_*.py -v`):
1.  1000 K continuity:  `Cp`, `H`, and `S` match smoothly across the 1000 K boundary for all 8 species.
2.  Atom conservation:  Total `C`, `H`, `O` leaving equals exact atoms entering, and mole fractions sum to `1.0`.
3.  Entropy & ordering:  Shifting expansion holds entropy constant, and `Isp_vac > Isp_shifting > Isp_frozen`.
4.  Published NASA CEA Parity (`results/validation_cea_parity.csv`, at 30 bar SL): 

| Propellant | `O/F` | `Tc` Sim / Ref (Err) | `c*` Sim / Ref (Err) | `Isp_shift` Sim / Ref (Err) |
| :  | : : | : : | : : | : : |
|  LOX / RP-1  | 2.3 | 3477.5 / 3475 K ( 0.07% ) | 1751.4 / 1770 m/s ( 1.05% ) | 273.05 / 270.0 s ( 1.13% ) |
|  LOX / LCH4  | 3.2 | 3420.6 / 3440 K ( 0.56% ) | 1798.1 / 1825 m/s ( 1.47% ) | 282.21 / 279.0 s ( 1.15% ) |
|  90% HTP / RP-1  | 6.6 | 2717.1 / 2820 K ( 3.65% ) | 1593.4 / 1590 m/s ( 0.21% ) | 242.57 / 244.0 s ( 0.59% ) |

   *(Why is `c*` ~1% lower than NASA CEA? Because we used frozen $\gamma_f$ in $\Gamma(\gamma)$ at the throat instead of full shifting $\gamma_s$ — a super sharp insight to share in interviews!)*
5.  Geometry & viscosity checks:  Confirms mass flows, `O/F`, diameters, areas, `mu`, and `Pr` are all physically consistent.

 

  11. How to Read the 3 Saved Plots (`results/`)

1.  `isp_cstar_tc_vs_of.png`:   
   4 panels comparing all 3 propellants across `O/F`:
   - `LOX/RP-1` burns hottest (~3575 K peak), `LOX/LCH4` reaches highest `c*` (> 1820 m/s) & `Isp` ( 282.8 s ), and `90% HTP/RP-1` stays coolest (~2750 K peak).
   - Notice the gap between  solid (shifting)  and  dashed (frozen)  `Isp` — that's the bonus energy recovered when hot atoms recombine inside the bell!
2.  `density_isp_tradeoff.png`:   
   Side-by-side bar charts proving why one fuel doesn't win everything:
   -  Pure `Isp` (upper stages):  `LOX/LCH4` wins ( 282.8 s ).
   -  Density-`Isp` (compact booster tanks):  `90% HTP/RP-1` ( 313.7 s·kg/L ) and `LOX/RP-1` ( 278.5 s·kg/L ) crush `LOX/LCH4` ( 226.0 s·kg/L )!
3.  `equilibrium_species_lox_ch4.png`:   
   Shows *what is actually inside the fire* for `LOX/LCH4`: lots of light  `H2` & `CO`  on the fuel-rich left side, rising  `CO2` ,  `OH` ,  `O2` ,  `H` , and  `O`  radicals on the hot oxygen-rich right side!

 

  

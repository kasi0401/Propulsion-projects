"""Generate native OpenFOAM 14 (shockFluid) 2D axisymmetric wedge case + Fluent guide."""

import math
from pathlib import Path
from typing import Dict

import numpy as np

from .nozzle_wall_shape_generators import NozzleContour


def export_openfoam_case(
    contour: NozzleContour,
    spec: Dict,
    out_dir: Path,
    p_ambient_pa: float = 101325.0,
    wedge_half_angle_deg: float = 1.0,
    end_time: float = 0.0012,
    write_interval: float = 0.0003,
    nx_nozzle: int = 120,
    ny_nozzle: int = 24,
) -> None:
    """Create a complete native OpenFOAM 14 (shockFluid) axisymmetric wedge case.

    Compatible with OpenFOAM Foundation v14 (/opt/openfoam14):
      - constant/physicalProperties
      - constant/momentumTransport
      - system/controlDict (solver shockFluid -> run via `foamRun`)
      - Includes nozzle internal block + downstream ambient plume blocks so
        ParaView visualizes Mach contours, throat sonic line, and exhaust plume!
    """
    for sub in ("0", "constant", "system"):
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    gas = spec["chamber_gas"]
    pc = float(spec["pc_pa"])
    tc = float(gas["tc_k"])
    gamma = float(gas["gamma"])
    cp = float(gas["cp_j_kg_k"])
    r_spec = float(gas["r_specific_j_kg_k"])
    mw_g_mol = float(gas["molar_mass_kg_mol"]) * 1000.0
    mu = float(gas["viscosity_pa_s"])
    pr = float(gas["prandtl"])

    # Downsample nozzle wall profile cleanly for blockMesh spline
    idx = np.linspace(0, len(contour.x_m) - 1, 70).astype(int)
    xs = contour.x_m[idx]
    rs = contour.r_m[idx]
    th = math.radians(wedge_half_angle_deg)
    sin_t, cos_t = math.sin(th), math.cos(th)

    x0, r0 = float(xs[0]), float(rs[0])
    x1, r1 = float(xs[-1]), float(rs[-1])
    x_out = x1 + 0.16  # 160 mm (~2 De) downstream plume domain
    r_far = r1 * 2.8   # ~115 mm radial ambient domain

    # Note: OpenFOAM wedge axis is X; symmetry planes wedge1 (-z) & wedge2 (+z)
    spline_neg = "\n".join(
        f"            ({x:.10f} {r * cos_t:.12f} {-r * sin_t:.12f})"
        for x, r in zip(xs[1:-1], rs[1:-1])
    )
    spline_pos = "\n".join(
        f"            ({x:.10f} {r * cos_t:.12f} {r * sin_t:.12f})"
        for x, r in zip(xs[1:-1], rs[1:-1])
    )

    block_mesh = f"""/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  14
     \\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       dictionary;
    location    "system";
    object      blockMeshDict;
}}

// 3-block axisymmetric wedge (nozzle + plume core + ambient outer plume)
// Contour: {contour.name} (from Project 2 saved_rocket_specs_for_projects3_and_4.json)

vertices
(
    ({x0:.10f} 0.000000000000 0.000000000000)                           // 0 nozzle inlet axis
    ({x1:.10f} 0.000000000000 0.000000000000)                           // 1 nozzle exit axis
    ({x1:.10f} {r1 * cos_t:.12f} {-r1 * sin_t:.12f})          // 2 nozzle exit wall -z
    ({x0:.10f} {r0 * cos_t:.12f} {-r0 * sin_t:.12f})          // 3 nozzle inlet wall -z
    ({x1:.10f} {r1 * cos_t:.12f} {r1 * sin_t:.12f})           // 4 nozzle exit wall +z
    ({x0:.10f} {r0 * cos_t:.12f} {r0 * sin_t:.12f})           // 5 nozzle inlet wall +z

    ({x_out:.10f} 0.000000000000 0.000000000000)                        // 6 plume outlet axis
    ({x_out:.10f} {r1 * cos_t:.12f} {-r1 * sin_t:.12f})       // 7 plume exit r1 -z
    ({x_out:.10f} {r1 * cos_t:.12f} {r1 * sin_t:.12f})        // 8 plume exit r1 +z

    ({x1:.10f} {r_far * cos_t:.12f} {-r_far * sin_t:.12f})    // 9 ambient inlet top -z
    ({x_out:.10f} {r_far * cos_t:.12f} {-r_far * sin_t:.12f}) // 10 ambient exit top -z
    ({x1:.10f} {r_far * cos_t:.12f} {r_far * sin_t:.12f})     // 11 ambient inlet top +z
    ({x_out:.10f} {r_far * cos_t:.12f} {r_far * sin_t:.12f})  // 12 ambient exit top +z
);

blocks
(
    // Block 0: Nozzle interior (graded toward wall for boundary-layer resolution)
    hex (0 1 2 3 0 1 4 5) ({nx_nozzle} {ny_nozzle} 1) simpleGrading (1 1 1)
    // Block 1: Downstream jet core
    hex (1 6 7 2 1 6 8 4) (60 {ny_nozzle} 1) simpleGrading (2.0 1 1)
    // Block 2: Outer ambient plume entrainment
    hex (2 7 10 9 4 8 12 11) (60 22 1) simpleGrading (2.0 2.5 1)
);

edges
(
    spline 3 2
    (
{spline_neg}
    )
    spline 5 4
    (
{spline_pos}
    )
);

defaultPatch
{{
    type empty;
}}

boundary
(
    inlet
    {{
        type patch;
        faces
        (
            (0 3 5 0)
        );
    }}
    nozzleWall
    {{
        type wall;
        faces
        (
            (3 2 4 5)
        );
    }}
    ambientInlet
    {{
        type patch;
        faces
        (
            (2 9 11 4)
        );
    }}
    farfield
    {{
        type patch;
        faces
        (
            (9 10 12 11)
        );
    }}
    outlet
    {{
        type patch;
        faces
        (
            (6 7 8 6)
            (7 10 12 8)
        );
    }}
    wedge1
    {{
        type wedge;
        faces
        (
            (0 1 2 3)
            (1 6 7 2)
            (2 7 10 9)
        );
    }}
    wedge2
    {{
        type wedge;
        faces
        (
            (0 5 4 1)
            (1 4 8 6)
            (4 11 12 8)
        );
    }}
);
"""
    (out_dir / "system" / "blockMeshDict").write_text(block_mesh, encoding="utf-8")

    # Initial internalField guess (1D-informed velocity/pressure speeds up convergence massively)
    u_in_init = 0.14 * math.sqrt(gamma * r_spec * tc)

    control_dict = f"""/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  14
     \\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       dictionary;
    location    "system";
    object      controlDict;
}}

solver          shockFluid;

startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {end_time};
deltaT          1e-8;
adjustTimeStep  yes;
maxCo           0.35;
maxDeltaT       5e-6;

writeControl    adjustableRunTime;
writeInterval   {write_interval};
purgeWrite      0;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;

functions
{{
    MachNo
    {{
        type            MachNo;
        libs            ("libfieldFunctionObjects.so");
        writeControl    writeTime;
    }}
    massInlet
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   200;
        log             true;
        writeFields     false;
        patch           inlet;
        operation       sum;
        fields          (phi);
    }}
    massExit
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   200;
        log             true;
        writeFields     false;
        patch           outlet;
        operation       sum;
        fields          (phi);
    }}
}}
"""
    (out_dir / "system" / "controlDict").write_text(control_dict, encoding="utf-8")

    fv_schemes = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  14
     \\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      fvSchemes;
}

fluxScheme      Kurganov;

ddtSchemes      { default Euler; }
gradSchemes     { default Gauss linear; }
divSchemes      { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes
{
    default         linear;
    reconstruct(rho) vanLeer;
    reconstruct(U)   vanLeerV;
    reconstruct(T)   vanLeer;
}
snGradSchemes   { default corrected; }
"""
    (out_dir / "system" / "fvSchemes").write_text(fv_schemes, encoding="utf-8")

    fv_solution = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  14
     \\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      fvSolution;
}

solvers
{
    "(rho|rhoU|rhoE).*"
    {
        solver          diagonal;
    }
    "U.*"
    {
        solver          smoothSolver;
        smoother        GaussSeidel;
        nSweeps         2;
        tolerance       1e-9;
        relTol          0;
    }
    "e.*"
    {
        $U;
        tolerance       1e-9;
        relTol          0;
    }
}

PIMPLE
{}
"""
    (out_dir / "system" / "fvSolution").write_text(fv_solution, encoding="utf-8")

    phys_props = f"""/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  14
     \\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       dictionary;
    location    "constant";
    object      physicalProperties;
}}

thermoType
{{
    type            hePsiThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleInternalEnergy;
}}

mixture
{{
    specie          {{ molWeight {mw_g_mol:.4f}; }}
    thermodynamics  {{ Cp {cp:.2f}; hf 0; }}
    transport       {{ mu {mu:.6e}; Pr {pr:.4f}; }}
}}
// Note: gamma = Cp / (Cp - R_u/M) = {gamma:.4f}
"""
    (out_dir / "constant" / "physicalProperties").write_text(phys_props, encoding="utf-8")

    mom_trans = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  14
     \\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    format      ascii;
    class       dictionary;
    location    "constant";
    object      momentumTransport;
}

simulationType  laminar;
"""
    (out_dir / "constant" / "momentumTransport").write_text(mom_trans, encoding="utf-8")

    # Initial fields (0/): set chamber gas inside nozzle, ambient outside via setFieldsDict!
    (out_dir / "0" / "p").write_text(
        f"""FoamFile
{{
    format      ascii;
    class       volScalarField;
    location    "0";
    object      p;
}}

dimensions      [pressure];
internalField   uniform {p_ambient_pa:.1f};

boundaryField
{{
    inlet
    {{
        type            totalPressure;
        rho             none;
        psi             psi;
        gamma           {gamma:.4f};
        p0              uniform {pc:.1f};
        value           uniform {pc:.1f};
    }}
    nozzleWall      {{ type zeroGradient; }}
    ambientInlet
    {{
        type            totalPressure;
        rho             none;
        psi             psi;
        gamma           {gamma:.4f};
        p0              uniform {p_ambient_pa:.1f};
        value           uniform {p_ambient_pa:.1f};
    }}
    farfield
    {{
        type            totalPressure;
        rho             none;
        psi             psi;
        gamma           {gamma:.4f};
        p0              uniform {p_ambient_pa:.1f};
        value           uniform {p_ambient_pa:.1f};
    }}
    outlet
    {{
        type            waveTransmissive;
        field           p;
        psi             psi;
        gamma           {gamma:.4f};
        fieldInf        {p_ambient_pa:.1f};
        lInf            0.1;
        value           uniform {p_ambient_pa:.1f};
    }}
    wedge1          {{ type wedge; }}
    wedge2          {{ type wedge; }}
}}
""",
        encoding="utf-8",
    )

    (out_dir / "0" / "T").write_text(
        f"""FoamFile
{{
    format      ascii;
    class       volScalarField;
    location    "0";
    object      T;
}}

dimensions      [temperature];
internalField   uniform 300.0;

boundaryField
{{
    inlet
    {{
        type            totalTemperature;
        T0              uniform {tc:.1f};
        gamma           {gamma:.4f};
        value           uniform {tc:.1f};
    }}
    nozzleWall      {{ type zeroGradient; }}
    ambientInlet    {{ type inletOutlet; inletValue uniform 300.0; value uniform 300.0; }}
    farfield        {{ type inletOutlet; inletValue uniform 300.0; value uniform 300.0; }}
    outlet          {{ type zeroGradient; }}
    wedge1          {{ type wedge; }}
    wedge2          {{ type wedge; }}
}}
""",
        encoding="utf-8",
    )

    (out_dir / "0" / "U").write_text(
        f"""FoamFile
{{
    format      ascii;
    class       volVectorField;
    location    "0";
    object      U;
}}

dimensions      [velocity];
internalField   uniform (0 0 0);

boundaryField
{{
    inlet           {{ type pressureInletOutletVelocity; value uniform ({u_in_init:.1f} 0 0); }}
    nozzleWall      {{ type slip; }}
    ambientInlet    {{ type pressureInletOutletVelocity; value uniform (0 0 0); }}
    farfield        {{ type pressureInletOutletVelocity; value uniform (0 0 0); }}
    outlet          {{ type zeroGradient; }}
    wedge1          {{ type wedge; }}
    wedge2          {{ type wedge; }}
}}
""",
        encoding="utf-8",
    )

    # setFieldsDict (OpenFOAM 14 format: defaultValues + zones dict)
    set_fields = f"""FoamFile
{{
    format      ascii;
    class       dictionary;
    location    "system";
    object      setFieldsDict;
}}

defaultValues
{{
    p {p_ambient_pa:.1f};
    T 300.0;
    U (0 0 0);
}}

zones
{{
    // Chamber + converging section (upstream of throat)
    chamberZone
    {{
        type box;
        box ({x0 - 0.01:.4f} -0.2 -0.2) (0.005 0.2 0.2);
        values
        {{
            p {pc * 0.96:.1f};
            T {tc * 0.98:.1f};
            U ({u_in_init:.1f} 0 0);
        }}
    }}
    // Diverging nozzle interior (gentle pre-expanded start)
    divergingZone
    {{
        type box;
        box (0.005 -0.2 -0.2) ({x1:.4f} 0.2 0.2);
        values
        {{
            p {max(p_ambient_pa, 250000.0):.1f};
            T {tc * 0.65:.1f};
            U ({u_in_init * 6.0:.1f} 0 0);
        }}
    }}
}}
"""
    (out_dir / "system" / "setFieldsDict").write_text(set_fields, encoding="utf-8")

    # Sample dictionary to extract centerline Mach, p, T right after foamRun!
    sample_dict = f"""FoamFile
{{
    format      ascii;
    class       dictionary;
    location    "system";
    object      sampleCenterline;
}}

type            sets;
libs            ("libsampling.so");
writeControl    writeTime;
interpolationScheme cellPoint;
setFormat       csv;

sets
(
    centerline
    {{
        type    lineUniform;
        axis    x;
        start   ({x0 + 0.001:.6f} 0.0005 0);
        end     ({x_out - 0.002:.6f} 0.0005 0);
        nPoints 220;
    }}
);

fields          (p T U Ma);
"""
    (out_dir / "system" / "sampleCenterline").write_text(sample_dict, encoding="utf-8")

    # Create a foam.foam marker file so ParaView opens the case directly!
    (out_dir / "nozzle.foam").write_text("", encoding="utf-8")

    # Remove stale OF.com files if they existed from the earlier scaffold
    for stale in (
        out_dir / "constant" / "thermophysicalProperties",
        out_dir / "constant" / "turbulenceProperties",
        out_dir / "0" / "k",
        out_dir / "0" / "omega",
        out_dir / "0" / "nut",
    ):
        if stale.exists():
            stale.unlink()


def write_fluent_setup_guide(
    contour: NozzleContour,
    spec: Dict,
    dy_yplus1_um: float,
    out_path: Path,
) -> None:
    """Write exact step-by-step ANSYS Fluent 2D Axisymmetric setup checklist."""
    gas = spec["chamber_gas"]
    pc_pa = float(spec["pc_pa"])
    tc_k = float(gas["tc_k"])
    mw = float(gas["molar_mass_kg_mol"]) * 1000.0
    cp = float(gas["cp_j_kg_k"])
    mu = float(gas["viscosity_pa_s"])
    k_th = float(gas["thermal_conductivity_w_m_k"])

    text = f"""# ANSYS Fluent 2D Axisymmetric Setup Checklist — {contour.name}

Use this exact sheet if you also want to run Project 3 in **ANSYS Fluent Student**
using the geometry generated in `results/rao_bell_contour_cad.csv`.

## 1. Geometry (DesignModeler / SpaceClaim)
1. Import `results/rao_bell_contour_cad.csv` as a 2D curve in the **X–Y plane** (axis of symmetry along **X**).
2. Add a **far-field ambient plume box** downstream of the exit (`x_exit` → `x_exit + 12 * De`, radius `0 → 6 * De`).
3. Name selections: `inlet`, `nozzle_wall`, `farfield`, `outlet`, `axis`.

## 2. Meshing (Target `y+ < 1` for Shock-Induced Separation)
- **Element type:** Structured quads inside the nozzle; inflation layers along `nozzle_wall`.
- **First layer height (computed from throat Re):** **`{dy_yplus1_um:.2f} µm`** (`y+ ≈ 1.0`, growth rate `1.15`, `20–25` inflation layers).
- **3-Level Mesh Independence Study:** Coarse (~25k cells), Medium (~60k cells), Fine (~130k cells).

## 3. Fluent Solver Setup
- **General:** `2D`, `Axisymmetric`, **Density-Based**, Steady, Implicit (Roe-FDS flux, 2nd-order upwind).
- **Energy:** ON.
- **Viscous Model:** **`k-omega SST`**.
- **Material (from Project 2 `saved_rocket_specs_for_projects3_and_4.json`):**
  - Density: `ideal-gas`
  - Molecular Weight: **`{mw:.3f} g/mol`**
  - Cp: **`{cp:.1f} J/(kg·K)`**
  - Thermal Conductivity: **`{k_th:.4f} W/(m·K)`**
  - Viscosity: **`{mu:.4e} Pa·s`**

## 4. Boundary Conditions
| Zone | Type | Key Values |
| :--- | :--- | :--- |
| `inlet` | Pressure Inlet | Gauge Total Pressure = **`{pc_pa:.0f} Pa`** (`30 bar`), Total Temp = **`{tc_k:.1f} K`**, Turb. Intensity = `5%` |
| `nozzle_wall` | Wall | Stationary, No-Slip, Adiabatic |
| `axis` | Axis | Symmetry centerline |
| `farfield` / `outlet` | Pressure Outlet | Back pressure swept across the regimes below (`T = 300 K`) |

## 5. Regime Sweep
| Regime | Ambient `P_a` | `NPR = Pc/Pa` | Expected Flow Physics |
| :--- | :---: | :---: | :--- |
| **Internal Normal Shock** | `1500 kPa` | `2.00` | Standing normal shock inside diverging bell (threshold: `833 kPa`) |
| **Over-Expanded (Sep.)** | `350 kPa` | `8.57` | Oblique shocks + Summerfield flow separation inside bell |
| **Ideally Expanded** | `101.325 kPa` | `29.61` | Smooth straight plume, minimum shock loss, max sea-level thrust |
| **Under-Expanded** | `20 kPa` | `150.0` | Prandtl-Meyer expansion fan at lip + classic shock diamonds |
"""
    out_path.write_text(text, encoding="utf-8")

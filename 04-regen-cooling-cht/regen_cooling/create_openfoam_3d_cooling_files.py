"""Generate native OpenFOAM 14 (foamMultiRun) 3D periodic half-channel CHT case."""

import json
from pathlib import Path
from typing import Dict

from .metal_alloys_and_methane_coolant import ALLOYS, COOLANT_LCH4, Alloy


def export_openfoam_cht_case(
    cooling_spec: Dict,
    alloy: Alloy,
    out_dir: Path,
    length_m: float = 0.015,
    closeout_t_m: float = 0.0018,
    nx: int = 16,
    end_time: float = 0.08,
) -> None:
    """Create a conformal 2-region (fluid LCH4 + solid metal) OpenFOAM 14 CHT case.

    Cross-section (Y–Z plane, symmetric half-channel pitch):
      y in [0, w/2]              : half coolant channel width
      y in [w/2, w/2 + t_rib/2]  : half solid rib width
      z in [0, t_w]              : inner hot-gas liner (z = 0 gets Bartz Robin BC!)
      z in [t_w, t_w + h_ch]     : coolant channel height (fluid for y < w/2, rib for y >= w/2)
      z in [t_w + h_ch, z_top]   : outer closeout jacket (adiabatic)
    """
    for sub in ("0/fluid", "0/metal", "constant/fluid", "constant/metal", "system/fluid", "system/metal"):
        (out_dir / sub).mkdir(parents=True, exist_ok=True)

    t_w = float(cooling_spec["wall_thickness_mm"]) / 1000.0
    h_ch = float(cooling_spec["channel_height_mm"]) / 1000.0
    w_half = 0.5 * float(cooling_spec["throat_channel_width_mm"]) / 1000.0
    r_half = 0.5 * float(cooling_spec["rib_thickness_mm"]) / 1000.0
    y_max = w_half + r_half
    z1 = t_w
    z2 = t_w + h_ch
    z_top = z2 + closeout_t_m

    h_gas = float(cooling_spec["throat_hg_w_m2k"])
    t_aw = float(cooling_spec["throat_t_aw_k"])
    t_cool_in = float(cooling_spec["throat_t_cool_k"])
    v_cool = float(cooling_spec["throat_v_cool_m_s"])

    # Conformal 3D blockMesh: 6 blocks (3 columns in Z x 2 columns in Y)
    # Only block (y0..y1, z1..z2) is cellZone `fluid`; the other 5 blocks are `metal`!
    ys = (0.0, w_half, y_max)
    zs = (0.0, z1, z2, z_top)

    def vid(ix: int, iy: int, iz: int) -> int:
        return ix * 12 + iz * 3 + iy

    verts = []
    for x in (0.0, length_m):
        for z in zs:
            for y in ys:
                verts.append(f"    ({x:.8f} {y:.8f} {z:.8f})")
    verts_str = "\n".join(verts)

    ny_ch, ny_rib = 8, 6
    nz_liner, nz_ch, nz_top = 6, 10, 6

    def hex_block(iy: int, iz: int, zone: str, ny_c: int, nz_c: int) -> str:
        p0 = vid(0, iy, iz)
        p1 = vid(1, iy, iz)
        p2 = vid(1, iy + 1, iz)
        p3 = vid(0, iy + 1, iz)
        p4 = vid(0, iy, iz + 1)
        p5 = vid(1, iy, iz + 1)
        p6 = vid(1, iy + 1, iz + 1)
        p7 = vid(0, iy + 1, iz + 1)
        return f"    hex ({p0} {p1} {p2} {p3} {p4} {p5} {p6} {p7}) {zone} ({nx} {ny_c} {nz_c}) simpleGrading (1 1 1)"

    blocks_str = "\n".join(
        [
            hex_block(0, 0, "metal", ny_ch, nz_liner),
            hex_block(1, 0, "metal", ny_rib, nz_liner),
            hex_block(0, 1, "fluid", ny_ch, nz_ch),
            hex_block(1, 1, "metal", ny_rib, nz_ch),
            hex_block(0, 2, "metal", ny_ch, nz_top),
            hex_block(1, 2, "metal", ny_rib, nz_top),
        ]
    )

    def face_x(ix: int, iy: int, iz: int) -> str:
        if ix == 0:
            return f"            ({vid(0,iy,iz)} {vid(0,iy,iz+1)} {vid(0,iy+1,iz+1)} {vid(0,iy+1,iz)})"
        return f"            ({vid(1,iy,iz)} {vid(1,iy+1,iz)} {vid(1,iy+1,iz+1)} {vid(1,iy,iz+1)})"

    def face_z(iz_p: int, iy: int) -> str:
        if iz_p == 0:
            return f"            ({vid(0,iy,0)} {vid(0,iy+1,0)} {vid(1,iy+1,0)} {vid(1,iy,0)})"
        return f"            ({vid(0,iy,3)} {vid(1,iy,3)} {vid(1,iy+1,3)} {vid(0,iy+1,3)})"

    def face_y(iy_p: int, iz: int) -> str:
        if iy_p == 0:
            return f"            ({vid(0,0,iz)} {vid(1,0,iz)} {vid(1,0,iz+1)} {vid(0,0,iz+1)})"
        return f"            ({vid(0,2,iz)} {vid(0,2,iz+1)} {vid(1,2,iz+1)} {vid(1,2,iz)})"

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

// Conformal 2-region periodic half-channel cooling duct ({alloy.name} + Supercritical LCH4)
vertices
(
{verts_str}
);

blocks
(
{blocks_str}
);

boundary
(
    fluidInlet
    {{
        type patch;
        faces (
{face_x(0, 0, 1)}
        );
    }}
    fluidOutlet
    {{
        type patch;
        faces (
{face_x(1, 0, 1)}
        );
    }}
    metalEnds
    {{
        type wall;
        faces (
{face_x(0, 0, 0)}
{face_x(0, 1, 0)}
{face_x(0, 1, 1)}
{face_x(0, 0, 2)}
{face_x(0, 1, 2)}
{face_x(1, 0, 0)}
{face_x(1, 1, 0)}
{face_x(1, 1, 1)}
{face_x(1, 0, 2)}
{face_x(1, 1, 2)}
        );
    }}
    bottomHot
    {{
        type wall;
        faces (
{face_z(0, 0)}
{face_z(0, 1)}
        );
    }}
    topOuter
    {{
        type wall;
        faces (
{face_z(3, 0)}
{face_z(3, 1)}
        );
    }}
    symPlanes
    {{
        type symmetry;
        faces (
{face_y(0, 0)}
{face_y(0, 1)}
{face_y(0, 2)}
{face_y(2, 0)}
{face_y(2, 1)}
{face_y(2, 2)}
        );
    }}
);
"""
    (out_dir / "system" / "blockMeshDict").write_text(block_mesh, encoding="utf-8")

    # system/controlDict
    (out_dir / "system" / "controlDict").write_text(
        f"""FoamFile
{{
    format      ascii;
    class       dictionary;
    location    "system";
    object      controlDict;
}}

regionSolvers
{{
    fluid           fluid;
    metal           solid;
}}

startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {end_time};
deltaT          1e-4;
adjustTimeStep  yes;
maxCo           1.5;
maxDeltaT       5e-3;
writeControl    adjustableRunTime;
writeInterval   {end_time / 2.0};
purgeWrite      0;
writeFormat     ascii;
writePrecision  6;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
""",
        encoding="utf-8",
    )

    (out_dir / "system" / "fvSolution").write_text(
        """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      fvSolution;
}

PIMPLE
{
    nOuterCorrectors 2;
}
""",
        encoding="utf-8",
    )

    # Region fvSchemes & fvSolution
    fluid_schemes = """FoamFile { format ascii; class dictionary; location "system/fluid"; object fvSchemes; }
ddtSchemes          { default Euler; }
gradSchemes         { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss upwind;
    div(phi,K)      Gauss linear;
    div(phi,h)      Gauss upwind;
    div(phi,k)      Gauss upwind;
    div(phi,omega)  Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes    { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes       { default corrected; }
wallDist            { method meshWave; }
"""
    metal_schemes = """FoamFile { format ascii; class dictionary; location "system/metal"; object fvSchemes; }
ddtSchemes          { default Euler; }
gradSchemes         { default Gauss linear; }
divSchemes          { default none; }
laplacianSchemes    { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes       { default corrected; }
"""
    fluid_sol = """FoamFile { format ascii; class dictionary; location "system/fluid"; object fvSolution; }
solvers
{
    rho        { solver diagonal; }
    rhoFinal   { $rho; }
    p_rgh      { solver GAMG; smoother symGaussSeidel; tolerance 1e-7; relTol 0.01; }
    p_rghFinal { $p_rgh; relTol 0; }
    "(U|h|k|omega)"      { solver PBiCGStab; preconditioner DILU; tolerance 1e-7; relTol 0.1; }
    "(U|h|k|omega)Final" { $U; relTol 0; }
}
PIMPLE { momentumPredictor yes; }
relaxationFactors { equations { h 1; U 1; k 0.7; omega 0.7; } }
"""
    metal_sol = """FoamFile { format ascii; class dictionary; location "system/metal"; object fvSolution; }
solvers
{
    e      { solver GAMG; smoother symGaussSeidel; tolerance 1e-7; relTol 0.05; maxIter 20; }
    eFinal { $e; relTol 0; }
}
PIMPLE { nNonOrthogonalCorrectors 0; }
"""
    (out_dir / "system" / "fluid" / "fvSchemes").write_text(fluid_schemes, encoding="utf-8")
    (out_dir / "system" / "metal" / "fvSchemes").write_text(metal_schemes, encoding="utf-8")
    (out_dir / "system" / "fluid" / "fvSolution").write_text(fluid_sol, encoding="utf-8")
    (out_dir / "system" / "metal" / "fvSolution").write_text(metal_sol, encoding="utf-8")

    # constant/fluid
    (out_dir / "constant" / "fluid" / "physicalProperties").write_text(
        f"""FoamFile {{ format ascii; class dictionary; location "constant/fluid"; object physicalProperties; }}
thermoType
{{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}}
mixture
{{
    specie          {{ molWeight 16.0425; }}
    equationOfState {{ rho {COOLANT_LCH4.density_kg_m3:.2f}; }}
    thermodynamics  {{ Cp {COOLANT_LCH4.cp_j_kg_k:.2f}; hf 0; }}
    transport       {{ mu {COOLANT_LCH4.viscosity_pa_s:.6e}; Pr {COOLANT_LCH4.prandtl:.4f}; }}
}}
""",
        encoding="utf-8",
    )
    (out_dir / "constant" / "fluid" / "momentumTransport").write_text(
        """FoamFile { format ascii; class dictionary; location "constant/fluid"; object momentumTransport; }
simulationType  RAS;
RAS
{
    model       kOmegaSST;
    turbulence  on;
}
""",
        encoding="utf-8",
    )
    (out_dir / "constant" / "fluid" / "thermophysicalTransport").write_text(
        """FoamFile { format ascii; class dictionary; location "constant/fluid"; object thermophysicalTransport; }
RAS
{
    model       eddyDiffusivity;
    Prt         0.85;
}
""",
        encoding="utf-8",
    )
    (out_dir / "constant" / "fluid" / "g").write_text(
        """FoamFile { format ascii; class uniformDimensionedVectorField; location "constant/fluid"; object g; }
dimensions [0 1 -2 0 0 0 0];
value (0 0 0);
""",
        encoding="utf-8",
    )

    # constant/metal
    (out_dir / "constant" / "metal" / "physicalProperties").write_text(
        f"""FoamFile {{ format ascii; class dictionary; location "constant/metal"; object physicalProperties; }}
thermoType
{{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIsoSolid;
    thermo          eConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleInternalEnergy;
}}
mixture
{{
    specie          {{ molWeight 63.5; }}
    equationOfState {{ rho {alloy.density_kg_m3:.1f}; }}
    transport       {{ kappa {alloy.k_w_m_k:.2f}; }}
    thermodynamics  {{ hf 0; Cv {alloy.cp_j_kg_k:.1f}; }}
}}
""",
        encoding="utf-8",
    )

    # 0/fluid fields
    (out_dir / "0" / "fluid" / "T").write_text(
        f"""FoamFile {{ format ascii; class volScalarField; location "0/fluid"; object T; }}
dimensions [temperature];
internalField uniform {t_cool_in:.2f};
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    fluidInlet  {{ type fixedValue; value $internalField; }}
    fluidOutlet {{ type inletOutlet; value $internalField; inletValue $internalField; }}
    fluid_to_metal {{ type coupledTemperature; value $internalField; }}
}}
""",
        encoding="utf-8",
    )
    (out_dir / "0" / "fluid" / "U").write_text(
        f"""FoamFile {{ format ascii; class volVectorField; location "0/fluid"; object U; }}
dimensions [velocity];
internalField uniform ({v_cool:.3f} 0 0);
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    fluidInlet  {{ type fixedValue; value $internalField; }}
    fluidOutlet {{ type zeroGradient; }}
    fluid_to_metal {{ type noSlip; }}
}}
""",
        encoding="utf-8",
    )
    (out_dir / "0" / "fluid" / "p").write_text(
        f"""FoamFile {{ format ascii; class volScalarField; location "0/fluid"; object p; }}
dimensions [pressure];
internalField uniform {COOLANT_LCH4.inlet_pressure_pa:.1f};
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    fluidInlet  {{ type calculated; value $internalField; }}
    fluidOutlet {{ type calculated; value $internalField; }}
    fluid_to_metal {{ type calculated; value $internalField; }}
}}
""",
        encoding="utf-8",
    )
    (out_dir / "0" / "fluid" / "p_rgh").write_text(
        f"""FoamFile {{ format ascii; class volScalarField; location "0/fluid"; object p_rgh; }}
dimensions [pressure];
internalField uniform {COOLANT_LCH4.inlet_pressure_pa:.1f};
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    fluidInlet  {{ type fixedFluxPressure; value $internalField; }}
    fluidOutlet {{ type fixedValue; value $internalField; }}
    fluid_to_metal {{ type fixedFluxPressure; value $internalField; }}
}}
""",
        encoding="utf-8",
    )

    # Turbulence fields for kOmegaSST (I = 5%, mixing length = 0.07 * D_h)
    k_init = 1.5 * (0.05 * v_cool) ** 2
    dh_est = 2.0 * (2.0 * w_half * h_ch) / (2.0 * w_half + h_ch)
    l_mix = 0.07 * dh_est
    omega_init = (k_init**0.5) / (0.09**0.25 * l_mix)

    (out_dir / "0" / "fluid" / "k").write_text(
        f"""FoamFile {{ format ascii; class volScalarField; location "0/fluid"; object k; }}
dimensions [0 2 -2 0 0 0 0];
internalField uniform {k_init:.4f};
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    fluidInlet     {{ type fixedValue; value $internalField; }}
    fluidOutlet    {{ type inletOutlet; inletValue $internalField; value $internalField; }}
    fluid_to_metal {{ type kqRWallFunction; value $internalField; }}
}}
""",
        encoding="utf-8",
    )
    (out_dir / "0" / "fluid" / "omega").write_text(
        f"""FoamFile {{ format ascii; class volScalarField; location "0/fluid"; object omega; }}
dimensions [0 0 -1 0 0 0 0];
internalField uniform {omega_init:.2f};
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    fluidInlet     {{ type fixedValue; value $internalField; }}
    fluidOutlet    {{ type inletOutlet; inletValue $internalField; value $internalField; }}
    fluid_to_metal {{ type omegaWallFunction; value $internalField; }}
}}
""",
        encoding="utf-8",
    )
    (out_dir / "0" / "fluid" / "nut").write_text(
        """FoamFile { format ascii; class volScalarField; location "0/fluid"; object nut; }
dimensions [0 2 -1 0 0 0 0];
internalField uniform 0;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    fluidInlet     { type calculated; value uniform 0; }
    fluidOutlet    { type calculated; value uniform 0; }
    fluid_to_metal { type nutkWallFunction; value uniform 0; }
}
""",
        encoding="utf-8",
    )
    (out_dir / "0" / "fluid" / "alphat").write_text(
        """FoamFile { format ascii; class volScalarField; location "0/fluid"; object alphat; }
dimensions [dynamicDiffusivity];
internalField uniform 0;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    fluidInlet     { type calculated; value uniform 0; }
    fluidOutlet    { type calculated; value uniform 0; }
    fluid_to_metal { type compressible::alphatWallFunction; value uniform 0; }
}
""",
        encoding="utf-8",
    )

    # 0/metal fields
    (out_dir / "0" / "metal" / "T").write_text(
        f"""FoamFile {{ format ascii; class volScalarField; location "0/metal"; object T; }}
dimensions [temperature];
internalField uniform 550.0;
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    metalEnds   {{ type zeroGradient; }}
    topOuter    {{ type zeroGradient; }}
    bottomHot
    {{
        type    externalTemperature;
        h       uniform {h_gas:.1f} [W/m^2/K];
        Ta      uniform {t_aw:.1f};
        value   $internalField;
    }}
    metal_to_fluid
    {{
        type    coupledTemperature;
        value   $internalField;
    }}
}}
""",
        encoding="utf-8",
    )

    (out_dir / "cht.foam").write_text("", encoding="utf-8")
    (out_dir / "run_cht.sh").write_text(
        """#!/usr/bin/env bash
set -e
source /opt/openfoam14/etc/bashrc
cd "$(dirname "$0")"
blockMesh
splitMeshRegions -cellZones all -defaultRegion fluid -overwrite
foamMultiRun
""",
        encoding="utf-8",
    )

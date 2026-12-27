"""Build a real watertight 3D Rao 80% bell nozzle ASCII .STL and OpenFOAM 14 snappyHexMesh case."""

import math
from pathlib import Path
from typing import List, Tuple

import numpy as np
import pandas as pd

ROOT = Path(__file__).parent
CONTOUR_CSV = ROOT / "results" / "rao_bell_contour_cad.csv"
CASE_DIR = ROOT / "openfoam_stl_3d"


def _tri_normal(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    n = np.cross(p2 - p1, p3 - p1)
    norm = float(np.linalg.norm(n))
    return n / norm if norm > 1e-18 else np.array([0.0, 0.0, 1.0])


def _write_solid(lines: List[str], name: str, tris: List[Tuple[np.ndarray, np.ndarray, np.ndarray]]) -> None:
    lines.append(f"solid {name}")
    for p1, p2, p3 in tris:
        n = _tri_normal(p1, p2, p3)
        lines.append(f"  facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}")
        lines.append("    outer loop")
        for p in (p1, p2, p3):
            lines.append(f"      vertex {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}")
        lines.append("    endloop")
        lines.append("  endfacet")
    lines.append(f"endsolid {name}")


def build_nozzle_stl(x_m: np.ndarray, r_m: np.ndarray, out_stl: Path, n_theta: int = 48) -> None:
    """Revolve 2D nozzle contour around X-axis into a watertight multi-solid ASCII STL."""
    # Downsample axial stations cleanly for fast snappyHexMesh snapping
    idx = np.linspace(0, len(x_m) - 1, 38).astype(int)
    xs = x_m[idx]
    rs = r_m[idx]
    thetas = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)

    def ring_pts(x: float, r: float) -> List[np.ndarray]:
        return [np.array([x, r * math.cos(t), r * math.sin(t)]) for t in thetas]

    wall_tris: List[Tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    for i in range(len(xs) - 1):
        r0 = ring_pts(float(xs[i]), float(rs[i]))
        r1 = ring_pts(float(xs[i + 1]), float(rs[i + 1]))
        for j in range(n_theta):
            jn = (j + 1) % n_theta
            # Outward-pointing winding
            wall_tris.append((r0[j], r0[jn], r1[jn]))
            wall_tris.append((r0[j], r1[jn], r1[j]))

    # Cap inlet (x = xs[0], outward normal -X)
    inlet_c = np.array([float(xs[0]), 0.0, 0.0])
    r_in = ring_pts(float(xs[0]), float(rs[0]))
    inlet_tris = [(inlet_c, r_in[(j + 1) % n_theta], r_in[j]) for j in range(n_theta)]

    # Cap outlet (x = xs[-1], outward normal +X)
    outlet_c = np.array([float(xs[-1]), 0.0, 0.0])
    r_out = ring_pts(float(xs[-1]), float(rs[-1]))
    outlet_tris = [(outlet_c, r_out[j], r_out[(j + 1) % n_theta]) for j in range(n_theta)]

    lines: List[str] = []
    _write_solid(lines, "nozzleWall", wall_tris)
    _write_solid(lines, "inlet", inlet_tris)
    _write_solid(lines, "outlet", outlet_tris)
    out_stl.parent.mkdir(parents=True, exist_ok=True)
    out_stl.write_text("\n".join(lines) + "\n", encoding="utf-8")
    n_tris = len(wall_tris) + len(inlet_tris) + len(outlet_tris)
    print(f"Wrote watertight 3D STL: {out_stl} ({n_tris} triangles)")


def build_openfoam_stl_case() -> None:
    df = pd.read_csv(CONTOUR_CSV)
    x_m = df["x_m"].to_numpy()
    r_m = df["y_m"].to_numpy()

    for sub in ("0", "constant/geometry", "system"):
        (CASE_DIR / sub).mkdir(parents=True, exist_ok=True)

    stl_path = CASE_DIR / "constant" / "geometry" / "rao_nozzle_3d.stl"
    build_nozzle_stl(x_m, r_m, stl_path, n_theta=48)

    # Background Cartesian box slightly enclosing the nozzle in all 3 axes
    pad = 0.010
    x0, x1 = float(x_m[0]) - pad, float(x_m[-1]) + pad
    rmax = float(np.max(r_m)) + pad

    (CASE_DIR / "system" / "blockMeshDict").write_text(
        f"""FoamFile {{ format ascii; class dictionary; location "system"; object blockMeshDict; }}
vertices
(
    ({x0:.6f} {-rmax:.6f} {-rmax:.6f})
    ({x1:.6f} {-rmax:.6f} {-rmax:.6f})
    ({x1:.6f} { rmax:.6f} {-rmax:.6f})
    ({x0:.6f} { rmax:.6f} {-rmax:.6f})
    ({x0:.6f} {-rmax:.6f} { rmax:.6f})
    ({x1:.6f} {-rmax:.6f} { rmax:.6f})
    ({x1:.6f} { rmax:.6f} { rmax:.6f})
    ({x0:.6f} { rmax:.6f} { rmax:.6f})
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (36 20 20) simpleGrading (1 1 1)
);
boundary
(
    background
    {{
        type patch;
        faces
        (
            (0 4 7 3) (2 6 5 1)
            (0 1 5 4) (3 7 6 2)
            (0 3 2 1) (4 5 6 7)
        );
    }}
);
""",
        encoding="utf-8",
    )

    (CASE_DIR / "system" / "snappyHexMeshDict").write_text(
        """FoamFile { format ascii; class dictionary; location "system"; object snappyHexMeshDict; }

#includeEtc "caseDicts/mesh/generation/snappyHexMeshDict.cfg"

castellatedMesh true;
snap            true;
addLayers       false;

geometry
{
    raoNozzle
    {
        type triSurface;
        file "rao_nozzle_3d.stl";
        regions
        {
            inlet      { name inlet; }
            outlet     { name outlet; }
            nozzleWall { name nozzleWall; }
        }
    }
}

castellatedMeshControls
{
    refinementSurfaces
    {
        raoNozzle
        {
            level (1 1);
            regions
            {
                inlet      { level (1 1); patchInfo { type patch; } }
                outlet     { level (1 1); patchInfo { type patch; } }
                nozzleWall { level (1 1); patchInfo { type wall;  } }
            }
        }
    }
    nCellsBetweenLevels 1;
    // Point strictly INSIDE the nozzle throat centerline!
    insidePoint (0.0 0.0 0.0);
}

snapControls
{
    nSmoothPatch    3;
    tolerance       2.0;
    nSolveIter      30;
    nRelaxIter      5;
}

addLayersControls
{
    relativeSizes       true;
    minThickness        0.1;
    finalLayerThickness 0.3;
    expansionRatio      1.2;
    layers {}
}
""",
        encoding="utf-8",
    )

    (CASE_DIR / "system" / "meshQualityDict").write_text(
        """FoamFile { format ascii; class dictionary; location "system"; object meshQualityDict; }
#includeEtc "caseDicts/mesh/generation/meshQualityDict.cfg"
""",
        encoding="utf-8",
    )

    # Fast 3D steady incompressible turbulent flow solver (`incompressibleFluid` = SIMPLE in OF14!)
    (CASE_DIR / "system" / "controlDict").write_text(
        """FoamFile { format ascii; class dictionary; location "system"; object controlDict; }
solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         200;
deltaT          1;
writeControl    timeStep;
writeInterval   100;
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

    (CASE_DIR / "system" / "fvSchemes").write_text(
        """FoamFile { format ascii; class dictionary; location "system"; object fvSchemes; }
ddtSchemes          { default steadyState; }
gradSchemes         { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss upwind;
    div(phi,k)      bounded Gauss upwind;
    div(phi,omega)  bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes    { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes       { default corrected; }
wallDist            { method meshWave; }
""",
        encoding="utf-8",
    )

    (CASE_DIR / "system" / "fvSolution").write_text(
        """FoamFile { format ascii; class dictionary; location "system"; object fvSolution; }
solvers
{
    p               { solver GAMG; smoother GaussSeidel; tolerance 1e-6; relTol 0.05; }
    "(U|k|omega)"   { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 1;
    residualControl { p 1e-4; U 1e-4; "(k|omega)" 1e-4; }
}
relaxationFactors
{
    fields    { p 0.3; }
    equations { U 0.7; k 0.7; omega 0.7; }
}
""",
        encoding="utf-8",
    )

    (CASE_DIR / "constant" / "physicalProperties").write_text(
        """FoamFile { format ascii; class dictionary; location "constant"; object physicalProperties; }
viscosityModel constant;
nu             1.5e-5;
""",
        encoding="utf-8",
    )

    (CASE_DIR / "constant" / "momentumTransport").write_text(
        """FoamFile { format ascii; class dictionary; location "constant"; object momentumTransport; }
simulationType  RAS;
RAS
{
    model       kOmegaSST;
    turbulence  on;
}
""",
        encoding="utf-8",
    )

    # Boundary conditions (cold-flow 3D nozzle test: U_in = 15 m/s -> accelerates through throat!)
    (CASE_DIR / "0" / "U").write_text(
        """FoamFile { format ascii; class volVectorField; location "0"; object U; }
dimensions [velocity];
internalField uniform (15 0 0);
boundaryField
{
    inlet      { type fixedValue; value uniform (15 0 0); }
    outlet     { type inletOutlet; inletValue uniform (0 0 0); value uniform (15 0 0); }
    nozzleWall { type noSlip; }
}
""",
        encoding="utf-8",
    )
    (CASE_DIR / "0" / "p").write_text(
        """FoamFile { format ascii; class volScalarField; location "0"; object p; }
dimensions [kinematicPressure];
internalField uniform 0;
boundaryField
{
    inlet      { type zeroGradient; }
    outlet     { type fixedValue; value uniform 0; }
    nozzleWall { type zeroGradient; }
}
""",
        encoding="utf-8",
    )
    (CASE_DIR / "0" / "k").write_text(
        """FoamFile { format ascii; class volScalarField; location "0"; object k; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0.84;
boundaryField
{
    inlet      { type fixedValue; value uniform 0.84; }
    outlet     { type inletOutlet; inletValue uniform 0.84; value uniform 0.84; }
    nozzleWall { type kqRWallFunction; value uniform 0.84; }
}
""",
        encoding="utf-8",
    )
    (CASE_DIR / "0" / "omega").write_text(
        """FoamFile { format ascii; class volScalarField; location "0"; object omega; }
dimensions [0 0 -1 0 0 0 0];
internalField uniform 150;
boundaryField
{
    inlet      { type fixedValue; value uniform 150; }
    outlet     { type inletOutlet; inletValue uniform 150; value uniform 150; }
    nozzleWall { type omegaWallFunction; value uniform 150; }
}
""",
        encoding="utf-8",
    )
    (CASE_DIR / "0" / "nut").write_text(
        """FoamFile { format ascii; class volScalarField; location "0"; object nut; }
dimensions [0 2 -1 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet      { type calculated; value uniform 0; }
    outlet     { type calculated; value uniform 0; }
    nozzleWall { type nutkWallFunction; value uniform 0; }
}
""",
        encoding="utf-8",
    )

    (CASE_DIR / "stl_nozzle_3d.foam").write_text("", encoding="utf-8")
    (CASE_DIR / "run_stl.sh").write_text(
        """#!/usr/bin/env bash
set -e
source /opt/openfoam14/etc/bashrc
cd "$(dirname "$0")"
blockMesh
snappyHexMesh -overwrite
checkMesh
foamRun
""",
        encoding="utf-8",
    )


if __name__ == "__main__":
    build_openfoam_stl_case()

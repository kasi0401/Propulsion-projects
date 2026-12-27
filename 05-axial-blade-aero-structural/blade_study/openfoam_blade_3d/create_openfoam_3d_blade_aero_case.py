"""Build OpenFOAM 14 3D single-passage aero CFD case importing twisted_compressor_blade_3d.stl."""

from pathlib import Path
import shutil

ROOT = Path(__file__).parent
SRC_STL = ROOT / "results" / "twisted_compressor_blade_3d.stl"
CASE_DIR = ROOT / "openfoam_blade_3d"


def main() -> None:
    for sub in ("0", "constant/geometry", "system"):
        (CASE_DIR / sub).mkdir(parents=True, exist_ok=True)
    shutil.copy2(SRC_STL, CASE_DIR / "constant" / "geometry" / "blade.stl")

    # Single-passage flow box around the twisted blade:
    # Blade sits roughly x in [-0.02, +0.02], y in [-0.02, +0.02], z in [0.18, 0.28]
    (CASE_DIR / "system" / "blockMeshDict").write_text(
        """FoamFile { format ascii; class dictionary; location "system"; object blockMeshDict; }
vertices
(
    (-0.080 -0.055 0.180)
    ( 0.100 -0.055 0.180)
    ( 0.100  0.055 0.180)
    (-0.080  0.055 0.180)
    (-0.080 -0.055 0.280)
    ( 0.100 -0.055 0.280)
    ( 0.100  0.055 0.280)
    (-0.080  0.055 0.280)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (36 22 20) simpleGrading (1 1 1)
);
boundary
(
    inlet      { type patch; faces ((0 4 7 3)); }
    outlet     { type patch; faces ((2 6 5 1)); }
    sides      { type symmetry; faces ((0 1 5 4) (3 7 6 2)); }
    hubWall    { type wall; faces ((0 3 2 1)); }
    shroudWall { type wall; faces ((4 5 6 7)); }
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
    blade
    {
        type triSurface;
        file "blade.stl";
    }
}

castellatedMeshControls
{
    refinementSurfaces
    {
        blade
        {
            level (1 2);
            patchInfo { type wall; }
        }
    }
    nCellsBetweenLevels 1;
    // Point strictly OUTSIDE the blade inside the flow passage!
    insidePoint (-0.050 0.030 0.230);
}

snapControls
{
    nSmoothPatch 3;
    tolerance    2.0;
    nSolveIter   30;
    nRelaxIter   5;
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

    (CASE_DIR / "system" / "controlDict").write_text(
        """FoamFile { format ascii; class dictionary; location "system"; object controlDict; }
solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         250;
deltaT          1;
writeControl    timeStep;
writeInterval   250;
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
    p             { solver GAMG; smoother GaussSeidel; tolerance 1e-6; relTol 0.05; }
    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-6; relTol 0.1; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 1;
    residualControl { p 1e-4; U 1e-4; "(k|omega)" 1e-4; }
}
relaxationFactors
{
    fields    { p 0.3; }
    equations { U 0.6; k 0.7; omega 0.7; }
}
""",
        encoding="utf-8",
    )

    (CASE_DIR / "constant" / "physicalProperties").write_text(
        """FoamFile { format ascii; class dictionary; location "constant"; object physicalProperties; }
viscosityModel constant;
nu             2.0e-5;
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

    # Relative flow angle matching midspan blade stagger (~54 deg) -> W1_x = 165, W1_y = 227 scaled smoothly to 60 m/s cold cascade check
    # Using exact angle direction (0.583, 0.812, 0) * 60 m/s = (35.0, 48.7, 0)
    (CASE_DIR / "0" / "U").write_text(
        """FoamFile { format ascii; class volVectorField; location "0"; object U; }
dimensions [velocity];
internalField uniform (45 30 0);
boundaryField
{
    inlet      { type fixedValue; value uniform (45 30 0); }
    outlet     { type inletOutlet; inletValue uniform (0 0 0); value uniform (45 30 0); }
    sides      { type symmetry; }
    hubWall    { type slip; }
    shroudWall { type slip; }
    blade      { type noSlip; }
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
    sides      { type symmetry; }
    hubWall    { type zeroGradient; }
    shroudWall { type zeroGradient; }
    blade      { type zeroGradient; }
}
""",
        encoding="utf-8",
    )
    (CASE_DIR / "0" / "k").write_text(
        """FoamFile { format ascii; class volScalarField; location "0"; object k; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 10.9;
boundaryField
{
    inlet      { type fixedValue; value uniform 10.9; }
    outlet     { type inletOutlet; inletValue uniform 10.9; value uniform 10.9; }
    sides      { type symmetry; }
    hubWall    { type kqRWallFunction; value uniform 10.9; }
    shroudWall { type kqRWallFunction; value uniform 10.9; }
    blade      { type kqRWallFunction; value uniform 10.9; }
}
""",
        encoding="utf-8",
    )
    (CASE_DIR / "0" / "omega").write_text(
        """FoamFile { format ascii; class volScalarField; location "0"; object omega; }
dimensions [0 0 -1 0 0 0 0];
internalField uniform 800;
boundaryField
{
    inlet      { type fixedValue; value uniform 800; }
    outlet     { type inletOutlet; inletValue uniform 800; value uniform 800; }
    sides      { type symmetry; }
    hubWall    { type omegaWallFunction; value uniform 800; }
    shroudWall { type omegaWallFunction; value uniform 800; }
    blade      { type omegaWallFunction; value uniform 800; }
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
    sides      { type symmetry; }
    hubWall    { type nutkWallFunction; value uniform 0; }
    shroudWall { type nutkWallFunction; value uniform 0; }
    blade      { type nutkWallFunction; value uniform 0; }
}
""",
        encoding="utf-8",
    )
    (CASE_DIR / "blade_aero.foam").write_text("", encoding="utf-8")
    print(f"Prepared OpenFOAM 14 3D blade aero case at: {CASE_DIR}")


if __name__ == "__main__":
    main()

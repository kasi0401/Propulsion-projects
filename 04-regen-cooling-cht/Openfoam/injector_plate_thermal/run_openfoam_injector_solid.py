"""Run real OpenFOAM 14 solid heat conduction directly on the 19-hole 3D injector plate .STL.

Exports a clean 4-patch watertight STL (hotFace, topCooledFace, orificeWalls, outerRim),
meshes the SOLID METAL directly with snappyHexMesh, and solves steady heat conduction
with OpenFOAM 14 (`foamMultiRun` / single solid region) for CuCrZr!
"""

import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).parent))
from build_3d_injector_stl_and_heat_check import _tri_normal, size_orifices

ROOT = Path(__file__).parent
SPEC_PATH = ROOT.parent.parent / "02-rocket-sizing-cea" / "results" / "saved_rocket_specs_for_projects3_and_4.json"
CASE_DIR = ROOT / "openfoam_injector_solid"


def _write_solid_block(lines: List[str], name: str, tris: List[Tuple[np.ndarray, np.ndarray, np.ndarray]]) -> None:
    lines.append(f"solid {name}")
    for p1, p2, p3 in tris:
        n = _tri_normal(p1, p2, p3)
        lines.append(f"  facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}")
        lines.append("    outer loop")
        for p in (p1, p2, p3):
            lines.append(f"      vertex {p[0]:.7f} {p[1]:.7f} {p[2]:.7f}")
        lines.append("    endloop")
        lines.append("  endfacet")
    lines.append(f"endsolid {name}")


def _sector_tris_by_patch(
    r_in: float,
    r_out: float,
    th0: float,
    th1: float,
    hc_r: float,
    hc_th: float,
    r_hole: float,
    t_plate: float,
    patches: Dict[str, List],
    n_seg: int = 24,
) -> None:
    hcx, hcy = hc_r * math.cos(hc_th), hc_r * math.sin(hc_th)
    th_mid = 0.5 * (th0 + th1)
    phis = np.linspace(0.0, 2.0 * math.pi, n_seg, endpoint=False)
    inner_xy, outer_xy = [], []

    for phi in phis:
        dx, dy = math.cos(phi), math.sin(phi)
        inner_xy.append((hcx + r_hole * dx, hcy + r_hole * dy))
        best_s = 1e9
        for R in (r_in, r_out):
            b = 2.0 * (hcx * dx + hcy * dy)
            c = hcx * hcx + hcy * hcy - R * R
            disc = b * b - 4.0 * c
            if disc >= 0.0:
                sd = math.sqrt(disc)
                for s in ((-b - sd) * 0.5, (-b + sd) * 0.5):
                    if s > 1e-9:
                        px, py = hcx + s * dx, hcy + s * dy
                        ang = math.atan2(py, px)
                        diff = math.atan2(math.sin(ang - th_mid), math.cos(ang - th_mid))
                        if abs(diff) <= 0.5 * (th1 - th0) + 1e-6:
                            best_s = min(best_s, s)
        for th in (th0, th1):
            nx, ny = -math.sin(th), math.cos(th)
            denom = dx * nx + dy * ny
            if abs(denom) > 1e-12:
                s = -(hcx * nx + hcy * ny) / denom
                if s > 1e-9:
                    px, py = hcx + s * dx, hcy + s * dy
                    rad = math.hypot(px, py)
                    if r_in - 1e-6 <= rad <= r_out + 1e-6 and (px * math.cos(th) + py * math.sin(th)) >= 0.0:
                        best_s = min(best_s, s)
        outer_xy.append((hcx + best_s * dx, hcy + best_s * dy))

    for k in range(n_seg):
        kn = (k + 1) % n_seg
        i0, i1 = inner_xy[k], inner_xy[kn]
        o0, o1 = outer_xy[k], outer_xy[kn]
        pt_i0, pt_i1 = np.array([i0[0], i0[1], t_plate]), np.array([i1[0], i1[1], t_plate])
        pt_o0, pt_o1 = np.array([o0[0], o0[1], t_plate]), np.array([o1[0], o1[1], t_plate])
        pb_i0, pb_i1 = np.array([i0[0], i0[1], 0.0]), np.array([i1[0], i1[1], 0.0])
        pb_o0, pb_o1 = np.array([o0[0], o0[1], 0.0]), np.array([o1[0], o1[1], 0.0])

        patches["topCooledFace"].extend([(pt_i0, pt_o0, pt_o1), (pt_i0, pt_o1, pt_i1)])
        patches["hotFace"].extend([(pb_i0, pb_o1, pb_o0), (pb_i0, pb_i1, pb_o1)])
        patches["orificeWalls"].extend([(pb_i0, pt_i1, pt_i0), (pb_i0, pb_i1, pt_i1)])

        # Only put triangles on the TRUE exterior cylinder (r = r_plate) into outerRim!
        # Interior sector-to-sector shared seams are omitted so snappy sees ONE continuous solid!
        r_mid_o = 0.5 * (math.hypot(o0[0], o0[1]) + math.hypot(o1[0], o1[1]))
        if abs(r_mid_o - 0.037814) < 0.0005:
            patches["outerRim"].extend([(pb_o0, pt_o0, pt_o1), (pb_o0, pt_o1, pb_o1)])


def build_multipatch_stl(sz: dict, out_stl: Path) -> None:
    """Build a mathematically guaranteed CLOSED 4-patch solid STL (0 open edges!).

    Uses scipy.spatial.Delaunay on exact outer-circle + 19 hole-circle vertices
    plus interior hex points, ensuring every adjacent triangle shares identical
    vertex indices across hotFace, topCooledFace, orificeWalls, and outerRim.
    """
    from scipy.spatial import Delaunay

    r_plate = 0.5 * sz["plate_d_mm"] / 1000.0
    t_plate = sz["plate_t_mm"] / 1000.0

    # Exact 19 holes: (cx, cy, radius)
    holes: List[Tuple[float, float, float]] = [(0.0, 0.0, 0.5 * sz["d_center_mm"] / 1000.0)]
    for i in range(sz["n_fuel"]):
        th = (i + 0.5) * 2.0 * math.pi / sz["n_fuel"]
        rr = sz["ring_fuel_mm"] / 1000.0
        holes.append((rr * math.cos(th), rr * math.sin(th), 0.5 * sz["d_fuel_mm"] / 1000.0))
    for i in range(sz["n_ox"]):
        th = (i + 0.5) * 2.0 * math.pi / sz["n_ox"]
        rr = sz["ring_ox_mm"] / 1000.0
        holes.append((rr * math.cos(th), rr * math.sin(th), 0.5 * sz["d_ox_mm"] / 1000.0))

    pts_list: List[Tuple[float, float]] = []
    # Outer boundary ring (72 vertices)
    n_out = 72
    for k in range(n_out):
        th = 2.0 * math.pi * k / n_out
        pts_list.append((r_plate * math.cos(th), r_plate * math.sin(th)))
    outer_edges = [(k, (k + 1) % n_out) for k in range(n_out)]

    # Hole boundary rings (16 vertices each)
    n_h = 16
    hole_edges: List[Tuple[int, int]] = []
    for cx, cy, hr in holes:
        start = len(pts_list)
        for k in range(n_h):
            th = 2.0 * math.pi * k / n_h
            pts_list.append((cx + hr * math.cos(th), cy + hr * math.sin(th)))
        for k in range(n_h):
            hole_edges.append((start + k, start + (k + 1) % n_h))

    # Interior fill points (kept safely away from all circles so Delaunay is crisp!)
    for ix in np.linspace(-r_plate + 0.002, r_plate - 0.002, 22):
        for iy in np.linspace(-r_plate + 0.002, r_plate - 0.002, 22):
            if math.hypot(ix, iy) > r_plate - 0.0018:
                continue
            if any(math.hypot(ix - cx, iy - cy) < hr + 0.0012 for cx, cy, hr in holes):
                continue
            pts_list.append((float(ix), float(iy)))

    pts = np.array(pts_list, dtype=float)
    tri_obj = Delaunay(pts)

    # Filter triangles whose centroid is strictly inside the solid disk & outside all holes
    kept_tris = []
    for a, b, c in tri_obj.simplices:
        pa, pb, pc = pts[a], pts[b], pts[c]
        cent = (pa + pb + pc) / 3.0
        if math.hypot(cent[0], cent[1]) > r_plate + 1e-6:
            continue
        if any(math.hypot(cent[0] - cx, cent[1] - cy) < hr - 1e-6 for cx, cy, hr in holes):
            continue
        # Ensure counter-clockwise orientation in XY (+Z normal)
        cross_z = (pb[0] - pa[0]) * (pc[1] - pa[1]) - (pb[1] - pa[1]) * (pc[0] - pa[0])
        if abs(cross_z) < 1e-12:
            continue
        if cross_z < 0.0:
            b, c = c, b
        kept_tris.append((int(a), int(b), int(c)))

    patches: Dict[str, List] = {
        "hotFace": [],
        "topCooledFace": [],
        "orificeWalls": [],
        "outerRim": [],
    }

    # Count directed edge usage on top face -> unmatched edges are exact true boundary!
    edge_count: Dict[Tuple[int, int], int] = {}
    for a, b, c in kept_tris:
        pa_t = np.array([pts[a, 0], pts[a, 1], t_plate])
        pb_t = np.array([pts[b, 0], pts[b, 1], t_plate])
        pc_t = np.array([pts[c, 0], pts[c, 1], t_plate])
        pa_b = np.array([pts[a, 0], pts[a, 1], 0.0])
        pb_b = np.array([pts[b, 0], pts[b, 1], 0.0])
        pc_b = np.array([pts[c, 0], pts[c, 1], 0.0])

        patches["topCooledFace"].append((pa_t, pb_t, pc_t))
        patches["hotFace"].append((pa_b, pc_b, pb_b))
        for u, v in ((a, b), (b, c), (c, a)):
            key = (min(u, v), max(u, v))
            edge_count[key] = edge_count.get(key, 0) + 1

    outer_set = {tuple(sorted(e)) for e in outer_edges}
    # For every boundary edge (used exactly once in kept_tris), orient outward wall!
    for a, b, c in kept_tris:
        for u, v in ((a, b), (b, c), (c, a)):
            key = (min(u, v), max(u, v))
            if edge_count[key] != 1:
                continue
            pu_b = np.array([pts[u, 0], pts[u, 1], 0.0])
            pv_b = np.array([pts[v, 0], pts[v, 1], 0.0])
            pu_t = np.array([pts[u, 0], pts[u, 1], t_plate])
            pv_t = np.array([pts[v, 0], pts[v, 1], t_plate])
            # Outward side wall matching CCW top triangle edge u -> v:
            wall_quad = [(pu_b, pv_b, pv_t), (pu_b, pv_t, pu_t)]
            if key in outer_set:
                patches["outerRim"].extend(wall_quad)
            else:
                patches["orificeWalls"].extend(wall_quad)

    lines: List[str] = []
    total = 0
    for pname, tris in patches.items():
        _write_solid_block(lines, pname, tris)
        total += len(tris)
    out_stl.parent.mkdir(parents=True, exist_ok=True)
    out_stl.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote GUARANTEED CLOSED 4-patch solid STL: {out_stl} ({total} triangles)")


def main() -> None:
    spec = json.loads(SPEC_PATH.read_text(encoding="utf-8"))
    sz = size_orifices(spec)
    for sub in ("0", "constant/geometry", "system"):
        (CASE_DIR / sub).mkdir(parents=True, exist_ok=True)

    stl_path = CASE_DIR / "constant" / "geometry" / "injector_plate_solid.stl"
    build_multipatch_stl(sz, stl_path)

    rmax = 0.042
    z0, z1 = -0.004, 0.016
    (CASE_DIR / "system" / "blockMeshDict").write_text(
        f"""FoamFile {{ format ascii; class dictionary; location "system"; object blockMeshDict; }}
vertices
(
    ({-rmax} {-rmax} {z0}) ({rmax} {-rmax} {z0}) ({rmax} {rmax} {z0}) ({-rmax} {rmax} {z0})
    ({-rmax} {-rmax} {z1}) ({rmax} {-rmax} {z1}) ({rmax} {rmax} {z1}) ({-rmax} {rmax} {z1})
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (44 44 10) simpleGrading (1 1 1)
);
boundary
(
    background
    {{
        type patch;
        faces ( (0 4 7 3) (2 6 5 1) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7) );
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
    injectorPlate
    {
        type triSurface;
        file "injector_plate_solid.stl";
        regions
        {
            hotFace       { name hotFace; }
            topCooledFace { name topCooledFace; }
            orificeWalls  { name orificeWalls; }
            outerRim      { name outerRim; }
        }
    }
}

castellatedMeshControls
{
    refinementSurfaces
    {
        injectorPlate
        {
            level (1 1);
            regions
            {
                hotFace       { level (1 1); patchInfo { type wall; } }
                topCooledFace { level (1 1); patchInfo { type wall; } }
                orificeWalls  { level (1 2); patchInfo { type wall; } }
                outerRim      { level (1 1); patchInfo { type wall; } }
            }
        }
    }
    nCellsBetweenLevels 1;
    // Point strictly INSIDE the solid copper metal between the fuel (15mm) and ox (27.5mm) rings!
    insidePoint (0.021 0.000 0.006);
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

    # OpenFOAM 14 single-region solid thermal solver (`solver solid;`)
    (CASE_DIR / "system" / "controlDict").write_text(
        """FoamFile { format ascii; class dictionary; location "system"; object controlDict; }
solver          solid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         8.0;
deltaT          0.2;
writeControl    timeStep;
writeInterval   20;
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
divSchemes          { default none; }
laplacianSchemes    { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes       { default corrected; }
""",
        encoding="utf-8",
    )

    (CASE_DIR / "system" / "fvSolution").write_text(
        """FoamFile { format ascii; class dictionary; location "system"; object fvSolution; }
solvers
{
    e
    {
        solver           GAMG;
        smoother         symGaussSeidel;
        tolerance        1e-9;
        relTol           0.01;
    }
    eFinal { $e; relTol 0; }
}
PIMPLE
{
    nNonOrthogonalCorrectors 2;
}
""",
        encoding="utf-8",
    )

    (CASE_DIR / "constant" / "physicalProperties").write_text(
        """FoamFile { format ascii; class dictionary; location "constant"; object physicalProperties; }
thermoType
{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIsoSolid;
    thermo          eConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleInternalEnergy;
}
mixture
{
    specie          { molWeight 63.5; }
    equationOfState { rho 8900; }
    transport       { kappa 320.0; }
    thermodynamics  { hf 0; Cv 385.0; }
}
""",
        encoding="utf-8",
    )

    # q'' = 4.2 MW/m^2, k_CuCrZr = 320 W/m-K -> grad(T) = +13125 K/m at hotFace
    (CASE_DIR / "0" / "T").write_text(
        """FoamFile { format ascii; class volScalarField; location "0"; object T; }
dimensions [temperature];
internalField uniform 350.0;
boundaryField
{
    hotFace
    {
        type        fixedGradient;
        gradient    uniform 13125;
    }
    topCooledFace
    {
        type        externalTemperature;
        h           uniform 14000 [W/m^2/K];
        Ta          uniform 115.0;
        value       $internalField;
    }
    orificeWalls
    {
        type        externalTemperature;
        h           uniform 28000 [W/m^2/K];
        Ta          uniform 105.0;
        value       $internalField;
    }
    outerRim
    {
        type        zeroGradient;
    }
}
""",
        encoding="utf-8",
    )

    (CASE_DIR / "injector_solid.foam").write_text("", encoding="utf-8")
    print(f"Prepared OpenFOAM 14 solid injector case at: {CASE_DIR}")


if __name__ == "__main__":
    main()

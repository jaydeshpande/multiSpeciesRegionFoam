#!/usr/bin/env python3
"""
ucgen.py - generate multiSpeciesRegionFoam cases for one hollow fibre of a
membrane contactor (2-D axisymmetric wedge, axis along x).

Modes
  graetz : lumen only, wall concentration fixed at 0      (verification V1)
  robin  : lumen + membrane, membrane outer face C=0     (verification V2)
  full   : lumen + membrane + shell (Happel free-surface cell), counter-current

Regions and radii
  lumen    r_a .. r_i    (r_a = 1e-3 r_i, slip/zero-flux inner boundary)
  membrane r_i .. r_o    (gas-filled pores; C = pore-gas concentration)
  shell    r_o .. r_H    (Happel radius r_H = r_o / sqrt(phi); free surface)

Lumen flows +x (inlet x=0); shell flows -x (inlet x=L).
Velocity inlets carry the fully developed profiles (Poiseuille in the lumen,
Happel annulus in the shell), so the Graetz references apply exactly.

Interfaces use sievertsCoupledMixed with partition linear:
  liquid side  Ks = 1,  KsNbr = K   (K = C_gas/C_liquid, dimensionless Henry)
  gas side     Ks = K,  KsNbr = 1
Usage: python3 ucgen.py spec.json   (spec: see make_spec() in campaign.py)
"""
import json, math, os, sys

WEDGE = math.radians(2.5)
HDR = """FoamFile
{{
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
"""


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def foam(cls, loc, obj, body):
    return HDR.format(cls=cls, loc=loc, obj=obj) + body + "\n"


# --------------------------------------------------------------------------
# geometry helpers
# --------------------------------------------------------------------------
def graded_nodes(a, b, n, ratio):
    """blockMesh simpleGrading node positions: last/first cell = ratio."""
    if n == 1 or abs(ratio - 1.0) < 1e-12:
        return [a + (b - a) * i / n for i in range(n + 1)]
    r = ratio ** (1.0 / (n - 1))
    d0 = (b - a) * (1 - r) / (1 - r ** n)
    x = [a]
    for i in range(n):
        x.append(x[-1] + d0 * r ** i)
    x[-1] = b
    return x


def lumen_profile(U, ri):
    # u(r) = 2U (1 - r^2/ri^2); fixedProfile coordinate s = y = r cos(theta)
    return lambda r: 2.0 * U * (1.0 - (r / ri) ** 2)


def happel_profile(U, ro, rH):
    # u = A (ro^2 - r^2 + 2 rH^2 ln(r/ro)), du/dr(rH) = 0, u(ro) = 0
    def shape(r):
        return ro ** 2 - r ** 2 + 2 * rH ** 2 * math.log(r / ro)
    # mean over annulus: int u 2 pi r dr / (pi (rH^2-ro^2))
    n = 4000
    s = 0.0
    for k in range(n):
        r = ro + (rH - ro) * (k + 0.5) / n
        s += shape(r) * 2 * r * (rH - ro) / n
    mean_shape = s / (rH ** 2 - ro ** 2)
    A = U / mean_shape
    return lambda r: A * shape(r)


def profile_table(fun, r0, r1, sign, n=400):
    rows = []
    for k in range(n + 1):
        r = r0 + (r1 - r0) * k / n
        s = r                     # face-centre y = r (vertices at y = r)
        rows.append("        ({:.9e} ({:.9e} 0 0))".format(s, sign * fun(r)))
    return "(\n" + "\n".join(rows) + "\n    )"


# --------------------------------------------------------------------------
# mesh
# --------------------------------------------------------------------------
def block_mesh(sp):
    g = sp["geom"]; m = sp["mesh"]
    ri, ro, L = g["r_i"], g["r_o"], g["L"]
    ra = 1e-3 * ri
    radii = [ra, ri]
    blocks = [("lumen", m["nl"], m["gl"])]
    if sp["mode"] in ("robin", "full"):
        radii.append(ro); blocks.append(("membrane", m["nm"], 1.0))
    if sp["mode"] == "full":
        radii.append(g["r_H"]); blocks.append(("shell", m["ns"], m["gs"]))
    # Vertices at y = r, z = +-r tan(theta): the planar wedge is then exactly similar
    # to the axisymmetric geometry (dA proportional to y dy, wall face centre at y = r).
    # (y = r cos(theta) would shrink every radius by cos(theta), a 0.1 % geometric bias.)
    c, s = 1.0, math.tan(WEDGE)
    pts = []
    for r in radii:              # index = 4*j + {0:(x0,-),1:(x1,-),2:(x0,+),3:(x1,+)}
        pts += [(0, r * c, -r * s), (L, r * c, -r * s), (0, r * c, r * s), (L, r * c, r * s)]
    P = lambda j, k: 4 * j + k
    vtx = "\n".join("    ({:.10e} {:.10e} {:.10e})".format(*p) for p in pts)
    hexes, patches = [], {}
    for j, (zone, nr, gr) in enumerate(blocks):
        v = [P(j, 0), P(j, 1), P(j + 1, 1), P(j + 1, 0), P(j, 2), P(j, 3), P(j + 1, 3), P(j + 1, 2)]
        hexes.append("    hex ({}) {} ({} {} 1) simpleGrading (1 {} 1)".format(
            " ".join(map(str, v)), zone, m["nx"], nr, gr))
        x0 = "({} {} {} {})".format(P(j, 0), P(j, 2), P(j + 1, 2), P(j + 1, 0))
        x1 = "({} {} {} {})".format(P(j, 1), P(j + 1, 1), P(j + 1, 3), P(j, 3))
        patches.setdefault(zone + "_x0", ("patch", []))[1].append(x0)
        patches.setdefault(zone + "_x1", ("patch", []))[1].append(x1)
        patches.setdefault("front", ("wedge", []))[1].append(
            "({} {} {} {})".format(P(j, 0), P(j + 1, 0), P(j + 1, 1), P(j, 1)))
        patches.setdefault("back", ("wedge", []))[1].append(
            "({} {} {} {})".format(P(j, 2), P(j, 3), P(j + 1, 3), P(j + 1, 2)))
    patches["axis"] = ("patch", ["({} {} {} {})".format(P(0, 0), P(0, 1), P(0, 3), P(0, 2))])
    jt = len(blocks)
    patches["outer"] = ("patch", ["({} {} {} {})".format(P(jt, 0), P(jt, 2), P(jt, 3), P(jt, 1))])
    pl = []
    for name, (typ, faces) in patches.items():
        pl.append("    {}\n    {{\n        type {};\n        faces\n        (\n{}\n        );\n    }}".format(
            name, typ, "\n".join("            " + f for f in faces)))
    body = ("convertToMeters 1;\n\nvertices\n(\n{}\n);\n\nblocks\n(\n{}\n);\n\nedges ();\n\n"
            "boundary\n(\n{}\n);\n").format(vtx, "\n".join(hexes), "\n".join(pl))
    return foam("dictionary", "system", "blockMeshDict", body), [b[0] for b in blocks]


# --------------------------------------------------------------------------
# region files
# --------------------------------------------------------------------------
def fluid_phys(nu, rho=998.0):
    return ("viscosityModel  Newtonian;\nnu              [0 2 -1 0 0 0 0] {:.6e};\n"
            "rho             {};\nCp              4180;\nmixture\n{{\n    transport\n    {{\n"
            "        kappa   0.6;\n    }}\n}}\n").format(nu, rho)


SOLID_PHYS = """thermoType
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
    specie          { molWeight 42; }
    transport       { kappa 0.2; }
    thermodynamics  { hf 0; Cv 1900; }
    equationOfState { rho 900; }
}
"""


def species_props(species, key):
    names = [s["name"] for s in species]
    body = "speciesList ({});\n\n".format(" ".join(names))
    for s in species:
        body += "{}\n{{\n    D {{ X0 [0 2 -1 0 0 0 0] {:.6e}; Ea 0; }}\n}}\n\n".format(s["name"], s[key])
    return body


def schemes(species, fluid, steady=True):
    div = "    default none;\n"
    if fluid:
        div += "    div(phi,U) Gauss linear;\n    div(phi,T) Gauss upwind;\n"
        for s in species:
            div += "    div(phi,{0}) Gauss {1};\n".format(s["name"], "linearUpwind grad({})".format(s["name"]))
    if steady:
        ddt = "ddtSchemes { default steadyState; }\n" if fluid else "ddtSchemes { default steadyState; ddt(rho,e) Euler; }\n"
    else:
        ddt = "ddtSchemes { default Euler; }\n"
    return (ddt + "gradSchemes { default Gauss linear; }\n"
            "divSchemes\n{\n" + div + "}\nlaplacianSchemes { default Gauss linear corrected; }\n"
            "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n")


def solution(fluid):
    if fluid:
        s = ('solvers\n{\n    "C_.*"\n    {\n        solver PBiCGStab;\n        preconditioner DILU;\n'
             '        tolerance 1e-13;\n        relTol 0.001;\n    }\n')
    else:
        s = ('solvers\n{\n    "C_.*"\n    {\n        solver PCG;\n        preconditioner DIC;\n'
             '        tolerance 1e-13;\n        relTol 0.001;\n    }\n')
    if fluid:
        s += ('    p { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; }\n'
              '    pFinal { $p; relTol 0; }\n'
              '    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0.001; }\n'
              '    UFinal { $U; }\n'
              '    "T.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0.1; }\n}\n'
              'PIMPLE\n{\n    flow no;\n    momentumPredictor no;\n    nOuterCorrectors 1;\n    nCorrectors 1;\n'
              '    nNonOrthogonalCorrectors 0;\n}\n')
    else:
        s += ('    "e.*" { solver PCG; preconditioner DIC; tolerance 1e-6; relTol 0.1; }\n}\n'
              'PIMPLE\n{\n    nNonOrthogonalCorrectors 0;\n}\n')
    s += "relaxationFactors\n{\n    equations\n    {\n        \".*\" 1;\n    }\n}\n"
    return s


def coupled(nbr, Kself, Knbr):
    return ("        type sievertsCoupledMixed;\n        partition linear;\n        nbrField {nbr};\n"
            "        Ks    {{ X0 [0 -3 0 0 1 0 0] {ks:.10e}; Ea 0; }}\n"
            "        KsNbr {{ X0 [0 -3 0 0 1 0 0] {kn:.10e}; Ea 0; }}\n"
            "        value uniform 0;\n").format(nbr=nbr, ks=Kself, kn=Knbr)


def field(cls, dims, internal, patches, region):
    b = "dimensions {};\ninternalField {};\nboundaryField\n{{\n".format(dims, internal)
    for n, txt in patches.items():
        b += "    {}\n    {{\n{}    }}\n".format(n, txt)
    b += '    ".*"\n    {\n        type zeroGradient;\n    }\n    "(front|back)"\n    {\n        type wedge;\n    }\n}\n'
    return foam(cls, "0/" + region, cls_obj(cls), b)


def cls_obj(cls):
    return "field"


def write_case(sp):
    root = sp["case"]
    g, fl = sp["geom"], sp["flow"]
    species = sp["species"]
    mode = sp["mode"]
    T0 = sp.get("T", 294.15)
    bmd, regions = block_mesh(sp)
    write(os.path.join(root, "system/blockMeshDict"), bmd)

    solvers = {"lumen": "speciesFluid", "membrane": "speciesSolid", "shell": "speciesFluid"}
    rs = "\n".join("    {} {};".format(r, solvers[r]) for r in regions)
    fos = functions(sp, regions)
    ctrl = ("application foamMultiRun;\nregionSolvers\n{{\n{}\n}}\n"
            'libs ("libspeciesTransport.so" "libspeciesCoupling.so" "libspeciesSolid.so" "libspeciesFluid.so");\n'
            "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime {};\ndeltaT {};\n"
            "writeControl runTime;\nwriteInterval {};\npurgeWrite 2;\nwriteFormat ascii;\nwritePrecision 12;\n"
            "writeCompression off;\ntimeFormat general;\ntimePrecision 8;\nrunTimeModifiable no;\n"
            "functions\n{{\n{}\n}}\n").format(rs, sp["time"]["end"], sp["time"]["dt"], sp["time"]["write"], fos)
    write(os.path.join(root, "system/controlDict"), foam("dictionary", "system", "controlDict", ctrl))
    write(os.path.join(root, "system/fvSchemes"), foam("dictionary", "system", "fvSchemes",
          "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\n"
          "laplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\n"
          "snGradSchemes { default corrected; }\n"))
    write(os.path.join(root, "system/fvSolution"), foam("dictionary", "system", "fvSolution",
          "PIMPLE\n{{\n    nOuterCorrectors {};\n}}\n".format(sp["time"].get("nOuter", 2))))

    ri, ro = g["r_i"], g["r_o"]
    for r in regions:
        fluid = r != "membrane"
        write(os.path.join(root, "system", r, "fvSchemes"), foam("dictionary", "system/" + r, "fvSchemes", schemes(species, fluid, sp["time"].get("steady", True))))
        write(os.path.join(root, "system", r, "fvSolution"), foam("dictionary", "system/" + r, "fvSolution", solution(fluid)))
        if fluid:
            nu = fl["nu_lumen"] if r == "lumen" else fl["nu_shell"]
            write(os.path.join(root, "constant", r, "physicalProperties"), foam("dictionary", "constant/" + r, "physicalProperties", fluid_phys(nu)))
            write(os.path.join(root, "constant", r, "momentumTransport"), foam("dictionary", "constant/" + r, "momentumTransport", "simulationType laminar;\n"))
            write(os.path.join(root, "constant", r, "speciesProperties"), foam("dictionary", "constant/" + r, "speciesProperties",
                  species_props(species, "D_lumen" if r == "lumen" else "D_shell")))
        else:
            write(os.path.join(root, "constant", r, "physicalProperties"), foam("dictionary", "constant/" + r, "physicalProperties", SOLID_PHYS))
            write(os.path.join(root, "constant", r, "speciesProperties"), foam("dictionary", "constant/" + r, "speciesProperties", species_props(species, "D_mem")))

    # ---------------- boundary conditions ----------------
    zg = "        type zeroGradient;\n"
    fixedT = "        type fixedValue;\n        value uniform {};\n".format(T0)
    # lumen
    lp = lumen_profile(fl["U_lumen"], ri)
    Uin_l = ("        type fixedProfile;\n        profile table\n    {};\n        direction (0 1 0);\n        origin 0;\n"
             .format(profile_table(lp, 0.0, ri, 1.0)))
    wall_lumen = "lumen_to_membrane" if mode != "graetz" else "outer"
    U = {"lumen_x0": Uin_l, "lumen_x1": "        type zeroGradient;\n", "axis": "        type slip;\n",
         wall_lumen: "        type noSlip;\n"}
    p = {"lumen_x0": zg, "lumen_x1": "        type fixedValue;\n        value uniform 0;\n", "axis": zg, wall_lumen: zg}
    T = {"lumen_x0": fixedT, "lumen_x1": zg, "axis": zg, wall_lumen: zg}
    write(os.path.join(root, "0/lumen/U"), field("volVectorField", "[0 1 -1 0 0 0 0]", "uniform ({} 0 0)".format(fl["U_lumen"]), U, "lumen"))
    write(os.path.join(root, "0/lumen/p"), field("volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0", p, "lumen"))
    write(os.path.join(root, "0/lumen/T"), field("volScalarField", "[0 0 0 1 0 0 0]", "uniform {}".format(T0), T, "lumen"))
    for s in species:
        n = s["name"]
        if mode == "graetz":
            wall = "        type fixedValue;\n        value uniform 0;\n"
        else:
            wall = coupled(n, 1.0, s["K_lumen"])
        C = {"lumen_x0": "        type fixedValue;\n        value uniform {};\n".format(s["Cin_lumen"]),
             "lumen_x1": zg, "axis": zg, wall_lumen: wall}
        write(os.path.join(root, "0/lumen", n), field("volScalarField", "[0 -3 0 0 1 0 0]", "uniform {}".format(s["Cin_lumen"]), C, "lumen"))
    if mode in ("robin", "full"):
        mw = "membrane_to_shell" if mode == "full" else "outer"
        T = {"membrane_to_lumen": zg, mw: zg, "membrane_x0": zg, "membrane_x1": zg}
        write(os.path.join(root, "0/membrane/T"), field("volScalarField", "[0 0 0 1 0 0 0]", "uniform {}".format(T0), T, "membrane"))
        for s in species:
            n = s["name"]
            outer = coupled(n, s["K_shell"], 1.0) if mode == "full" else "        type fixedValue;\n        value uniform 0;\n"
            C = {"membrane_to_lumen": coupled(n, s["K_lumen"], 1.0), mw: outer,
                 "membrane_x0": zg, "membrane_x1": zg}
            write(os.path.join(root, "0/membrane", n), field("volScalarField", "[0 -3 0 0 1 0 0]", "uniform 0", C, "membrane"))
    if mode == "full":
        hp = happel_profile(fl["U_shell"], ro, g["r_H"])
        Uin_s = ("        type fixedProfile;\n        profile table\n    {};\n        direction (0 1 0);\n        origin 0;\n"
                 .format(profile_table(hp, ro, g["r_H"], -1.0)))
        U = {"shell_x1": Uin_s, "shell_x0": zg, "outer": "        type slip;\n", "shell_to_membrane": "        type noSlip;\n"}
        p = {"shell_x1": zg, "shell_x0": "        type fixedValue;\n        value uniform 0;\n", "outer": zg, "shell_to_membrane": zg}
        T = {"shell_x1": fixedT, "shell_x0": zg, "outer": zg, "shell_to_membrane": zg}
        write(os.path.join(root, "0/shell/U"), field("volVectorField", "[0 1 -1 0 0 0 0]", "uniform ({} 0 0)".format(-fl["U_shell"]), U, "shell"))
        write(os.path.join(root, "0/shell/p"), field("volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0", p, "shell"))
        write(os.path.join(root, "0/shell/T"), field("volScalarField", "[0 0 0 1 0 0 0]", "uniform {}".format(T0), T, "shell"))
        for s in species:
            n = s["name"]
            C = {"shell_x1": "        type fixedValue;\n        value uniform {};\n".format(s["Cin_shell"]),
                 "shell_x0": zg, "outer": zg, "shell_to_membrane": coupled(n, 1.0, s["K_shell"])}
            write(os.path.join(root, "0/shell", n), field("volScalarField", "[0 -3 0 0 1 0 0]", "uniform {}".format(s["Cin_shell"]), C, "shell"))
    allrun = ("#!/bin/sh\ncd \"${0%/*}\" || exit 1\n. \"$WM_PROJECT_DIR/bin/tools/RunFunctions\"\n"
              "runApplication blockMesh\n")
    if len(regions) > 1:
        allrun += "runApplication splitMeshRegions -cellZones -overwrite\n"
    else:
        allrun += "mkdir -p constant/lumen && mv constant/polyMesh constant/lumen/\n"
    for r in regions:
        if r != "membrane":
            allrun += ("foamPostProcess -region {0} -func writeCellCentres -time 0 > log.cc0.{0} 2>&1\n"
                       "python3 ${{MSRF_TOOLS:-$HOME/work/tools}}/setflow.py . {0} > log.setflow.{0} 2>&1 || exit 1\n").format(r)
    allrun += ("runApplication foamMultiRun\n"
               "for r in {}; do foamPostProcess -region $r -func writeCellCentres -latestTime > log.cc.$r 2>&1; "
               "foamPostProcess -region $r -func writeCellVolumes -latestTime > log.cv.$r 2>&1; done\n").format(" ".join(regions))
    write(os.path.join(root, "Allrun"), allrun)
    os.chmod(os.path.join(root, "Allrun"), 0o755)
    with open(os.path.join(root, "spec.json"), "w") as f:
        json.dump(sp, f, indent=1)


def functions(sp, regions):
    names = " ".join(s["name"] for s in sp["species"])
    out = []
    pat = {"lumen": ["lumen_x0", "lumen_x1"], "shell": ["shell_x0", "shell_x1"]}
    for r in regions:
        if r == "membrane":
            continue
        for p in pat[r]:
            out.append(("    flux_{p}\n    {{\n        type surfaceFieldValue;\n        libs (\"libfieldFunctionObjects.so\");\n"
                        "        region {r};\n        select patch;\n        patch {p};\n        operation sum;\n"
                        "        weightField phi;\n        fields ({n});\n        writeFields false;\n"
                        "        writeControl timeStep;\n        writeInterval {wi};\n        log false;\n    }}\n"
                        "    q_{p}\n    {{\n        type surfaceFieldValue;\n        libs (\"libfieldFunctionObjects.so\");\n"
                        "        region {r};\n        select patch;\n        patch {p};\n        operation sum;\n"
                        "        fields (phi);\n        writeFields false;\n        writeControl timeStep;\n"
                        "        writeInterval {wi};\n        log false;\n    }}").format(p=p, r=r, n=names, wi=sp["time"].get("foEvery", 20)))
    ifaces = []
    if "membrane" in regions:
        ifaces += [("lumen", "lumen_to_membrane"), ("membrane", "membrane_to_lumen")]
    if "shell" in regions:
        ifaces += [("membrane", "membrane_to_shell"), ("shell", "shell_to_membrane")]
    for r, p in ifaces:
        out.append(("    avg_{p}\n    {{\n        type surfaceFieldValue;\n        libs (\"libfieldFunctionObjects.so\");\n"
                    "        region {r};\n        select patch;\n        patch {p};\n        operation areaAverage;\n"
                    "        fields ({n});\n        writeFields false;\n        writeControl timeStep;\n"
                    "        writeInterval {wi};\n        log false;\n    }}").format(p=p, r=r, n=names, wi=sp["time"].get("foEvery", 20)))
    return "\n".join(out)





# --------------------------------------------------------------------------
# monolithic conjugate case (speciesPartitionFluid, single region)
# --------------------------------------------------------------------------
def write_case_partition(sp):
    """One region holding lumen, membrane and (mode full) shell cells. Each
    species is solved for its gas-equivalent concentration g (C_liq = g/K).
    K_<n> and D_<n> cell fields and the frozen velocity field are written by
    setfields.py from the cell centres after blockMesh."""
    root = sp["case"]
    species = sp["species"]
    mode = sp["mode"]
    bmd, regions = block_mesh(sp)
    write(os.path.join(root, "system/blockMeshDict"), bmd)
    names = [s["name"] for s in species]
    tm = sp["time"]
    fos = functions_partition(sp, regions)
    ctrl = ("application foamRun;\nsolver speciesPartitionFluid;\n"
            'libs ("libspeciesPartitionFluid.so");\n'
            "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime {};\ndeltaT {};\n"
            "writeControl runTime;\nwriteInterval {};\npurgeWrite 2;\nwriteFormat ascii;\nwritePrecision 12;\n"
            "writeCompression off;\ntimeFormat general;\ntimePrecision 8;\nrunTimeModifiable no;\n"
            "functions\n{{\n{}\n}}\n").format(tm["end"], tm["dt"], tm["write"], fos)
    write(os.path.join(root, "system/controlDict"), foam("dictionary", "system", "controlDict", ctrl))
    div = "    default none;\n    div(phi,U) Gauss linear;\n"
    for n in names:
        div += "    div(phiK,{0}) Gauss linearUpwind grad({0});\n".format(n)
    sch = ("ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\n"
           "divSchemes\n{\n" + div + "}\nlaplacianSchemes { default Gauss linear corrected; }\n"
           "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n")
    write(os.path.join(root, "system/fvSchemes"), foam("dictionary", "system", "fvSchemes", sch))
    ls = sp.get("linsolver", {"solver": "PBiCGStab", "preconditioner": "DILU", "relTol": 1e-8})
    lsd = "".join("        {} {};\n".format(k, v) for k, v in ls.items())
    sol = ('solvers\n{{\n    "({})"\n    {{\n' + lsd.replace("{", "{{").replace("}", "}}") +
           '        tolerance 1e-30;\n        maxIter 20000;\n    }}\n'
           '    p {{ solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; }}\n}}\n'
           'PIMPLE\n{{\n    flow no;\n    momentumPredictor no;\n    nOuterCorrectors 1;\n    nCorrectors 1;\n'
           '    nNonOrthogonalCorrectors 0;\n}}\n'
           'relaxationFactors\n{{\n    equations\n    {{\n        ".*" 1;\n    }}\n}}\n').format("|".join(names))
    write(os.path.join(root, "system/fvSolution"), foam("dictionary", "system", "fvSolution", sol))
    fl = sp["flow"]
    write(os.path.join(root, "constant/physicalProperties"), foam("dictionary", "constant", "physicalProperties",
          "viscosityModel  Newtonian;\nnu              [0 2 -1 0 0 0 0] {:.6e};\n".format(fl["nu_lumen"])))
    write(os.path.join(root, "constant/momentumTransport"), foam("dictionary", "constant", "momentumTransport", "simulationType laminar;\n"))
    write(os.path.join(root, "constant/speciesPartitionProperties"), foam("dictionary", "constant", "speciesPartitionProperties",
          "species ({});\n".format(" ".join(names))))
    zg = "        type zeroGradient;\n"
    outlets = {"lumen_x1"} | ({"shell_x0"} if mode == "full" else set())
    p = {o: "        type fixedValue;\n        value uniform 0;\n" for o in outlets}
    write(os.path.join(root, "0/p"), field("volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0", p, ""))
    for s in species:
        n = s["name"]
        C = {"lumen_x0": "        type fixedValue;\n        value uniform {:.12e};\n".format(s["K_lumen"] * s["Cin_lumen"])}
        if mode == "full":
            C["shell_x1"] = "        type fixedValue;\n        value uniform {:.12e};\n".format(s["K_shell"] * s["Cin_shell"])
        else:
            C["outer"] = "        type fixedValue;\n        value uniform 0;\n"
        g0 = s["K_lumen"] * s["Cin_lumen"]
        write(os.path.join(root, "0", n), field("volScalarField", "[0 -3 0 0 1 0 0]", "uniform {:.12e}".format(g0), C, ""))
    allrun = ("#!/bin/sh\ncd \"${0%/*}\" || exit 1\n. \"$WM_PROJECT_DIR/bin/tools/RunFunctions\"\n"
              "runApplication blockMesh\n"
              "foamPostProcess -func writeCellCentres -time 0 > log.cc0 2>&1\n"
              "python3 ${MSRF_TOOLS:-$HOME/work/tools}/setfields.py . > log.setfields 2>&1 || exit 1\n"
              "runApplication foamRun\n"
              "foamPostProcess -func writeCellCentres -latestTime > log.cc 2>&1\n"
              "foamPostProcess -func writeCellVolumes -latestTime > log.cv 2>&1\n")
    write(os.path.join(root, "Allrun"), allrun)
    os.chmod(os.path.join(root, "Allrun"), 0o755)
    with open(os.path.join(root, "spec.json"), "w") as f:
        json.dump(sp, f, indent=1)


def functions_partition(sp, regions):
    names = " ".join(s["name"] for s in sp["species"])
    pats = ["lumen_x0", "lumen_x1"] + (["shell_x0", "shell_x1"] if "shell" in regions else [])
    out = []
    for p in pats:
        out.append(("    flux_{p}\n    {{\n        type surfaceFieldValue;\n        libs (\"libfieldFunctionObjects.so\");\n"
                    "        select patch;\n        patch {p};\n        operation sum;\n"
                    "        weightField phi;\n        fields ({n});\n        writeFields false;\n"
                    "        writeControl timeStep;\n        writeInterval {wi};\n        log false;\n    }}\n"
                    "    q_{p}\n    {{\n        type surfaceFieldValue;\n        libs (\"libfieldFunctionObjects.so\");\n"
                    "        select patch;\n        patch {p};\n        operation sum;\n"
                    "        fields (phi);\n        writeFields false;\n        writeControl timeStep;\n"
                    "        writeInterval {wi};\n        log false;\n    }}").format(p=p, n=names, wi=sp["time"].get("foEvery", 1)))
    return "\n".join(out)


if __name__ == "__main__":
    for fn in sys.argv[1:]:
        spec = json.load(open(fn))
        if spec.get("solver", "regions") == "partition":
            write_case_partition(spec)
        else:
            write_case(spec)

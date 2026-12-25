"""Fine mesh of the report (71,190 cells) or any other first cell height. Writes a complete case.

    python scripts/gen_case2.py <folder> <scale> <pressure at the engine face> <first cell in mm> <cells per half height> <outer cells> <sst|sa>
    python scripts/gen_case2.py cases/fine_mid 1.5 300 0.012 30 54 sst
"""
import os, sys

CASE = sys.argv[1] if len(sys.argv) > 1 else "bli_duct"
SCALE = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
THK = 0.01
os.makedirs(f"{CASE}/system", exist_ok=True)
os.makedirs(f"{CASE}/constant", exist_ok=True)
os.makedirs(f"{CASE}/0", exist_ok=True)


def hdr(cls, obj, loc=None):
    l = f'    location    "{loc}";\n' if loc else ""
    return (f"FoamFile\n{{\n    version     2.0;\n    format      ascii;\n    class       {cls};\n{l}"
            f"    object      {obj};\n}}\n\n")


def w(path, text):
    with open(f"{CASE}/{path}", "w") as f:
        f.write(text)


H_IN = 0.06
OFF = 0.15
LD = 0.6
s = lambda t: 3 * t * t - 2 * t ** 3
off = lambda x: -OFF * s(min(max(x / LD, 0), 1))
lower = lambda x: 0.0 + off(x)
upper = lambda x: H_IN + off(x)

P = {
    "P0": (-2.0, 0.0), "P1": (0.0, 0.0), "P2": (-2.0, H_IN), "P3": (0.0, H_IN),
    "P4": (-2.0, 1.0), "P5": (0.0, 1.0), "P6": (0.15, 0.07), "P7": (0.15, 1.0),
    "P8": (2.0, 0.07), "P9": (2.0, 1.0),
    "L1": (0.2, lower(0.2)), "L2": (0.4, lower(0.4)), "L3": (0.6, lower(0.6)), "L4": (1.4, lower(0.6)),
    "U1": (0.2, upper(0.2)), "U2": (0.4, upper(0.4)), "U3": (0.6, upper(0.6)), "U4": (1.4, upper(0.6)),
}
names = list(P)
idx = {n: i for i, n in enumerate(names)}
N = len(names)

verts = [(P[n][0], P[n][1], 0.0) for n in names] + [(P[n][0], P[n][1], THK) for n in names]

sc = lambda n: max(1, int(round(n * SCALE)))
H0 = float(sys.argv[4]) * 1e-3 if len(sys.argv) > 4 else 0.25e-3
NHALF = int(sys.argv[5]) if len(sys.argv) > 5 else 20
NEXT = int(sys.argv[6]) if len(sys.argv) > 6 else 40
MODEL = sys.argv[7] if len(sys.argv) > 7 else "sst"


def ratio(L, h0, n):
    lo, hi = 1.0 + 1e-9, 3.0
    for _ in range(200):
        r = 0.5 * (lo + hi)
        tot = h0 * (r ** n - 1) / (r - 1)
        lo, hi = (r, hi) if tot < L else (lo, r)
    return r


Rw = ratio(0.03, H0, NHALF) ** (NHALF - 1)
Ro = ratio(0.94, H0, NEXT) ** (NEXT - 1)
print("wall ratio", Rw, "ext ratio", Ro)
ny_w = 2 * NHALF
ny_o = NEXT
wall_sym = f"((0.5 0.5 {Rw:.6g})(0.5 0.5 {1/Rw:.6g}))"
blocks = [
    ("B0a", ("P0", "P1", "P3", "P2"), (sc(240), ny_w, 1), f"(0.25 {wall_sym} 1)"),
    ("B0b", ("P2", "P3", "P5", "P4"), (sc(240), ny_o, 1), f"(0.25 {Ro:.6g} 1)"),
    ("B1a", ("P3", "P6", "P7", "P5"), (sc(30), ny_o, 1), f"(1 {Ro:.6g} 1)"),
    ("B1b", ("P6", "P8", "P9", "P7"), (sc(120), ny_o, 1), f"(6 {Ro:.6g} 1)"),
    ("D1", ("P1", "L1", "U1", "P3"), (sc(40), ny_w, 1), f"(1 {wall_sym} 1)"),
    ("D2", ("L1", "L2", "U2", "U1"), (sc(40), ny_w, 1), f"(1 {wall_sym} 1)"),
    ("D3", ("L2", "L3", "U3", "U2"), (sc(40), ny_w, 1), f"(1 {wall_sym} 1)"),
    ("D4", ("L3", "L4", "U4", "U3"), (sc(80), ny_w, 1), f"(1 {wall_sym} 1)"),
]


def bverts(vn):
    v = [idx[n] for n in vn]
    return v + [i + N for i in v]


FACE = {"xmin": (0, 4, 7, 3), "xmax": (1, 2, 6, 5), "ymin": (0, 1, 5, 4), "ymax": (3, 7, 6, 2),
        "zmin": (0, 3, 2, 1), "zmax": (4, 5, 6, 7)}


def face(bname, which):
    vn = next(b[1] for b in blocks if b[0] == bname)
    bv = bverts(vn)
    return "(" + " ".join(str(bv[i]) for i in FACE[which]) + ")"


def ptxt(p):
    return f"({p[0]:.7f} {p[1]:.7f} {{z}})"


edges = []
for a, b, xm in [("P1", "L1", 0.1), ("L1", "L2", 0.3), ("L2", "L3", 0.5)]:
    for z, o in [(0.0, 0), (THK, N)]:
        edges.append(f"    spline {idx[a]+o} {idx[b]+o} (({xm:.6f} {lower(xm):.7f} {z}))")
for a, b, xm in [("P3", "U1", 0.1), ("U1", "U2", 0.3), ("U2", "U3", 0.5)]:
    for z, o in [(0.0, 0), (THK, N)]:
        edges.append(f"    spline {idx[a]+o} {idx[b]+o} (({xm:.6f} {upper(xm):.7f} {z}))")

patches = {
    "inlet": ("patch", [face("B0a", "xmin"), face("B0b", "xmin")]),
    "top": ("symmetryPlane", [face("B0b", "ymax"), face("B1a", "ymax"), face("B1b", "ymax")]),
    "outlet": ("patch", [face("B1b", "xmax")]),
    "plate": ("wall", [face("B0a", "ymin")]),
    "cowl": ("wall", [face("B1a", "ymin"), face("B1b", "ymin")]),
    "ductLower": ("wall", [face(d, "ymin") for d in ("D1", "D2", "D3", "D4")]),
    "ductUpper": ("wall", [face(d, "ymax") for d in ("D1", "D2", "D3", "D4")]),
    "aip": ("patch", [face("D4", "xmax")]),
    "frontAndBack": ("empty", [face(b[0], z) for b in blocks for z in ("zmin", "zmax")]),
}

txt = hdr("dictionary", "blockMeshDict") + "convertToMeters 1;\n\nvertices\n(\n"
txt += "\n".join(f"    ({x:.7f} {y:.7f} {z})" for x, y, z in verts) + "\n);\n\nblocks\n(\n"
for bn, vn, cells, gr in blocks:
    bv = bverts(vn)
    txt += f"    hex ({' '.join(map(str, bv))}) ({cells[0]} {cells[1]} {cells[2]}) simpleGrading {gr}  // {bn}\n"
txt += ");\n\nedges\n(\n" + "\n".join(edges) + "\n);\n\nboundary\n(\n"
for pn, (pt, fl) in patches.items():
    txt += f"    {pn}\n    {{\n        type {pt};\n        faces\n        (\n" + "\n".join(f"            {f}" for f in fl) + "\n        );\n    }\n"
txt += ");\n\nmergePatchPairs\n(\n);\n"
w("system/blockMeshDict", txt)

U0, NU = 50.0, 1.5e-5
TI = 0.005
k0 = 1.5 * (TI * U0) ** 2
om0 = k0 / (NU * 10)
P_AIP = float(sys.argv[3]) if len(sys.argv) > 3 else -600.0

w("constant/transportProperties", hdr("dictionary", "transportProperties") +
  f"transportModel  Newtonian;\nnu              [0 2 -1 0 0 0 0] {NU};\n")
w("constant/turbulenceProperties", hdr("dictionary", "turbulenceProperties") +
  "simulationType RAS;\nRAS\n{\n    RASModel        kOmegaSST;\n    turbulence      on;\n    printCoeffs     on;\n}\n")


def field(cls, name, dims, internal, bcs):
    t = hdr(cls, name) + f"dimensions      {dims};\n\ninternalField   {internal};\n\nboundaryField\n{{\n"
    for pn, body in bcs.items():
        t += f"    {pn}\n    {{\n" + "".join(f"        {l}\n" for l in body) + "    }\n"
    return t + "}\n"


walls = ["plate", "cowl", "ductLower", "ductUpper"]
fe = ["frontAndBack"]
emp = {"frontAndBack": ["type empty;"]}
sym = {"top": ["type symmetryPlane;"]}

bc = {"inlet": ["type fixedValue;", f"value uniform ({U0} 0 0);"],
      "outlet": ["type zeroGradient;"], "aip": ["type zeroGradient;"]}
bc.update({x: ["type noSlip;"] for x in walls}); bc.update(sym); bc.update(emp)
w("0/U", field("volVectorField", "U", "[0 1 -1 0 0 0 0]", f"uniform ({U0} 0 0)", bc))

bc = {"inlet": ["type zeroGradient;"], "outlet": ["type fixedValue;", "value uniform 0;"],
      "aip": ["type fixedValue;", f"value uniform {P_AIP};"]}
bc.update({x: ["type zeroGradient;"] for x in walls}); bc.update(sym); bc.update(emp)
w("0/p", field("volScalarField", "p", "[0 2 -2 0 0 0 0]", "uniform 0", bc))

bc = {"inlet": ["type fixedValue;", f"value uniform {k0};"],
      "outlet": ["type inletOutlet;", f"inletValue uniform {k0};", f"value uniform {k0};"],
      "aip": ["type zeroGradient;"]}
bc.update({x: ["type kqRWallFunction;", f"value uniform {k0};"] for x in walls}); bc.update(sym); bc.update(emp)
w("0/k", field("volScalarField", "k", "[0 2 -2 0 0 0 0]", f"uniform {k0}", bc))

bc = {"inlet": ["type fixedValue;", f"value uniform {om0};"],
      "outlet": ["type inletOutlet;", f"inletValue uniform {om0};", f"value uniform {om0};"],
      "aip": ["type zeroGradient;"]}
bc.update({x: ["type omegaWallFunction;", f"value uniform {om0};"] for x in walls}); bc.update(sym); bc.update(emp)
w("0/omega", field("volScalarField", "omega", "[0 0 -1 0 0 0 0]", f"uniform {om0}", bc))

bc = {x: ["type calculated;", "value uniform 0;"] for x in ["inlet", "outlet", "aip"]}
bc.update({x: ["type nutkWallFunction;", "value uniform 0;"] for x in walls}); bc.update(sym); bc.update(emp)
w("0/nut", field("volScalarField", "nut", "[0 2 -1 0 0 0 0]", "uniform 0", bc))

w("system/fvSchemes", hdr("dictionary", "fvSchemes") + """ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div(phi,k)      bounded Gauss limitedLinear 1;
    div(phi,omega)  bounded Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
""")
w("system/fvSolution", hdr("dictionary", "fvSolution") + """solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.05; }
    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.1; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 0;
    consistent yes;
    residualControl { p 1e-5; U 1e-6; "(k|omega)" 1e-5; }
}
relaxationFactors { equations { U 0.9; ".*" 0.9; } }
""")

YB, YE = -0.1499, -0.0901
w("system/controlDict", hdr("dictionary", "controlDict") + f"""application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         4000;
deltaT          1;
writeControl    timeStep;
writeInterval   1000;
purgeWrite      2;
writeFormat     ascii;
writePrecision  8;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;

functions
{{
    aipFlow
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   50;
        log             no;
        writeFields     no;
        regionType      patch;
        name            aip;
        operation       sum;
        fields          (phi);
    }}
    outletFlow
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   50;
        log             no;
        writeFields     no;
        regionType      patch;
        name            outlet;
        operation       sum;
        fields          (phi);
    }}
    yPlus1
    {{
        type            yPlus;
        libs            ("libfieldFunctionObjects.so");
        writeControl    writeTime;
    }}
    sampleSets
    {{
        type            sets;
        libs            ("libsampling.so");
        writeControl    writeTime;
        interpolationScheme cellPoint;
        setFormat       raw;
        fields          (p U);
        sets
        (
            bl_up {{ type uniform; axis y; start (-0.01 0.00005 0.005); end (-0.01 0.25 0.005); nPoints 400; }}
            inlet {{ type uniform; axis y; start (0.002 0.00005 0.005); end (0.002 0.05995 0.005); nPoints 200; }}
            aip   {{ type uniform; axis y; start (1.39 {YB} 0.005); end (1.39 {YE} 0.005); nPoints 120; }}
        );
    }}
}}
""")
print("case written to", CASE, "scale", SCALE)

if MODEL == "sa":
    os.remove(f"{CASE}/0/k"); os.remove(f"{CASE}/0/omega")
    w("constant/turbulenceProperties", hdr("dictionary", "turbulenceProperties") +
      "simulationType RAS;\nRAS\n{\n    RASModel        SpalartAllmaras;\n    turbulence      on;\n    printCoeffs     on;\n}\n")
    nt = 5 * NU
    bc = {"inlet": ["type fixedValue;", f"value uniform {nt};"],
          "outlet": ["type inletOutlet;", f"inletValue uniform {nt};", f"value uniform {nt};"],
          "aip": ["type zeroGradient;"]}
    bc.update({x: ["type fixedValue;", "value uniform 0;"] for x in walls}); bc.update(sym); bc.update(emp)
    w("0/nuTilda", field("volScalarField", "nuTilda", "[0 2 -1 0 0 0 0]", f"uniform {nt}", bc))
    bc = {x: ["type calculated;", "value uniform 0;"] for x in ["inlet", "outlet", "aip"]}
    bc.update({x: ["type nutUSpaldingWallFunction;", "value uniform 0;"] for x in walls}); bc.update(sym); bc.update(emp)
    w("0/nut", field("volScalarField", "nut", "[0 2 -1 0 0 0 0]", f"uniform {nt/10}", bc))
    t = open(f"{CASE}/system/fvSchemes").read().replace("div(phi,omega)  bounded Gauss limitedLinear 1;", "div(phi,nuTilda) bounded Gauss limitedLinear 1;")
    open(f"{CASE}/system/fvSchemes", "w").write(t)
    t = open(f"{CASE}/system/fvSolution").read().replace('"(U|k|omega)"', '"(U|nuTilda)"').replace('"(k|omega)"', 'nuTilda')
    open(f"{CASE}/system/fvSolution", "w").write(t)

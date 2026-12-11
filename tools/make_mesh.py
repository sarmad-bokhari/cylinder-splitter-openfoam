"""Build a 2D (one cell thick) mesh of flow around a cylinder with an optional splitter
plate, with gmsh, and write it as Gmsh 2.2 for gmshToFoam.
    python tools/make_mesh.py <case_dir> --splitter 1.0 [--fine 1.0]
Lengths are in cylinder diameters (D = 1)."""
import argparse, os
import gmsh

ap = argparse.ArgumentParser()
ap.add_argument("case")
ap.add_argument("--splitter", type=float, default=0.0, help="splitter plate length L/D (0 = plain cylinder)")
ap.add_argument("--thick", type=float, default=0.04, help="plate thickness / D")
ap.add_argument("--fine", type=float, default=1.0, help="mesh refinement factor (2 = twice as fine)")
a = ap.parse_args()
XU, XD, YH = -10.0, 25.0, 10.0          # domain: 10 D upstream, 25 D downstream, +/-10 D
h_wall, h_wake, h_far = 0.03 / a.fine, 0.10 / a.fine, 0.8 / a.fine

gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("cyl")
occ = gmsh.model.occ
box = occ.addRectangle(XU, -YH, 0, XD - XU, 2 * YH)
solids = [(2, occ.addDisk(0, 0, 0, 0.5, 0.5))]
if a.splitter > 0:
    solids.append((2, occ.addRectangle(0.0, -a.thick / 2, 0, 0.5 + a.splitter, a.thick)))
    solids, _ = occ.fuse([solids[0]], solids[1:])
occ.cut([(2, box)], solids); occ.synchronize()

body = [c for _, c in gmsh.model.getEntities(1)
        if all(abs(v) < 0.5 + a.splitter + 0.01 for v in gmsh.model.getBoundingBox(1, c)[::3][:2])]
f = gmsh.model.mesh.field
d = f.add("Distance"); f.setNumbers(d, "CurvesList", body); f.setNumber(d, "Sampling", 400)
th = f.add("Threshold"); f.setNumber(th, "InField", d)
f.setNumber(th, "SizeMin", h_wall); f.setNumber(th, "SizeMax", h_far)
f.setNumber(th, "DistMin", 0.15); f.setNumber(th, "DistMax", 6.0)
wake = f.add("Box")
for k, v in dict(VIn=h_wake, VOut=h_far, XMin=-1.0, XMax=15.0, YMin=-2.0, YMax=2.0, Thickness=2.0).items():
    f.setNumber(wake, k, v)
mn = f.add("Min"); f.setNumbers(mn, "FieldsList", [th, wake]); f.setAsBackgroundMesh(mn)
for k in ("MeshSizeExtendFromBoundary", "MeshSizeFromPoints", "MeshSizeFromCurvature"):
    gmsh.option.setNumber(f"Mesh.{k}", 0)
gmsh.option.setNumber("Mesh.Algorithm", 6)

surf = gmsh.model.getEntities(2)
ext = occ.extrude(surf, 0, 0, 0.1, numElements=[1], recombine=True); occ.synchronize()
vols = [e[1] for e in ext if e[0] == 3]
front = [e[1] for e in ext if e[0] == 2][0]
groups = {"inlet": [], "outlet": [], "top": [], "bottom": [], "cylinder": []}
for _, s in gmsh.model.getEntities(2):
    if s in (surf[0][1], front):
        continue
    x0, y0, _, x1, y1, _ = gmsh.model.getBoundingBox(2, s)
    if abs(x0 - XU) < 1e-6 and abs(x1 - XU) < 1e-6: groups["inlet"].append(s)
    elif abs(x0 - XD) < 1e-6 and abs(x1 - XD) < 1e-6: groups["outlet"].append(s)
    elif abs(y0 - YH) < 1e-6 and abs(y1 - YH) < 1e-6: groups["top"].append(s)
    elif abs(y0 + YH) < 1e-6 and abs(y1 + YH) < 1e-6: groups["bottom"].append(s)
    else: groups["cylinder"].append(s)
for name, tags in groups.items():
    gmsh.model.addPhysicalGroup(2, tags, name=name)
gmsh.model.addPhysicalGroup(2, [surf[0][1], front], name="frontAndBack")
gmsh.model.addPhysicalGroup(3, vols, name="fluid")
gmsh.model.mesh.generate(3)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
os.makedirs(a.case, exist_ok=True)
gmsh.write(os.path.join(a.case, "mesh.msh"))
gmsh.finalize()

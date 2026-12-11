"""Force coefficients on the body computed directly from saved OpenFOAM fields.

Used for validation here because the Ubuntu 24.04 'openfoam' (v1912) package fails on
every function object (an "IOstream sha1" error). On a normal OpenFOAM install the
forceCoeffs function object in system/controlDict does the same job during the run.

Pressure force: sum p_f S_f over body faces (p_f = wall-cell value, zeroGradient BC). Viscous force: wall shear from the velocity in
the cell next to the wall, tau = nu * U_t / d (no-slip wall, U = 0 on the face).
Needs ASCII fields (writeFormat ascii) and the mesh in constant/polyMesh.
    python tools/forces_from_fields.py <case> --patch cylinder --aref 0.1
Writes <case>/forces.csv with columns t, Cd, Cl.
"""
import argparse, os, re
import numpy as np


def _strip(txt):
    txt = re.sub(r"/\*.*?\*/", "", txt, flags=re.S)
    return re.sub(r"//.*", "", txt)


def _list_block(txt, start=0):
    """Return (count, body) of the first 'N ( ... )' list after start."""
    m = re.compile(r"\n\s*(\d+)\s*\n\s*\(").search(txt, start)
    n = int(m.group(1)); i = m.end(); depth = 1; j = i
    while depth:
        c = txt[j]; depth += (c == "(") - (c == ")"); j += 1
    return n, txt[i:j - 1], j


def load_mesh(case):
    pm = os.path.join(case, "constant", "polyMesh")
    txt = _strip(open(os.path.join(pm, "points")).read()); _, body, _ = _list_block(txt)
    pts = np.array([list(map(float, s.split())) for s in re.findall(r"\(([^()]+)\)", body)])
    txt = _strip(open(os.path.join(pm, "faces")).read()); _, body, _ = _list_block(txt)
    faces = [list(map(int, s.split())) for s in re.findall(r"\d+\s*\(([^()]+)\)", body)]
    txt = _strip(open(os.path.join(pm, "owner")).read()); _, body, _ = _list_block(txt)
    owner = np.array(body.split(), int)
    btxt = _strip(open(os.path.join(pm, "boundary")).read())
    patches = {}
    for name, block in re.findall(r"(\w+)\s*\{([^{}]*)\}", btxt):
        nf = re.search(r"nFaces\s+(\d+)", block); sf = re.search(r"startFace\s+(\d+)", block)
        if nf and sf:
            patches[name] = (int(sf.group(1)), int(nf.group(1)))
    return pts, faces, owner, patches


def face_geom(pts, face):
    p = pts[face]; c = p.mean(0); S = np.zeros(3)
    for k in range(len(face)):
        S += 0.5 * np.cross(p[k] - c, p[(k + 1) % len(face)] - c)
    return c, S


def read_internal(path, vector):
    txt = _strip(open(path).read())
    i = txt.index("internalField")
    if re.match(r"internalField\s+uniform", txt[i:]):
        raise ValueError("uniform field")
    n, body, _ = _list_block(txt, i)
    if vector:
        return np.array([list(map(float, s.split())) for s in re.findall(r"\(([^()]+)\)", body)])
    return np.array(body.split(), float)


def read_patch_values(path, patch, vector):
    txt = _strip(open(path).read())
    i = re.search(r"\b" + patch + r"\s*\{", txt[txt.index("boundaryField"):]).end() + txt.index("boundaryField")
    n, body, _ = _list_block(txt, i)
    if vector:
        return np.array([list(map(float, s.split())) for s in re.findall(r"\(([^()]+)\)", body)])
    return np.array(body.split(), float)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("case"); ap.add_argument("--patch", default="cylinder")
    ap.add_argument("--aref", type=float, default=0.1); ap.add_argument("--nu", type=float, default=0.01)
    ap.add_argument("--uinf", type=float, default=1.0)
    a = ap.parse_args()
    pts, faces, owner, patches = load_mesh(a.case)
    start, nf = patches[a.patch]
    ids = range(start, start + nf)
    # centres of the wall-adjacent cells, from all faces of those cells
    wall_cells = owner[start:start + nf]
    need = set(wall_cells.tolist())
    txt = _strip(open(os.path.join(a.case, "constant/polyMesh/neighbour")).read()); _, body, _ = _list_block(txt)
    neigh = np.array(body.split(), int)
    acc = {c: [np.zeros(3), 0] for c in need}
    for fi, f in enumerate(faces):
        o = owner[fi]; nb = neigh[fi] if fi < len(neigh) else -1
        for c in (o, nb):
            if c in acc:
                acc[c][0] += pts[f].mean(0); acc[c][1] += 1
    geo = [face_geom(pts, faces[i]) for i in ids]
    fcen = np.array([g[0] for g in geo]); Sf = np.array([g[1] for g in geo])   # outward from fluid
    ccen = np.array([acc[c][0] / acc[c][1] for c in wall_cells])
    nhat = Sf / np.linalg.norm(Sf, axis=1)[:, None]; dist = np.abs(((ccen - fcen) * nhat).sum(1))
    q = 0.5 * a.uinf**2 * a.aref
    times = sorted((d for d in os.listdir(a.case) if re.fullmatch(r"[0-9.eE+-]+", d) and float(d) > 0), key=float)
    rows = []
    for t in times:
        try:
            # zeroGradient pressure on the wall: face value = wall-cell value
            p = read_internal(os.path.join(a.case, t, "p"), False)[wall_cells]
            U = read_internal(os.path.join(a.case, t, "U"), True)[wall_cells]
        except (FileNotFoundError, ValueError):
            continue
        Ut = U - (U * nhat).sum(1)[:, None] * nhat
        F = (p[:, None] * Sf).sum(0) + (a.nu * Ut / dist[:, None] * np.linalg.norm(Sf, axis=1)[:, None]).sum(0)
        rows.append((float(t), F[0] / q, F[1] / q))
    np.savetxt(os.path.join(a.case, "forces.csv"), np.array(rows), delimiter=",", header="t,Cd,Cl", comments="")
    print(f"{len(rows)} snapshots -> {a.case}/forces.csv")

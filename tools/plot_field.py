"""Plot the cross-flow velocity (shows the vortex street) from the latest ASCII snapshot.
    python tools/plot_field.py <case> [<case> ...] --out figures/wake.png
"""
import argparse, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
sys.path.insert(0, os.path.dirname(__file__))
from forces_from_fields import load_mesh, read_internal, _strip, _list_block

ap = argparse.ArgumentParser(); ap.add_argument("cases", nargs="+"); ap.add_argument("--out", default="figures/wake.png")
a = ap.parse_args()
fig, axs = plt.subplots(len(a.cases), 1, figsize=(9, 2.6 * len(a.cases)), squeeze=False, sharex=True, layout="constrained")
for ax, case in zip(axs[:, 0], a.cases):
    pts, faces, owner, _ = load_mesh(case)
    txt = _strip(open(os.path.join(case, "constant/polyMesh/neighbour")).read()); _, body, _ = _list_block(txt)
    neigh = np.array(body.split(), int); nc = owner.max() + 1
    fc = np.array([pts[f].mean(0) for f in faces])
    acc = np.zeros((nc, 3)); cnt = np.zeros(nc)
    np.add.at(acc, owner, fc); np.add.at(cnt, owner, 1)
    np.add.at(acc, neigh, fc[:len(neigh)]); np.add.at(cnt, neigh, 1)
    cc = acc / cnt[:, None]
    t = max((d for d in os.listdir(case) if re.fullmatch(r"[0-9.eE+-]+", d)), key=float)
    U = read_internal(os.path.join(case, t, "U"), True)
    m = (cc[:, 0] > -2) & (cc[:, 0] < 16) & (np.abs(cc[:, 1]) < 3.5)
    tri = mtri.Triangulation(cc[m, 0], cc[m, 1])
    xy = np.c_[cc[m, 0], cc[m, 1]][tri.triangles].mean(1)
    tri.set_mask(np.hypot(xy[:, 0], xy[:, 1]) < 0.5)
    pc = ax.tricontourf(tri, U[m, 1], np.linspace(-0.6, 0.6, 25), cmap="RdBu_r", extend="both")
    ax.add_patch(plt.Circle((0, 0), 0.5, color="#1f2a33"))
    LD = re.findall(r"L([\d.]+)", os.path.basename(case.rstrip("/")))
    if LD and float(LD[0]) > 0:
        ax.add_patch(plt.Rectangle((0, -0.02), 0.5 + float(LD[0]), 0.04, color="#1f2a33"))
    ax.set_aspect("equal"); ax.set_xlim(-2, 16); ax.set_ylim(-3.5, 3.5); ax.set_yticks([])
    ax.set_title(f"Splitter L/D = {LD[0] if LD else '?'}   (t = {float(t):.0f} D/U)", fontsize=9, loc="left")
axs[-1, 0].set_xlabel("x / D")
fig.colorbar(pc, ax=axs[:, 0], label="Cross-flow velocity v / U", shrink=0.6)
fig.savefig(a.out, bbox_inches="tight")
print("wrote", a.out)

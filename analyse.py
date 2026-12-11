"""Turn force histories into Strouhal number, mean drag and lift amplitude, and plot.
Reads <case>/forces.csv (from tools/forces_from_fields.py) or, on a normal OpenFOAM
install, postProcessing/forceCoeffs/<t>/coefficient.dat.
    python analyse.py cases/L0 cases/L0.5 cases/L1 cases/L2
"""
import glob, json, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 160, "figure.facecolor": "white"})


def load(case):
    f = os.path.join(case, "forces.csv")
    if os.path.exists(f):
        d = np.loadtxt(f, delimiter=",", skiprows=1); return d[:, 0], d[:, 1], d[:, 2]
    files = sorted(glob.glob(os.path.join(case, "postProcessing/forceCoeffs/*/coefficient*.dat")))
    d = np.vstack([np.loadtxt(x, comments="#") for x in files])
    with open(files[0]) as fh:
        head = [l for l in fh if l.startswith("#")][-1].split()[1:]
    return d[:, 0], d[:, head.index("Cd")], d[:, head.index("Cl")]


def stats(t, cd, cl, t_from):
    m = t >= t_from; t, cd, cl = t[m], cd[m], cl[m]
    amp = 0.5 * (cl.max() - cl.min())
    if amp < 1e-3:                       # no shedding
        return dict(St=None, Cd_mean=float(cd.mean()), Cl_amp=float(amp), Cd_amp=float(0.5 * (cd.max() - cd.min())))
    # Strouhal from upward zero crossings of the lift (U = D = 1, so St = frequency)
    s = cl - cl.mean(); up = np.where((s[:-1] < 0) & (s[1:] >= 0))[0]
    tc = t[up] - s[up] * (t[up + 1] - t[up]) / (s[up + 1] - s[up])
    St = 1.0 / np.mean(np.diff(tc))
    # is the oscillation still growing? compare lift amplitude in the two halves of the window
    half = t >= t[0] + 0.5 * (t[-1] - t[0])
    a1, a2 = np.ptp(cl[~half]) / 2, np.ptp(cl[half]) / 2
    growth = float(np.log(a2 / a1) / (0.5 * (t[-1] - t[0])))
    return dict(St=float(St), Cd_mean=float(cd.mean()), Cl_amp=float(amp), Cd_amp=float(0.5 * (cd.max() - cd.min())),
                lift_growth_rate=growth, settled=bool(abs(growth) < 0.002))


if __name__ == "__main__":
    cases = sys.argv[1:]
    rows = []
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.3))
    cols = ["#1f2a33", "#0b6e8a", "#5aa9c0", "#c2410c", "#e8a17e"]
    for c, col in zip(cases, cols):
        LD = float(re.findall(r"L([\d.]+)", os.path.basename(c.rstrip("/")))[0])
        t, cd, cl = load(c)
        r = dict(splitter_L_over_D=LD, t_end=float(t.max()), **stats(t, cd, cl, t_from=t.max() - 40))
        rows.append(r); print(r)
        m = t >= t.max() - 30
        axs[0].plot(t[m] - t[m][0], cl[m], color=col, lw=1.4,
                    label=f"L/D = {LD:g}" + ("" if r["settled"] else " (still growing)"))
    axs[0].set_xlabel("Time (D/U)"); axs[0].set_ylabel("Lift coefficient Cl"); axs[0].set_title("Lift on the body, last 30 D/U")
    axs[0].grid(alpha=.4); axs[0].legend(frameon=False, fontsize=8, ncol=2)
    a = axs[1]; L = [r["splitter_L_over_D"] for r in rows]
    a.plot(L, [r["Cd_mean"] for r in rows], "o-", color="#0b6e8a", label="Mean drag Cd")
    a.plot(L, [r["Cl_amp"] for r in rows], "s-", color="#c2410c", label="Lift amplitude Cl'")
    for r in rows:
        if not r["settled"]:
            a.annotate("still growing", (r["splitter_L_over_D"], r["Cl_amp"]), textcoords="offset points",
                       xytext=(-10, 12), ha="right", fontsize=8, color="#c2410c")
    a.set_xlabel("Splitter plate length L / D"); a.set_ylabel("Coefficient"); a.grid(alpha=.4)
    a2 = a.twinx(); a2.plot(L, [r["St"] or np.nan for r in rows], "^--", color="#7b8794", label="Strouhal St")
    a2.set_ylabel("Strouhal number"); a2.spines["top"].set_visible(False)
    h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels()
    a.legend(h1 + h2, l1 + l2, frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3)
    a.set_title("Effect of the splitter plate, Re = 100")
    fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/splitter_effect.png")
    json.dump(rows, open("figures/results.json", "w"), indent=2)

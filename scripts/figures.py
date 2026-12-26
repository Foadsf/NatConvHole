"""Figures of the paper from the files in data/.      usage: figures.py [NAME...]
`figures.py --collect RESULTS_FOLDER` first turns the raw results of sweep.py, transient.py and pdae_study.py into data/."""
import csv
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, FIG = os.path.join(ROOT, "data"), os.path.join(ROOT, "paper", "figures")
BLUE, ORANGE, AQUA, INK, MUTED, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 11, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True, "legend.frameon": False,
                     "lines.linewidth": 2, "lines.markersize": 8, "savefig.dpi": 200, "figure.facecolor": "white"})


def collect(folder):
    os.makedirs(DATA, exist_ok=True)
    rows = {}
    for f in sorted(glob.glob(os.path.join(folder, "*.jsonl"))):
        for ln in open(f, encoding="utf-8"):
            r = json.loads(ln)
            if r["status"] == "crashed" or "Nu" not in r and r["status"] != "failed":
                continue
            r["D_mm"] = float(r["D"].split("[")[0])
            r.setdefault("cells", 1.0)
            r.setdefault("buoyancy", True)
            rows[(r["backend"], r["D_mm"], r["cells"], r["buoyancy"])] = r
    keys = ["backend", "D_mm", "cells", "nodes", "buoyancy", "Ra", "status", "Nu", "Q_warm", "Q_cold", "Q_slot", "Q_gradient", "V_slot", "U_max", "Q0"]
    with open(os.path.join(DATA, "steady.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, keys, extrasaction="ignore")
        w.writeheader()
        for k in sorted(rows):
            w.writerow({q: f"{v:.8g}" if isinstance(v, float) else v for q, v in rows[k].items() if q in keys})
    for f in glob.glob(os.path.join(folder, "transient_*.json")):
        r = json.load(open(f))
        with open(os.path.join(DATA, os.path.basename(f)[:-5] + ".csv"), "w", newline="", encoding="utf-8") as g:
            w = csv.writer(g)
            names = ["t", "Nu", "Q_warm", "Q_cold", "Q_slot", "V_slot", "U_max"]
            w.writerow(["t_over_free_fall_time"] + names[1:])
            w.writerows([f"{row[n]:.8g}" for n in names] for row in r["rows"])
    late_means()


def late_means():
    """data/late_means.csv: means of the time dependent runs after the start-up, from data/transient_*.csv."""
    start = {"D50": 700, "D200": 450}           # free-fall times; at 50 mm the flow has settled by then, at 200 mm it keeps fluctuating
    with open(os.path.join(DATA, "late_means.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["solver", "D_mm", "cells", "Ra", "from", "to", "Nu", "Nu_sd", "Q_wall", "Q_slot", "Q_slot_sd"])
        for p in sorted(glob.glob(os.path.join(DATA, "transient_D*.csv"))):
            size, cells = os.path.basename(p).split("_")[1:3]
            r = [q for q in read(os.path.basename(p)) if q["t_over_free_fall_time"] > start[size]]
            mean, sd = ({k: float(g([q[k] for q in r])) for k in r[0]} for g in (np.mean, np.std))
            D = float(size[1:])
            w.writerow(["openfoam", f"{D:g}", cells[1:]] + [f"{v:.5g}" for v in (
                7677170 * (D / 200) ** 3, start[size], r[-1]["t_over_free_fall_time"], mean["Nu"], sd["Nu"], (mean["Q_warm"] + mean["Q_cold"]) / 2,
                mean["Q_slot"], sd["Q_slot"])])


def read(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as f:
        return [{k: (float(v) if v.replace(".", "").replace("-", "").replace("e", "").replace("+", "").isdigit() else v) for k, v in r.items()}
                for r in csv.DictReader(f)]


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".png"))
    plt.close(fig)
    print(name)


def grid():
    fig, ax = plt.subplots(figsize=(6.6, 4.2), layout="constrained")
    for b, c, lab in (("openfoam", BLUE, "OpenFOAM"), ("elmer", ORANGE, "Elmer")):
        p = sorted((1 / r["cells"], r["Nu"]) for r in read("steady.csv") if r["backend"] == b and r["D_mm"] == 10 and r["buoyancy"] == "True" and r["status"] == "converged")
        x, y = np.array(p).T
        ax.plot(x, y, "o-", color=c, label=lab, markeredgecolor="white")
    ax.set(xlim=(0, 2.1), xlabel="cell size, relative to the standard grid", ylabel="heat flow $Q/(k\\,\\Delta T)$")
    ax.plot([0, 0], [2.207, 2.204], "D", color=INK, markersize=6, clip_on=False, zorder=5)
    ax.annotate("extrapolated", (0, 2.2055), xytext=(12, -3), textcoords="offset points", color=MUTED)
    ax.legend(loc="center right")
    save(fig, "grid")


def heat():
    """Heat flow over the Rayleigh number: finest grid of each case."""
    fig, ax = plt.subplots(figsize=(7.2, 5), layout="constrained")
    best = {}
    for r in read("steady.csv"):
        if r["Nu"] != "" and r["buoyancy"] == "True":
            k = (r["backend"], r["D_mm"])
            if k not in best or r["cells"] > best[k]["cells"]:
                best[k] = r
    for b, c, m, lab in (("openfoam", BLUE, "o", "OpenFOAM, steady"), ("elmer", ORANGE, "s", "Elmer, steady")):
        p = sorted((r["Ra"], r["Nu"]) for k, r in best.items() if k[0] == b)
        if b == "elmer":                        # open squares, so that a point of OpenFOAM behind them stays visible
            ax.plot(*np.array(p).T, m, color=c, label=lab, markerfacecolor="none", markeredgewidth=2, markersize=12)
        else:
            ax.plot(*np.array(p).T, m, color=c, label=lab, markeredgecolor="white", markersize=9)
    late = {}
    for r in read("late_means.csv"):
        if r["D_mm"] not in late or r["cells"] > late[r["D_mm"]]["cells"]:
            late[r["D_mm"]] = r
    ax.plot([r["Ra"] for r in late.values()], [r["Nu"] for r in late.values()], "^", color=AQUA,
            label="OpenFOAM, in time", markeredgecolor="white", markersize=9)
    Q0 = 1 / (1 + 2 / np.pi * np.log(1 / np.sin(np.pi / 20)))
    ax.axhline(Q0, color=MUTED, linewidth=1.2)
    ax.text(2e6, Q0 * 1.08, "conduction only", color=MUTED, ha="right")
    ra = np.geomspace(0.6, 1.2e7, 300)
    ax.plot(ra, series(ra), color=MUTED, linewidth=1.2, linestyle="--")
    ax.text(3e4, series(3e4) * 0.42, "walls and slot in series", color=MUTED)
    ax.set(xscale="log", yscale="log", xlabel="Rayleigh number of the slot, $Ra_D$", ylabel="heat flow $Q/(k\\,\\Delta T)$", ylim=(0.3, 100))
    ax.legend(loc="upper left")
    save(fig, "heat")


def export_field(folder, D_mm, name, frame="last"):
    """Temperature and velocity of a solution of slot.py on an even grid: data/field_<name>.npz (needs Elmer Studio)."""
    if os.environ.get("ES_ROOT"):
        sys.path.insert(0, os.environ["ES_ROOT"])
    from elmerstudio.core.results import Solution
    from scipy.interpolate import LinearNDInterpolator
    sol, d = Solution(folder), float(D_mm) / 1000
    i = sol.frame_index(frame if frame in ("last", "first") else int(frame))
    pts = np.asarray(sol.topo.nodes)[:, :2] / d
    x, y = np.linspace(-5.05, 5.05, 304), np.linspace(-5, 5, 301)
    X, Y = np.meshgrid(x, y)
    v = LinearNDInterpolator(pts, np.column_stack([sol.evaluate(e, i) for e in ("T", "u", "v")]))(X, Y)
    v[(np.abs(X) < 0.05) & (np.abs(Y) > 0.5)] = np.nan
    np.savez_compressed(os.path.join(DATA, f"field_{name}.npz"), x=x, y=y, dT=(v[..., 0] - 298).astype("f2"), u=v[..., 1].astype("f2"), v=v[..., 2].astype("f2"))


def fields():
    names = [n for n in ("D1", "D10", "D30", "D200") if os.path.exists(os.path.join(DATA, f"field_{n}.npz"))]
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("bwr", ["#257de0", "#efefef", "#f47230"])
    fig, axes = plt.subplots(1, len(names), figsize=(3.3 * len(names), 4.7), layout="constrained", squeeze=False)
    for ax, n in zip(axes[0], names):
        f = np.load(os.path.join(DATA, f"field_{n}.npz"))
        im = ax.imshow(f["dT"].astype(float), extent=(-5.05, 5.05, -5, 5), origin="lower", cmap=cmap, vmin=-5, vmax=5)
        for s in (f["x"] <= -0.05, f["x"] >= 0.05):          # the chambers; the slot lies between them
            ax.streamplot(f["x"][s], f["y"], np.nan_to_num(f["u"][:, s].astype(float)), np.nan_to_num(f["v"][:, s].astype(float)), color=INK, linewidth=0.6, arrowsize=0.6, density=0.9)
        for a, b in ((-5, 4.5), (0.5, 4.5)):
            ax.add_patch(plt.Rectangle((-0.05, a), 0.1, b, color=INK))
        ax.set(xticks=[], yticks=[], xlim=(-5.05, 5.05), ylim=(-5, 5))
        ax.set_title(f"D = {n[1:]} mm", fontsize=12)
        ax.grid(False)
        ax.spines[:].set_visible(True)
    fig.colorbar(im, ax=axes[0].tolist(), orientation="horizontal", shrink=0.4, label="temperature above the mean, K")
    save(fig, "fields")


def series(Ra, HD=10, Pr=0.708, Cd=0.6):
    """Orifice flow through the slot in series with a laminar boundary layer on each outer wall (see the paper)."""
    out = []
    for r in np.atleast_1d(Ra):
        lo, hi = 0.0, 1.0                       # share of dT between the two chambers
        for _ in range(60):
            s = (lo + hi) / 2
            slot = Cd / 3 * (r * Pr) ** 0.5 * s ** 1.5
            wall = 0.52 * (r * HD ** 3) ** 0.25 * ((1 - s) / 2) ** 1.25
            lo, hi = (s, hi) if slot < wall else (lo, s)
        out.append(slot)
    return np.array(out) if np.ndim(Ra) else out[0]


def history():
    finest = {}
    for f in glob.glob(os.path.join(DATA, "transient_D*.csv")):
        D, cells = (float(q[1:]) for q in os.path.basename(f).split("_")[1:3])
        finest[D] = max(finest.get(D, (0, "")), (cells, f))
    files = [finest[D][1] for D in sorted(finest)]
    fig, axes = plt.subplots(len(files), 1, figsize=(7.2, 2.5 * len(files)), layout="constrained", sharex=True, squeeze=False)
    for ax, f in zip(axes[:, 0], files):
        r = read(os.path.basename(f))
        t = [q["t_over_free_fall_time"] for q in r]
        ax.plot(t, [q["Q_slot"] for q in r], color=AQUA, linewidth=1.2, label="through the slot")
        ax.plot(t, [q["Q_warm"] for q in r], color=ORANGE, label="out of the warm wall")
        ax.plot(t, [q["Q_cold"] for q in r], color=BLUE, label="into the cold wall")
        ax.set(ylabel="W/m", ylim=(0, None))
        ax.set_title(f"D = {float(os.path.basename(f).split('_')[1][1:]):g} mm", loc="left", fontsize=11)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), ncols=3, loc="outside upper center", fontsize=10)
    axes[-1, 0].set_xlabel("time / free-fall time of the slot")
    save(fig, "history")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["--collect"]:
        collect(a[1])
        a = a[2:]
    if a[:1] == ["--field"]:
        export_field(*a[1:])
        a = []
    for n in a:
        globals()[n]()

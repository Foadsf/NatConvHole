"""Charts of the paper from the files in data/ (the pictures of the flow are in visuals.py).      usage: figures.py [grid] [heat]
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
plt.rcParams.update({"font.size": 11, "font.family": ["Segoe UI", "DejaVu Sans"], "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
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
    fig, ax = plt.subplots(figsize=(8, 4.2), layout="constrained")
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
    """Heat flow over the slot height for 10 K: finest grid of each case. Both axes are pure numbers in other clothes: Ra = 9.6e8 D^3 and Q/(k dT) = W per metre / 0.262."""
    unit = 0.262                                # k dT, W/m
    fig = plt.figure(figsize=(11, 5.9))
    ax = fig.add_axes([0.075, 0.135, 0.905, 0.74])
    best = {}
    for r in read("steady.csv"):
        if r["Nu"] != "" and r["buoyancy"] == "True":
            k = (r["backend"], r["D_mm"])
            if k not in best or r["cells"] > best[k]["cells"]:
                best[k] = r
    late = {}
    for r in read("late_means.csv"):
        if r["D_mm"] not in late or r["cells"] > late[r["D_mm"]]["cells"]:
            late[r["D_mm"]] = r
    for x in (2.6, 25):
        ax.axvline(x, color="#c2c2c2", linewidth=1)
    for x, head, text in ((0.85, "Conduction", "the air is too slow to matter"), (2.8, "Circulation takes over", "from 5 to 20 mm the heat grows tenfold"), (27, "The rise slows down", "the heat must cross thin air layers at the outer walls")):
        ax.text(x, 58, head, fontsize=12.5, fontweight="semibold", va="center")
        ax.text(x, 41, text, fontsize=10, color=MUTED, va="center")
    D = np.geomspace(0.8, 260, 300)
    ax.plot(D, series(9.6e-1 * D ** 3) * unit, color=MUTED, linewidth=1.5, linestyle=(0, (6, 4)))
    ax.text(66, 3.5, "estimate by hand:\nslot and wall layers in series", color=MUTED, fontsize=10, va="top")
    Q0 = 0.434 * unit
    ax.axhline(Q0, color=MUTED, linewidth=1.5, linestyle=(0, (6, 4)))
    ax.text(255, Q0 * 1.08, "conduction alone, 0.11 W/m", color=MUTED, ha="right", va="bottom", fontsize=10)
    for b, c, m, lab in (("openfoam", BLUE, "o", "OpenFOAM, steady"), ("elmer", ORANGE, "s", "Elmer, steady")):
        p = np.array(sorted((r["D_mm"], r["Nu"] * unit) for k, r in best.items() if k[0] == b)).T
        if b == "elmer":                        # open squares, so that a point of OpenFOAM behind them stays visible
            ax.plot(*p, m, color=c, label=lab, markerfacecolor="none", markeredgewidth=2, markersize=14)
        else:
            ax.plot(*p, m, color=c, label=lab, markeredgecolor="white", markersize=11)
    ax.plot([r["D_mm"] for r in late.values()], [r["Nu"] * unit for r in late.values()], "^", color=AQUA, label="OpenFOAM, stepped in time", markeredgecolor="white", markersize=12)
    for d, q, dx, dy in ((10, "0.58", 14, -9), (50, "6.0", -13, 3), (200, "18.7", -14, -2)):
        ax.annotate(q + " W/m", (d, float(q)), xytext=(dx, dy), textcoords="offset points", fontsize=12.5, fontweight="semibold", ha="left" if dx > 0 else "right", va="center")
    ticks = [1, 2, 5, 10, 20, 30, 50, 100, 200]
    ax.set(xscale="log", yscale="log", xlim=(0.8, 260), ylim=(0.06, 80), ylabel="heat flow, W per metre of slot", xlabel="height of the slot, with its Rayleigh number")
    ax.set_xticks(ticks, [f"{t} mm\n" + (f"{0.96 * t ** 3:,.1f}" if t < 5 else f"{float(f'{0.96 * t ** 3:.2g}'):,.0f}").replace(",", " ") for t in ticks])
    ax.set_yticks([0.1, 1, 10], ["0.1", "1", "10"])
    ax.minorticks_off()
    ax.legend(loc="lower left", bbox_to_anchor=(-0.005, 1.0), ncols=3, fontsize=10.5, handletextpad=0.4)
    save(fig, "heat")


class Sampler:
    """Reads temperature (K above the mean) and velocity (m/s) of a solution of slot.py on any even grid (needs Elmer Studio)."""

    def __init__(self, folder, D_mm):
        if os.environ.get("ES_ROOT"):
            sys.path.insert(0, os.environ["ES_ROOT"])
        from elmerstudio.core.results import Solution
        from scipy.spatial import Delaunay
        self.sol = Solution(folder)
        self.tri = Delaunay(np.asarray(self.sol.topo.nodes)[:, :2] / (float(D_mm) / 1000))
        self.times = np.array(self.sol.meta.get("times") or [0.0], dtype=float)

    def frame(self, i):
        a = self.sol.arrays(int(i))
        return np.column_stack([a["temperature"] - 298, a["velocity"][:, :2]])

    def grid(self, values, x, y):
        X, Y = np.meshgrid(x, y)
        P = np.column_stack([X.ravel(), Y.ravel()])
        t = self.tri.find_simplex(P, tol=1e-9)
        m = self.tri.transform[t]
        c = np.einsum("nij,nj->ni", m[:, :2], P - m[:, 2])
        w = np.column_stack([c, 1 - c.sum(1)])
        v = np.einsum("nij,ni->nj", values[self.tri.simplices[t]], w)
        v[(t < 0) | (np.abs(P[:, 0]) < 0.05) & (np.abs(P[:, 1]) > 0.5)] = np.nan
        return v.reshape(X.shape + (3,))


ROOM = np.linspace(-5.05, 5.05, 506), np.linspace(-5, 5, 501)
NEAR = np.linspace(-1.5, 1.5, 301), np.linspace(-1, 1, 201)


def save_field(name, s, values, grid=ROOM):
    v = s.grid(values, *grid)
    np.savez_compressed(os.path.join(DATA, f"field_{name}.npz"), x=grid[0], y=grid[1], dT=v[..., 0].astype("f2"), u=v[..., 1].astype("f2"), v=v[..., 2].astype("f2"))
    print("field", name, flush=True)


def export_field(folder, D_mm, name, frame="-1"):
    """data/field_<name>.npz: one frame of a solution of slot.py or transient.py."""
    s = Sampler(folder, D_mm)
    save_field(name, s, s.frame(int(frame) % len(s.times)))


def frame_sum(job):
    folder, D_mm, frames = job
    s = Sampler(folder, D_mm)
    return sum(s.frame(i) for i in frames)


def export_run(folder, D_mm, name, tff, start, *stages):
    """The mean of a time dependent run from `start` on (field_<name>_mean.npz), and the frames nearest to the times `stages`, in free-fall times."""
    from concurrent.futures import ProcessPoolExecutor
    s = Sampler(folder, D_mm)
    t = s.times / float(tff)
    late = np.flatnonzero(t > float(start) - 1e-6)
    with ProcessPoolExecutor(4) as pool:
        mean = sum(pool.map(frame_sum, [(folder, D_mm, late[k::4]) for k in range(4)])) / len(late)
    print("mean of", len(late), "frames from", t[late[0]], "to", t[late[-1]])
    save_field(name + "_mean", s, mean)
    save_field(name + "_mean_slot", s, mean, NEAR)
    for q in stages:
        save_field(f"{name}_t{q}", s, s.frame(np.argmin(np.abs(t - float(q)))))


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


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["--collect"]:
        collect(a[1])
        a = a[2:]
    if a[:1] == ["--field"]:
        export_field(*a[1:])
        a = []
    if a[:1] == ["--run"]:
        export_run(*a[1:])
        a = []
    for n in a:
        globals()[n]()

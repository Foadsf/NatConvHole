"""Pictures of the computed flow, from the fields in data/.      usage: visuals.py how | sizes | startup | anim FRAMES_FOLDER
Colour is temperature. The fine texture is drawn out along the flow (line integral convolution): its lines are streamlines, and it fades where the air is slow.
`anim` needs the output of continue_run.sh and ffmpeg. All others need the files in data/ only."""
import os
import sys

import figures as F
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

INK, MUTED, GRID, BLUE, ORANGE, AQUA = F.INK, F.MUTED, F.GRID, F.BLUE, F.ORANGE, F.AQUA
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 11})
CMAP = LinearSegmentedColormap.from_list("coolwarm2", ["#0f4a96", "#257de0", "#84b9f3", "#efefef", "#f9b38c", "#f47230", "#b23a10"])
TFF, K, RHO_CP = 0.7795838, 0.0262, 1190.5              # free-fall time of the 0.2 m slot, s; conductivity, W/(m K); heat capacity, J/(m3 K)
WATTS = {1: ("0.11", "1"), 10: ("0.58", "5"), 30: ("3.5", "31"), 200: ("18.7", "165")}      # W/m and times conduction: the table in section 5


def field(name):
    f = np.load(os.path.join(F.DATA, f"field_{name}.npz"))
    return {k: f[k].astype(float) for k in f.files}


def resample(f, nx, ny):
    """The field on nx * ny pixels. Holes (the wall) are filled first, so that the edges stay clean; the wall is drawn on top."""
    from scipy.ndimage import distance_transform_edt, map_coordinates
    y, x = np.meshgrid(np.linspace(0, len(f["y"]) - 1, ny), np.linspace(0, len(f["x"]) - 1, nx), indexing="ij")
    out = {}
    for k in ("dT", "u", "v"):
        a = f[k]
        bad = np.isnan(a)
        if bad.any():
            a = a[tuple(distance_transform_edt(bad, return_distances=False, return_indices=True))]
            if k != "dT":
                a = np.where(bad, 0, a)
        out[k] = map_coordinates(a, [y, x], order=1)
    return out


def lic(u, v, length=26, seed=1):
    """Line integral convolution: noise averaged along the streamline through each pixel."""
    from numba import njit, prange

    @njit(parallel=True, fastmath=True)
    def run(u, v, noise, n):
        h, w = u.shape
        out = np.zeros((h, w))
        for i in prange(h):
            for j in range(w):
                s = noise[i, j]
                c = 1.0
                for d in (1.0, -1.0):
                    y, x = float(i), float(j)
                    for q in range(n):
                        a, b = int(y + 0.5), int(x + 0.5)
                        vx, vy = u[a, b], v[a, b]
                        m = (vx * vx + vy * vy) ** 0.5
                        if m < 1e-12:
                            break
                        x += d * vx / m
                        y += d * vy / m
                        if x < 0 or y < 0 or x > w - 1 or y > h - 1:
                            break
                        g = 0.5 + 0.5 * np.cos(np.pi * q / n)
                        s += g * noise[int(y + 0.5), int(x + 0.5)]
                        c += g
                out[i, j] = s / c
        return out

    from scipy.ndimage import gaussian_filter
    noise = gaussian_filter(np.random.default_rng(seed).random(u.shape), 0.8)
    a = run(u, v, noise, length)
    a = (a - a.mean()) / a.std()
    return np.clip(a / 2.2, -1, 1)


def picture(f, px=900, strength=0.30, limit=5):
    """Temperature as colour, flow as texture: an RGB image, its first row at the bottom."""
    w = f["x"][-1] - f["x"][0]
    h = f["y"][-1] - f["y"][0]
    r = resample(f, px, round(px * h / w))
    rgb = CMAP((r["dT"] / limit + 1) / 2)[..., :3]
    speed = np.hypot(r["u"], r["v"])
    show = np.clip(speed / (0.35 * np.percentile(speed, 90) + 1e-30), 0, 1) ** 0.6
    t = (lic(r["u"], r["v"]) * show * strength)[..., None]
    return np.where(t > 0, rgb + (1 - rgb) * t * 1.3, rgb * (1 + t)).clip(0, 1)


def room(ax, f, px=900, **kw):
    ax.imshow(picture(f, px, **kw), extent=(f["x"][0], f["x"][-1], f["y"][0], f["y"][-1]), origin="lower", interpolation="lanczos")
    lo, hi = f["y"][0], f["y"][-1]
    for a, b in ((lo, -0.5), (0.5, hi)):
        ax.add_patch(Rectangle((-0.05, a), 0.1, b - a, color=INK, linewidth=0))
    ax.set(xticks=[], yticks=[], xlim=(f["x"][0], f["x"][-1]), ylim=(lo, hi))
    ax.grid(False)
    ax.spines[:].set_visible(False)


def outer_walls(ax, width=0.16):
    for x, c in ((-5.05 - width, ORANGE), (5.05, BLUE)):
        ax.add_patch(Rectangle((x, -5), width, 10, color=c, linewidth=0, clip_on=False))
    ax.set_xlim(-5.05 - width, 5.05 + width)


def key(fig, box, label="temperature above or below 298 K"):
    ax = fig.add_axes(box)
    ax.imshow(np.linspace(0, 1, 256)[None], cmap=CMAP, aspect="auto", extent=(-5, 5, 0, 1))
    ax.set(yticks=[], xticks=[-5, 0, 5], xticklabels=["−5 K", "0", "+5 K"])
    ax.tick_params(length=0, labelsize=9.5)
    ax.spines[:].set_visible(False)
    ax.grid(False)
    ax.set_title(label, fontsize=9.5, color=MUTED, pad=4)


def badge(ax, x, y, n):
    ax.text(x, y, str(n), ha="center", va="center", fontsize=12, fontweight="bold", color="white", zorder=9,
            bbox={"boxstyle": "circle,pad=0.32", "facecolor": INK, "edgecolor": "white", "linewidth": 1.6})


def how():
    """How the heat travels: the mean flow at 0.2 m, the slot from close by, and the temperature over the height."""
    f, s = field("D200_mean"), field("D200_mean_slot")
    fig = plt.figure(figsize=(11, 6.9))
    ax = fig.add_axes([0.035, 0.155, 0.565, 0.79])
    room(ax, f, 1300)
    outer_walls(ax)
    ax.set_aspect("equal")
    ax.text(-5.35, 0, "warm wall, 303 K", rotation=90, ha="right", va="center", fontsize=11)
    ax.text(5.35, 0, "cold wall, 293 K", rotation=270, ha="left", va="center", fontsize=11)
    for n, x, y in ((1, -4.45, 0.9), (2, -2.6, 4.2), (3, 0.75, 0.75), (4, 4.45, -0.9), (5, 2.6, -4.2), (6, -0.75, -0.75)):
        badge(ax, x, y, n)
    # the slot from close by, with the velocity in it
    a2 = fig.add_axes([0.665, 0.60, 0.32, 0.345])
    room(a2, s, 700, strength=0.16)
    a2.set(xlim=(-1.2, 1.2), ylim=(-0.86, 0.86))
    a2.set_aspect("equal")
    mid = np.argmin(np.abs(s["x"]))
    y, u = s["y"], s["u"][:, mid]
    inside = np.abs(y) <= 0.5
    scale = 0.75 / np.nanmax(np.abs(u[inside]))
    for q in np.linspace(-0.43, 0.43, 11):
        uu = np.interp(q, y[inside], np.nan_to_num(u[inside])) * scale
        if abs(uu) > 0.08:
            a2.annotate("", (uu, q), (0, q), arrowprops={"arrowstyle": "-|>,head_width=0.22,head_length=0.4", "color": INK, "linewidth": 1.5, "shrinkA": 0, "shrinkB": 0})
    a2.plot([0, 0], [-0.5, 0.5], color=INK, linewidth=1)
    a2.set_title("The slot, 0.2 m high", loc="left", fontsize=12, fontweight="semibold")
    top = np.nanmax(u[inside])
    print("mean speed in the slot, m/s: up to", round(float(top), 3), "and", round(float(np.nanmin(u[inside])), 3))
    a2.text(1.16, 0.74, "warm air out", ha="right", va="center", fontsize=10.5)
    a2.text(-1.16, -0.74, "cold air in", ha="left", va="center", fontsize=10.5)
    # layers: temperature over the height
    a3 = fig.add_axes([0.705, 0.155, 0.265, 0.345])
    H = (f["y"] + 5) / 5
    for side, c in ((f["x"] < -0.06, ORANGE), (f["x"] > 0.06, BLUE)):
        m = np.nanmean(f["dT"][:, side], axis=1)
        a3.plot(m, H, color=c, linewidth=2.5)
        print("mean above/below the middle:", round(float(m[H > 1].mean()), 2), round(float(m[H < 1].mean()), 2))
    a3.axhspan(0.9, 1.1, color="#f1f1f1", linewidth=0)
    a3.text(-4.8, 1.0, "slot", va="center", fontsize=9.5, color=MUTED)
    a3.set(xlim=(-5, 5), ylim=(0, 2), xlabel="mean temperature, K from 298 K", ylabel="height, m", xticks=[-5, -2.5, 0, 2.5, 5], yticks=[0, 0.5, 1, 1.5, 2])
    a3.set_xticklabels(["−5", "−2.5", "0", "2.5", "5"])
    a3.set_title("Each chamber has two layers", loc="left", fontsize=12, fontweight="semibold")
    a3.text(2.05, 0.46, "warm side", va="center", fontsize=10)
    a3.plot([1.35, 1.85], [0.46, 0.46], color=ORANGE, linewidth=2.5)
    a3.text(2.05, 0.26, "cold side", va="center", fontsize=10)
    a3.plot([1.35, 1.85], [0.26, 0.26], color=BLUE, linewidth=2.5)
    key(fig, [0.20, 0.055, 0.235, 0.022])
    F.save(fig, "how")


def sizes():
    """The flow at four slot heights, with the heat that passes."""
    fig = plt.figure(figsize=(11, 4.5))
    w, gap = 0.232, 0.0187
    for i, (D, (watts, times)) in enumerate(WATTS.items()):
        x = 0.008 + i * (w + gap)
        ax = fig.add_axes([x, 0.36, w, w * 11 / 4.5 * 10 / 10.5])
        room(ax, field(f"D{D}"), 620)
        outer_walls(ax, 0.2)
        fig.text(x, 0.955, f"{D} mm slot", fontsize=13.5, fontweight="semibold", va="center")
        fig.text(x, 0.285, f"{watts} W/m", fontsize=19, fontweight="semibold", va="center")
        fig.text(x, 0.205, "conduction alone" if times == "1" else f"{times} times conduction", fontsize=11, color=MUTED, va="center")
    key(fig, [0.387, 0.055, 0.226, 0.026])
    F.save(fig, "fields")


def startup():
    """The first minutes at 0.2 m: four moments above the heat flow over time."""
    r = F.read("transient_D200_c1.5_g20_dt0.02.csv")
    t = np.array([q["t_over_free_fall_time"] for q in r])
    stages = [(25, "Air moves along the outer walls."), (100, "Layers grow from ceiling and floor."), (200, "The layers reach the slot."), (300, "Warm and cold air change places.")]
    fig = plt.figure(figsize=(11, 7.6))
    w, gap = 0.232, 0.0187
    for i, (q, text) in enumerate(stages):
        x = 0.008 + i * (w + gap)
        ax = fig.add_axes([x, 0.575, w, w * 11 / 7.6 * 10 / 10.5])
        room(ax, field(f"D200_t{q}"), 620)
        outer_walls(ax, 0.2)
        fig.text(x, 0.965, f"after {q * TFF:.0f} s" if q * TFF < 100 else f"after {q * TFF / 60:.1f} minutes", fontsize=13, fontweight="semibold", va="center")
        fig.text(x, 0.922, text, fontsize=10.5, color=MUTED, va="center")
        badge(ax, -4.35, 4.3, i + 1)
    for box, name, D, tff in (([0.062, 0.275, 0.755, 0.215], "transient_D200_c1.5_g20_dt0.02.csv", 200, TFF), ([0.062, 0.075, 0.755, 0.125], "transient_D50_c1_g6_dt0.025.csv", 50, TFF / 2)):
        ax = fig.add_axes(box)
        r = F.read(name)
        t = np.array([q["t_over_free_fall_time"] for q in r])
        ax.plot(t, [q["Q_slot"] for q in r], color=AQUA, linewidth=1.3)
        ax.plot(t, [q["Q_warm"] for q in r], color=ORANGE, linewidth=2)
        ax.plot(t, [q["Q_cold"] for q in r], color=BLUE, linewidth=2)
        ax.set(xlim=(0, 1000), ylim=(0, 32 if D == 200 else 8), ylabel="W/m")
        ax.set_title(f"Heat flow, {D} mm slot", loc="left", fontsize=11.5, fontweight="semibold", pad=14 if D == 200 else 5)
        if D == 200:
            for i, (q, _) in enumerate(stages):
                ax.axvline(q, color=INK, linewidth=0.8)
                ax.text(q, 32, str(i + 1), ha="center", va="center", fontsize=9, fontweight="bold", color="white", bbox={"boxstyle": "circle,pad=0.25", "facecolor": INK, "edgecolor": "white"})
            for y, c, lab in ((26, AQUA, "through the slot"), (19, ORANGE, "out of the warm wall"), (12, BLUE, "into the cold wall")):
                ax.plot([1012, 1036], [y, y], color=c, linewidth=2.5, clip_on=False)
                ax.text(1044, y, lab, va="center", fontsize=9.5, clip_on=False)
        else:
            ax.set_xlabel("time, in free-fall times of the slot (0.78 s at 200 mm, 0.39 s at 50 mm)")
    F.save(fig, "history")


def read_foam(text, n, width):
    """The internal field of an OpenFOAM file in ascii."""
    a = text.index("internalField")
    a = text.index("(", a) + 1
    b = text.index("\n)", a)
    s = text[a:b].replace("(", " ").replace(")", " ") if width > 1 else text[a:b]
    v = np.array(s.split(), dtype=float)
    return v.reshape(n, width) if width > 1 else v


def anim(folder, *opts):
    """The 0.2 m slot in motion: paper/figures/flow.gif."""
    import subprocess
    import tarfile
    import tempfile
    from scipy.interpolate import RegularGridInterpolator
    from scipy.spatial import Delaunay
    cache = os.path.join(folder, "frames.npz")
    xg, yg = np.linspace(-5.05, 5.05, 506), np.linspace(-5, 5, 501)
    if not os.path.exists(cache):
        txt = open(os.path.join(folder, "C")).read()
        n = int(txt[txt.index("nonuniform"):].split("\n")[1])
        C = read_foam(txt, n, 3)[:, :2] / 0.2
        C -= (C.max(0) + C.min(0)) / 2
        X, Y = np.meshgrid(xg, yg)
        P = np.column_stack([X.ravel(), Y.ravel()])
        # cell centres do not reach the walls: outside their hull the nearest cell counts
        tri = Delaunay(C)
        t = tri.find_simplex(P)
        m = tri.transform[t]
        c = np.einsum("nij,nj->ni", m[:, :2], P - m[:, 2])
        w = np.column_stack([c, 1 - c.sum(1)])
        idx = tri.simplices[t]
        from scipy.spatial import cKDTree
        out = t < 0
        near = cKDTree(C).query(P[out])[1]
        idx[out], w[out] = near[:, None], 1 / 3
        T, U, times = {}, {}, []
        with tarfile.open(os.path.join(folder, "frames.tgz")) as z:
            for q in z:
                d, k = q.name.split("/")
                a = read_foam(z.extractfile(q).read().decode(), n, 3 if k == "U" else 1)
                a = a[:, :2] if k == "U" else a[:, None] - 298
                (U if k == "U" else T)[float(d)] = np.einsum("nij,ni->nj", a[idx], w).astype("f4")
        times = sorted(T)
        shape = X.shape
        np.savez(cache, t=np.array(times), dT=np.array([T[q][:, 0].reshape(shape) for q in times]), u=np.array([U[q][:, 0].reshape(shape) for q in times]),
                 v=np.array([U[q][:, 1].reshape(shape) for q in times]))
    z = np.load(cache)
    t, dT, u, v = z["t"], z["dT"], z["u"], z["v"]
    t = t - t[0]
    # heat through the slot, in its middle section
    mid = np.abs(yg) <= 0.5
    j = np.argmin(np.abs(xg))
    dy = (yg[1] - yg[0]) * 0.2
    dx = (xg[1] - xg[0]) * 0.2
    q = (RHO_CP * u[:, mid, j] * dT[:, mid, j] - K * (dT[:, mid, j + 1] - dT[:, mid, j - 1]) / (2 * dx)).sum(1) * dy
    print(f"{len(t)} frames, {t[-1]:.1f} s; heat through the slot: mean {q.mean():.1f}, sd {q.std():.1f}, from {q.min():.1f} to {q.max():.1f} W/m")
    fps, size = 20, 520
    first = int(opts[0]) if opts else 0
    # tracers, carried by the computed velocity
    rng = np.random.default_rng(3)
    N, trail, sub = 1000, 9, 4
    P = np.column_stack([rng.uniform(-5, 5, N), rng.uniform(-4.95, 4.95, N)])
    life = rng.integers(10, 90, N)
    past = np.repeat(P[None], trail, 0)
    fig = plt.figure(figsize=(6.4, 8.1), dpi=100)
    ax = fig.add_axes([0.045, 0.205, 0.91, 0.91 * 6.4 / 8.1 * 10 / 10.42])
    im = ax.imshow(dT[0], extent=(-5.05, 5.05, -5, 5), origin="lower", cmap=CMAP, vmin=-5, vmax=5, interpolation="bilinear")
    for a, b in ((-5, 4.5), (0.5, 4.5)):
        ax.add_patch(Rectangle((-0.05, a), 0.1, b, color=INK, linewidth=0, zorder=5))
    outer_walls(ax)
    ax.set(xticks=[], yticks=[], ylim=(-5, 5))
    ax.grid(False)
    ax.spines[:].set_visible(False)
    from matplotlib.collections import LineCollection
    lines = LineCollection([], colors=INK, linewidths=1.1, alpha=0.6, zorder=4)
    ax.add_collection(lines)
    fig.text(0.045, 0.968, "Warm air out, cold air in: a 0.2 m slot", fontsize=14.5, fontweight="semibold", va="center")
    fig.text(0.045, 0.924, "warm wall 303 K", fontsize=10.5, color=MUTED, va="center")
    fig.text(0.955, 0.924, "cold wall 293 K", fontsize=10.5, color=MUTED, va="center", ha="right")
    a2 = fig.add_axes([0.095, 0.06, 0.86, 0.105])
    a2.set(xlim=(0, t[-1]), ylim=(0, 40), yticks=[0, 20, 40])
    a2.tick_params(labelsize=9)
    a2.axhline(18.7, color=MUTED, linewidth=1.2, linestyle=(0, (6, 4)))
    trace, = a2.plot([], [], color=AQUA, linewidth=2)
    dot, = a2.plot([], [], "o", color=AQUA, markersize=8, markeredgecolor="white", markeredgewidth=1.5, clip_on=False)
    a2.set_title("heat through the slot, W per metre; dashed: long-term mean 18.7", loc="left", fontsize=10, color=INK, pad=4)
    a2.set_xlabel("time, s", fontsize=9, labelpad=1)
    tmp = tempfile.mkdtemp()
    dt = (t[1] - t[0]) / sub / 0.2                       # lengths in slot heights
    count = 0
    for i in range(len(t)):
        fu = RegularGridInterpolator((yg, xg), np.stack([u[i], v[i]], -1), bounds_error=False, fill_value=0)
        past = np.roll(past, 1, 0)
        for _ in range(sub):
            k1 = fu(P[:, ::-1])
            P = P + dt * fu((P + dt / 2 * k1)[:, ::-1])
        life -= 1
        bad = (life < 0) | (np.abs(P[:, 0]) > 5.04) | (np.abs(P[:, 1]) > 4.99) | (np.abs(P[:, 0]) < 0.05) & (np.abs(P[:, 1]) > 0.5)
        P[bad] = np.column_stack([rng.uniform(-5, 5, bad.sum()), rng.uniform(-4.95, 4.95, bad.sum())])
        life[bad] = rng.integers(40, 90, bad.sum())
        past[:, bad] = P[bad]
        past[0] = P
        if i < first or i % 2 and "half" in opts:
            continue
        im.set_data(dT[i])
        lines.set_segments(past.transpose(1, 0, 2))
        trace.set_data(t[:i + 1], q[:i + 1])
        dot.set_data([t[i]], [q[i]])
        fig.savefig(os.path.join(tmp, f"{count:04d}.png"), dpi=100)
        count += 1
    gif = os.path.join(F.FIG, "flow.gif")
    rate = fps / 2 if "half" in opts else fps
    pal = "split[a][b];[a]palettegen=max_colors=200:stats_mode=full[p];[b][p]paletteuse=dither=bayer:bayer_scale=5:diff_mode=rectangle"
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(rate), "-i", os.path.join(tmp, "%04d.png"), "-vf", f"scale={size}:-1:flags=lanczos,{pal}", gif], check=True)
    print(count, "frames,", round(os.path.getsize(gif) / 1e6, 1), "MB; png frames in", tmp)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])

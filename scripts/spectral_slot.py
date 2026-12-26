"""Independent reference: steady Boussinesq convection through a slot in an infinitely thin insulated wall between two
half-ellipses of air, by Chebyshev collocation and Newton's method in the coordinates x + iy = a sinh(xi + i eta).

Units: length a = D/2, velocity alpha/a, T from 0 (cold) to 1 (warm).  Unknowns psi (u = psi_y, v = -psi_x) and T.
  J(psi, om) = Pr lap(om) + (Ra/8) Pr (x_xi T_xi + x_eta T_eta),   om = -lap(psi)/h2,   h2 = sinh^2 xi + cos^2 eta
  J(psi, T)  = lap(T),    J(f, g) = f_eta g_xi - f_xi g_eta,   lap = d2/dxi2 + d2/deta2
Ra is built with the slot height D.  Conduction only: Q/(k dT) = pi/(2 Xi), cosh(Xi) = 2 R/D."""
import argparse
import json
import time

import numpy as np
import scipy.linalg as sl


def cheb(n, a, b):
    t = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.hstack([2, np.ones(n - 1), 2]) * (-1) ** np.arange(n + 1)
    X = np.tile(t, (n + 1, 1)).T
    D = np.outer(c, 1 / c) / (X - X.T + np.eye(n + 1))
    D -= np.diag(D.sum(axis=1))
    w = np.zeros(n + 1)                       # Clenshaw-Curtis
    for k in range(n + 1):
        s = sum((1 if 2 * j == n else 2) / (4 * j * j - 1) * np.cos(2 * j * k * np.pi / n) for j in range(1, n // 2 + 1))
        w[k] = (1 if k in (0, n) else 2) / n * (1 - s)
    return a + (b - a) * (t + 1) / 2, D * 2 / (b - a), w * (b - a) / 2


class Slot:
    def __init__(self, Xi, Pr=0.708, nx=32, ny=32):
        self.Xi, self.Pr = Xi, Pr
        self.x, Dx, self.wx = cheb(nx, -Xi, Xi)
        self.y, Dy, self.wy = cheb(ny, -np.pi / 2, np.pi / 2)
        Ix, Iy = np.eye(nx + 1), np.eye(ny + 1)
        k = np.kron
        self.shape = (nx + 1, ny + 1)
        self.X, self.E = np.meshgrid(self.x, self.y, indexing="ij")
        X, E = self.X.ravel(), self.E.ravel()
        self.dx, self.dy = k(Dx, Iy), k(Ix, Dy)
        self.L = k(Dx @ Dx, Iy) + k(Ix, Dy @ Dy)
        h2 = np.sinh(X) ** 2 + np.cos(E) ** 2
        gx, gy = np.sinh(2 * X), -np.sin(2 * E)                    # gradient of h2
        lg = 2 * np.cosh(2 * X) - 2 * np.cos(2 * E)                # its Laplacian
        L, dx, dy = self.L, self.dx, self.dy
        d = lambda v, M: v[:, None] * M  # noqa: E731
        # h2^3 lap(Z/h2) and h2^3 d(Z/h2) with Z = lap(psi): no division, regular at the lips where h2 = 0
        LZ = d(h2 ** 2, L) - 2 * d(h2 * gx, dx) - 2 * d(h2 * gy, dy) - np.diag(h2 * lg - 2 * (gx ** 2 + gy ** 2))
        self.visc = LZ @ L                                         # = -h2^3 lap(om)
        self.ox = (d(h2 ** 2, dx) - np.diag(h2 * gx)) @ L          # = -h2^3 om_xi
        self.oy = (d(h2 ** 2, dy) - np.diag(h2 * gy)) @ L
        self.buoy = d(h2 ** 3 * np.cosh(X) * np.cos(E), dx) - d(h2 ** 3 * np.sinh(X) * np.sin(E), dy)
        i, j = np.divmod(np.arange(X.size), ny + 1)
        self.bx, self.by = (i == 0) | (i == nx), (j == 0) | (j == ny)
        self.bnd = self.bx | self.by
        # clamped: psi = 0 on the boundary; its normal slope replaces the equation next to the boundary
        near_x, near_y = ((i == 1) | (i == nx - 1)) & ~self.by, ((j == 1) | (j == ny - 1)) & ~self.bx
        self.slope = {}
        for q in np.where(near_x & ~self.bnd)[0]:
            self.slope[q] = (dx, q - (ny + 1) if i[q] == 1 else q + (ny + 1))
        for q in np.where(near_y & ~near_x & ~self.bnd)[0]:
            self.slope[q] = (dy, q - 1 if j[q] == 1 else q + 1)
        self.i, self.j, self.nx, self.ny = i, j, nx, ny

    def solve(self, Ra, start=None, tol=1e-10, maxit=30, verbose=False):
        n = self.X.size
        Pr, G = self.Pr, Ra / 8 * self.Pr
        T0 = 0.5 - self.X.ravel() / (2 * self.Xi)
        z = np.concatenate([np.zeros(n), T0]) if start is None else start.copy()
        s = self.slope
        rows = np.array(sorted(s))
        S = np.array([s[q][0][s[q][1]] for q in rows])
        hist = []
        for it in range(maxit):
            p, T = z[:n], z[n:]
            px, py, Tx, Ty = self.dx @ p, self.dy @ p, self.dx @ T, self.dy @ T
            ox, oy = self.ox @ p, self.oy @ p
            # momentum: -(psi_eta ox - psi_xi oy) = -Pr visc + G buoy T   (times h2^3)
            F1 = -(py * ox - px * oy) + Pr * (self.visc @ p) - G * (self.buoy @ T)
            F2 = py * Tx - px * Ty - self.L @ T
            d = lambda v, M: v[:, None] * M  # noqa: E731
            A = np.zeros((2 * n, 2 * n))
            A[:n, :n] = -(d(ox, self.dy) + d(py, self.ox) - d(oy, self.dx) - d(px, self.oy)) + Pr * self.visc
            A[:n, n:] = -G * self.buoy
            A[n:, :n] = d(Tx, self.dy) - d(Ty, self.dx)
            A[n:, n:] = d(py, self.dx) - d(px, self.dy) - self.L
            b = np.where(self.bnd)[0]
            A[b] = 0
            A[b, b] = 1
            F1[b] = p[b]
            A[rows] = 0
            A[rows, :n] = S
            F1[rows] = S @ p
            iso = np.where(self.bx)[0]
            A[n + iso] = 0
            A[n + iso, n + iso] = 1
            F2[iso] = T[iso] - T0[iso]
            ins = np.where(self.by & ~self.bx)[0]
            A[n + ins] = 0
            A[n + ins, n:] = self.dy[ins]
            F2[ins] = Ty[ins]
            F = np.concatenate([F1, F2])
            sc = 1 / np.abs(A).max(axis=1)
            dz = sl.solve(A * sc[:, None], -F * sc, check_finite=False)
            z += dz
            rel = np.abs(dz[n:]).max() + np.abs(dz[:n]).max() / max(np.abs(z[:n]).max(), 1)
            hist.append(rel)
            if verbose:
                print(f"   newton {it} {rel:.2e}", flush=True)
            if rel < tol:
                return z, True, hist
            if not np.isfinite(rel) or rel > 1e6:
                break
        return z, False, hist

    def results(self, z):
        n = self.X.size
        p, T = z[:n], z[n:]
        Tx = (self.dx @ T).reshape(self.shape)
        out = {"Nu_cold": float(-self.wy @ Tx[0]), "Nu_warm": float(-self.wy @ Tx[-1])}
        mid = self.nx // 2                                        # xi = 0: the slot
        py, t = (self.dy @ p).reshape(self.shape)[mid], T.reshape(self.shape)[mid]
        out["advected"] = float(self.wy @ (py * (t - 0.5)))
        out["conducted"] = float(-self.wy @ Tx[mid])
        out["exchange"] = float(0.5 * self.wy @ np.abs(py))
        out["psi_max"] = float(np.abs(p).max())
        return out


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--R", type=float, default=5.0, help="outer half-height / D")
    a.add_argument("--Ra", default="0,1,10,30,100,300,1000,3000")
    a.add_argument("--n", default="24,32")
    a.add_argument("-v", action="store_true")
    o = a.parse_args()
    Xi = np.arccosh(2 * o.R)
    print(f"R/D={o.R} Xi={Xi:.6f} conduction pi/(2 Xi)={np.pi/(2*Xi):.10f}")
    for n in map(int, o.n.split(",")):
        S, z = Slot(Xi, nx=n, ny=n), None
        for Ra in map(float, o.Ra.split(",")):
            t = time.time()
            z1, ok, h = S.solve(Ra, z, verbose=o.v)
            print(f"n={n} Ra={Ra:g} ok={ok} it={len(h)} {time.time()-t:.1f}s", json.dumps({k: round(v, 9) for k, v in S.results(z1).items()}), flush=True)
            if not ok:
                break
            z = z1

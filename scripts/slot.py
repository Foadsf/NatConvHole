"""Solve one slot case with a Studio backend and print the heat flow through walls and slot.
usage: slot.py backend key=value ...     backend: elmer or openfoam; keys of slot_convection, also nl=, tol=, keep=1
e.g.   slot.py openfoam D=10[mm] cells=1.5

Needs Elmer Studio with the slot_convection example, installed or in the folder ES_ROOT."""
import json
import os
import sys
import time

if os.environ.get("ES_ROOT"):
    sys.path.insert(0, os.environ["ES_ROOT"])
from elmerstudio.core import builder as B  # noqa: E402
from elmerstudio.core.elmer import find_elmer  # noqa: E402
from elmerstudio.core.examples import slot_convection  # noqa: E402
from elmerstudio.core.geometry import build_geometry  # noqa: E402
from elmerstudio.core.nodes import bind_results  # noqa: E402
from elmerstudio.core.results import Solution  # noqa: E402
from elmerstudio.core.study_runner import StudyRunner  # noqa: E402

OUT = os.environ.get("RUN_OUT", os.path.join(os.path.dirname(os.path.abspath(__file__)), "work"))


def measure(m, sol, geo, i="last"):
    P = m.parameters()
    i = sol.frame_index(i)
    x_out, d = (P["tD"] / 2 + P["WD"]) * P["D"], P["D"]
    warm = geo.select("boundary", xmax=-x_out)
    cold = geo.select("boundary", xmin=x_out)
    slot = [b for b in geo.numbers["boundary"] if abs(geo.bbox_of["boundary"][b][0] + P["tD"] / 2 * d) < 1e-6 * d
            and abs(geo.bbox_of["boundary"][b][3] + P["tD"] / 2 * d) < 1e-6 * d
            and geo.bbox_of["boundary"][b][1] > (P["yD"] - .5) * d - 1e-6 * d
            and geo.bbox_of["boundary"][b][4] < (P["yD"] + .5) * d + 1e-6 * d]
    q = {"Q_warm": -sol.integrate("ht.ntflux", i, "boundary", warm), "Q_cold": sol.integrate("ht.ntflux", i, "boundary", cold)}
    q["Q_slot"] = sol.integrate("rho0*cp0*u*(T-T0)+ht.tfluxx", i, "boundary", slot)
    q["Q_gradient"] = sol.integrate("ht.tfluxx", i, "boundary", warm)
    q["V_slot"] = sol.integrate("abs(u)/2", i, "boundary", slot)
    q["U_max"] = sol.maxmin("spf.U", i)[0]
    q["T_range"] = [sol.maxmin("T", i)[1] - P["T0"], sol.maxmin("T", i)[0] - P["T0"]]
    return {"Ra": P["Ra"], "Q0": P["Q0"], "Nu": 0.5 * (q["Q_warm"] + q["Q_cold"]) / (P["k0"] * P["dT"]), **q}


def solve(backend, name=None, nl=0, tol=None, relax=None, keep=False, log=None, **kw):
    m = slot_convection(**kw)
    st = m.studies()[0]
    st.props["backend"] = backend
    if keep:
        st.props["nonconv"] = "keep"
    step = B.study_steps(st)[0]
    B.ensure_solver_configs(m, st)
    for s in st.child("study.solvers").children:
        if nl:
            s.props["nl_maxit"] = int(nl)
        if tol:
            s.props["nl_tol"] = str(tol)
    if backend == "elmer":
        step.props["coupling"] = int(nl or 200)
        if relax:
            step.props["coupling_relax"] = str(relax)
    wd = os.path.join(OUT, name or f"{backend}_" + "_".join(f"{k}{v}" for k, v in kw.items()).replace("[", "").replace("]", "").replace("/", ""))
    t0 = time.time()
    cb = (lambda k, p: print(k, p, flush=True) if k in ("message", "warning") else None) if log else None
    folders = StudyRunner(m, st, wd, find_elmer() if backend == "elmer" else None, on_event=cb).run()
    geo = build_geometry(m, display=False)
    sol = Solution(folders[-1])
    bind_results(m, sol, geo)
    r = measure(m, sol, geo)
    r.update({"backend": backend, "status": sol.meta["status"], "wall_s": round(time.time() - t0, 1), "folder": folders[-1],
              "nodes": len(sol.topo.nodes), "iterations": (sol.meta.get("foam") or {}).get("iterations"),
              **{k: v for k, v in kw.items()}})
    return r, m, sol, geo


if __name__ == "__main__":
    kw = dict(a.split("=", 1) for a in sys.argv[2:])
    for k in ("cells", "relax"):
        if k in kw:
            kw[k] = float(kw[k])
    if "buoyancy" in kw:
        kw["buoyancy"] = kw["buoyancy"] == "1"
    r, *_ = solve(sys.argv[1], log=True, keep=kw.pop("keep", "0") == "1", **kw)
    print(json.dumps(r, indent=1, default=float))

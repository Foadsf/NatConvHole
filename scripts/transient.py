"""Unsteady flow through the slot with OpenFOAM: heat flows at every output time, in results/transient_<name>.json.
usage: transient.py D_mm cells grading ranks n_out substeps [out_every]     times in free-fall units sqrt(D/(g beta dT))"""
import json
import os
import sys
import time

os.environ.setdefault("ELMERSTUDIO_FOAM_TIMEOUT", "86400")
import numpy as np  # noqa: E402
import slot  # noqa: E402  (sets the path to Elmer Studio)
from elmerstudio.core import builder as B  # noqa: E402

D, cells, grading, ranks, n_out, sub = [float(a) for a in sys.argv[1:7]]
every = float(sys.argv[7]) if len(sys.argv) > 7 else 5.0
name = f"D{D:g}_c{cells:g}_g{grading:g}_dt{every / sub:g}"
name = ("elmer_" if os.environ.get("BACKEND") == "elmer" else "") + name
m = slot.slot_convection(D=f"{D:g}[mm]", cells=cells, grading=grading, study="time")
P = m.parameters()
tff = (P["D"] / (9.80665 * P["beta0"] * P["dT"])) ** 0.5
st = m.studies()[0]
backend = os.environ.get("BACKEND", "openfoam")
st.props.update({"backend": backend, "np": int(ranks), "nonconv": "keep"})
step = B.study_steps(st)[0]
dt = every * tff
step.props.update({"times": f"range(0,{dt!r},{dt * n_out!r})", "substeps": int(sub), "bdf": "2" if backend == "openfoam" else "1"})
B.ensure_solver_configs(m, st)
for s in st.child("study.solvers").children:
    if backend == "openfoam":
        s.props["tol"] = "1e-7"
    else:                                   # direct solves; the steps go on until nothing changes, so few iterations each
        s.props.update({"nl_maxit": 3, "nl_tol": "1e-5"})
t0 = time.time()
folders = slot.StudyRunner(m, st, os.path.join(slot.OUT, "transient_" + name), slot.find_elmer() if backend == "elmer" else None,
                          on_event=lambda k, p: print(k, p, flush=True) if k in ("message", "warning") else None).run()
geo = slot.build_geometry(m, display=False)
sol = slot.Solution(folders[-1])
slot.bind_results(m, sol, geo)
rows = []
for i in range(len(sol.frames)):
    r = slot.measure(m, sol, geo, i)
    r["t"] = sol.meta["times"][i] / tff
    rows.append(r)
out = {"name": name, "tff": tff, "status": sol.meta["status"], "wall_s": time.time() - t0, "nodes": len(sol.topo.nodes), "folder": folders[-1],
       "rows": rows}
results = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(results, exist_ok=True)
json.dump(out, open(os.path.join(results, f"transient_{name}.json"), "w"), default=float)
for lo, hi in ((1 / 3, 2 / 3), (2 / 3, 1)):
    part = rows[int(lo * len(rows)):int(hi * len(rows))]
    print(f"{lo:.2f}-{hi:.2f}", {k: (round(float(np.mean([r[k] for r in part])), 4), round(float(np.std([r[k] for r in part])), 4))
                                 for k in ("Q_warm", "Q_cold", "Q_slot", "Nu", "V_slot")}, flush=True)
print(out["status"], round(out["wall_s"]), "s", out["nodes"], "nodes")

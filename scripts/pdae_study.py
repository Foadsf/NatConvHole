"""pdae-asymp slot against the collocation reference.  usage: pdae_study.py WORKERS CASE...   case = R:Ra:degree"""
import concurrent.futures as cf
import json
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def run(case):
    from pdae_asymp import TaylorConfig, parse_modelica_source, solve
    from spectral_slot import Slot
    import numpy as np
    R, Ra, deg = case.split(":")
    text = open(os.path.join(HERE, "slot_convection.pmo"), encoding="utf-8").read()
    text = text.replace("Real R = 2", f"Real R = {R}").replace("Real Ra = 100", f"Real Ra = {Ra}")
    t = time.time()
    s = solve(parse_modelica_source(text), taylor=TaylorConfig(degree=int(deg), basis={"xi": "chebyshev", "eta": "chebyshev"}, max_seconds=1500))
    out = {"case": case, "status": str(s.status), "est": s.estimated_error, "s": round(time.time() - t, 1)}
    out["conducted"] = -s.integral("at(xi=0): pder(T,xi)")
    out["advected"] = s.integral("at(xi=0): pder(psi,eta)*(T-0.5)")
    out["Nu_warm"] = -s.integral("at(xi=-Xi): pder(T,xi)")
    ref, z = Slot(float(np.arccosh(2 * float(R))), nx=28, ny=28), None
    for r in [x for x in (30, 100, 300, 1000) if x < float(Ra)] + [float(Ra)]:
        z, ok, _h = ref.solve(r, z)
    q = ref.results(z)
    out["ref"] = {k: q[k] for k in ("conducted", "advected", "Nu_warm")} | {"ok": ok}
    return out


if __name__ == "__main__":
    with cf.ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for f in cf.as_completed([ex.submit(run, c) for c in sys.argv[2:]]):
            try:
                print(json.dumps(f.result(), default=float), flush=True)
            except Exception as e:
                print("ERR", repr(e)[:500], flush=True)

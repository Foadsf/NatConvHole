"""Run many slot cases side by side; one line of JSON per finished case in results/<name>.jsonl.  Done cases are skipped.
usage: sweep.py NAME WORKERS CASE...      a case is backend:key=value,key=value   (keys of slot.solve)"""
import concurrent.futures as cf
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
CODE = """
import json, sys
sys.path.insert(0, {here!r})
import slot
kw = json.loads(sys.argv[2])
try:
    r = slot.solve(sys.argv[1], name=sys.argv[3], **kw)[0]
except Exception as e:
    r = dict(backend=sys.argv[1], status="failed", error=str(e)[:600], **kw)
print("RESULT " + json.dumps(r, default=float))
"""


def one_case(case):
    backend, _, rest = case.partition(":")
    kw = {}
    for part in filter(None, rest.split(",")):
        k, v = part.split("=", 1)
        kw[k] = v == "1" if k in ("buoyancy", "keep") else float(v) if k in ("cells", "grading") else int(v) if k == "nl" else v
    folder = case.replace(":", "_").replace(",", "_").replace("=", "").replace("[", "").replace("]", "").replace("*", "x").replace("/", "o")
    p = subprocess.run([sys.executable, "-c", CODE.format(here=HERE), backend, json.dumps(kw), folder], capture_output=True, text=True,
                       encoding="utf-8", errors="replace", env=dict(os.environ, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
    line = next((ln for ln in p.stdout.splitlines() if ln.startswith("RESULT ")), None)
    r = json.loads(line[7:]) if line else {"status": "crashed", "error": (p.stderr or p.stdout)[-600:]}
    r["case"] = case
    return r


if __name__ == "__main__":
    os.makedirs(RES, exist_ok=True)
    path = os.path.join(RES, sys.argv[1] + ".jsonl")
    done = {json.loads(ln)["case"] for ln in open(path, encoding="utf-8") if json.loads(ln)["status"] == "converged"} if os.path.exists(path) else set()
    todo = [c for c in sys.argv[3:] if c not in done]
    with cf.ThreadPoolExecutor(int(sys.argv[2])) as ex, open(path, "a", encoding="utf-8") as f:
        for r in (x.result() for x in cf.as_completed([ex.submit(one_case, c) for c in todo])):
            f.write(json.dumps(r) + "\n")
            f.flush()
            print(r["case"], r["status"], {k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()
                                           if k in ("Ra", "Nu", "Q_warm", "Q_cold", "Q_slot", "Q_gradient", "wall_s", "iterations", "error")}, flush=True)

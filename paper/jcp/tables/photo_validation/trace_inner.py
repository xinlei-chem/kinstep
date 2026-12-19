"""Record first dark and final illuminated surface solves at the discrepant BiVO₄ point."""
import argparse
import csv
import json
import sys
from pathlib import Path
from unittest.mock import patch


def trace(checkout):
    sys.path[:0] = [str(checkout), str(checkout / "paper/jcp/fig5/bivo4_fit")]
    import bivo4_model as b
    import kinstep.solve as solver

    gamma = 1000
    u = float(b.load_calibration()["f1_light"][0,0])
    rows = []
    for model in ("M1eta", "M0"):
        calls = []
        original = solver.steady_state

        def record(*args, **kw):
            res = original(*args, **kw)
            if not isinstance(kw.get("driver"), solver._FrozenTheta):
                calls.append((kw["state"]["qfl_split_eV"],res))
            return res

        with open(b.here(f"fit_{model}_G{gamma}.json")) as f:
            p = json.load(f)["params"]
        with patch.object(solver,"steady_state",record):
            b.light(p,u,12.6,gamma)
        for label, (qfl,r) in (("first_dark",calls[0]),("last_dark",next(c for c in reversed(calls) if c[0]==0)),
                               ("final",calls[-1])):
            outlet = r.rate_net[1] + 3*r.rate_net[2]
            rows.append(dict(model=model,U_V=u,phase=label,qfl_eV=qfl,converged=int(r.converged),
                             precision=r.precision,dps=r.hp.dps if r.hp else 0,
                             theta_OH=r.theta["OH*"],gross_step1=r.rate_fwd[0],net_step1=r.rate_net[0],
                             net_outlet=outlet,rate_difference=r.rate_net[0]-outlet,
                             scaled_residual=r.residual[0],step1_rel_to_outlet=(r.rate_net[0]-outlet)/outlet))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",required=True,type=Path)
    args = parser.parse_args()
    rows = trace(args.repo.resolve())
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],delimiter="\t",lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

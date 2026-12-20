"""Re-evaluate frozen fits in a selected checkout. No refitting or figure writes."""
import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np


def point(key):
    import bivo4_model as b
    model, gamma, dataset, index, u, phi, fits = key
    with (fits / f"fit_{model}_G{gamma}.json").open() as f:
        p = json.load(f)["params"]
    j0, _, v0, _, cap = b.cf_light(p, u, phi, gamma)
    j, _, v, info = b.light(p, u, phi, gamma)
    return dict(model=model, gamma_nm2=gamma, dataset=dataset, index=index, U_V=u, phi_mW_cm2=phi,
                J_ref=j0, J=j, J_rel=(j-j0)/j0, V_ref=v0, V=v, delta_V=v-v0,
                electron_balance=info["electron_balance"], hole_balance=info["hole_balance"],
                converged=int(info["converged"]), warning=int(bool(info.get("warning"))),
                at_cap=int(info["qfl_at_cap"]), ref_at_cap=int(cap))


def write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(root, output, workers, fits=None, ju_only=False):
    sys.path[:0] = [str(root),str(root/"paper/jcp/fig5/bivo4_fit")]
    import bivo4_model as b
    import predict_fig4a as pred
    fits = fits or Path(b.HERE)
    a = pred.load_fig4a()
    phi, observed = a[:,1], a[:,2]
    calibration_u = b.load_calibration()["f1_light"][:,0]
    cases = []
    for model, gamma in pred.RUNS:
        gamma = int(gamma)
        if not ju_only:
            cases.extend((model,gamma,"holdout",i,b.U_PHOTO,x,fits) for i,x in enumerate(phi))
        if gamma == 1000:
            cases.extend((model,gamma,"JU",i,u,12.6,fits) for i,u in enumerate(calibration_u))
    with ProcessPoolExecutor(workers) as pool:
        rows = list(pool.map(point,cases))
    output.mkdir(parents=True,exist_ok=True)
    if ju_only:
        write(output/"JU_solver_check.dat",rows)
        return
    write(output/"bivo4_points.dat",rows)
    criteria = []
    for model,gamma in pred.RUNS:
        group = [r for r in rows if r["model"]==model and r["gamma_nm2"]==gamma and r["dataset"]=="holdout"]
        v = np.array([r["V"] for r in group])
        c = pred.criteria(phi,observed,v)
        criteria.append(dict(model=model,gamma_nm2=int(gamma),**c,
                             warnings=sum(r["warning"] for r in group),
                             caps=sum(r["at_cap"] for r in group),
                             max_abs_delta_V=max(abs(r["delta_V"]) for r in group)))
    write(output/"bivo4_criteria.dat",criteria)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",type=Path,default=Path(__file__).resolve().parents[4])
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--workers",type=int,default=1)
    parser.add_argument("--fit-dir",type=Path)
    parser.add_argument("--ju-only",action="store_true")
    args=parser.parse_args()
    main(args.repo.resolve(),args.output,args.workers,args.fit_dir,args.ju_only)

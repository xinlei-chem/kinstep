"""Compare all Table IV cells and J–U residuals after nine --constant-kr fits."""
import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import bivo4_model as B
import fit_bivo4 as F
import predict_fig4a as prediction


def read_rows(path, delimiter):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def write_rows(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def predict_point(task):
    directory, model, gamma, observation = task
    index, phi, observed, uncertainty = observation
    p = json.loads((directory / f"fit_{model}_G{gamma}.json").read_text())["params"]
    _, _, v, info = B.light(p, B.U_PHOTO, phi, gamma)
    v_ref = B.cf_light(p, B.U_PHOTO, phi, gamma)[2]
    if not np.isfinite(v) or not info["converged"]:
        raise ValueError(f"{model} G{gamma} point {index}: held-out solve failed")
    return dict(model=model, Gamma_nm2=gamma, point=int(index), phi_mW_cm2=phi, observed_V=observed,
                u_obs_V=uncertainty, predicted_V=v, closed_form_V=v_ref,
                at_cap=bool(info["qfl_at_cap"]), warning=bool(info.get("warning")))


def compare_group(directory, model, gamma, points):
    base = Path(B.HERE)
    name = f"fit_{model}_G{gamma}.json"
    old = json.loads((base / name).read_text())
    new = json.loads((directory / name).read_text())
    assert set(new["free"]) == set(old["free"]) - {"w"} and "w" not in new["params"]
    assert new["dof"] == old["dof"] + 1 and new["light_norm"] == old["light_norm"]
    assert new["params"]["eta"] == old["params"]["eta"]
    assert len(new["starts"]) == len(old["starts"]) == 24
    old_table = base.parents[1] / "tables/photo_validation/revised/bivo4_criteria.dat"
    old_c = next(row for row in read_rows(old_table, "\t")
                 if row["model"] == model and int(row["gamma_nm2"]) == gamma)
    p = new["params"]
    group = {"model": model, "Gamma_nm2": gamma}
    phi = np.array([r["phi_mW_cm2"] for r in points])
    obs = np.array([r["observed_V"] for r in points])
    new_c = prediction.criteria(phi, obs, np.array([r["predicted_V"] for r in points]))
    data = B.load_calibration()
    vb, _ = prediction.baseline(phi, data)
    low = phi <= 3.0
    baseline_rms = float(np.sqrt(np.mean((vb[low] - obs[low])**2)))
    assert len(points) == 16 and low.sum() == 8
    table = dict(group)
    for key in ("chi2", "dof", "chi2_red"):
        table[key + "_old"], table[key + "_new"] = old[key], new[key]
    for key in ("slope_ratio", "P1", "rms_all", "P2", "rms_lo", "rms_hi",
                "resid_slope_hi", "resid_slope_ci_lo", "resid_slope_ci_hi", "P3", "verdict"):
        table[key + "_old"], table[key + "_new"] = old_c[key], new_c[key]
    table["baseline_rms_lo_V"] = baseline_rms
    table["same_decisions"] = all(str(new_c[key]) == old_c[key] for key in ("P1", "P2", "P3", "verdict"))
    table["max_kinstep_closed_form_V"] = max(abs(r["predicted_V"] - r["closed_form_V"]) for r in points)
    ju = []
    groups = F.groups(data, new["light_norm"]["ratio"])
    for key in ("f1_light", "f1_dark"):
        values = groups[key]
        def current(parameters, u):
            if key == "f1_light":
                return B.cf_light(parameters, u, 12.6, gamma)[0]
            return B.cf_dark(parameters, u, gamma)[0]
        for u, j, err in values:
            ju.append(dict(**group, series=key, U_V=u, J_exp=j, u_J=err,
                           J_old=current(old["params"], u), J_new=current(p, u)))
        for fit, suffix in ((old, "old"), (new, "new")):
            rms = fit["groups"][key]["rms_abs"]
            residual = np.array([r["J_" + suffix] - r["J_exp"] for r in ju if r["series"] == key])
            np.testing.assert_allclose(np.sqrt(np.mean(residual**2)), rms)
            table[f"{key}_J_rms_{suffix}"] = rms
            table[f"{key}_chi2_per_point_{suffix}"] = fit["groups"][key]["chi2_per_pt"]
    print(f"{model} G{gamma} compared", flush=True)
    return table, points, ju


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Directory containing nine frozen fits without w")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    groups = [(m, g) for m in ("M0", "M1", "M1eta") for g in (30, 100, 1000)]
    observations = prediction.load_fig4a()
    tasks = [(args.directory, m, g, row) for row in observations for m, g in groups]
    with ProcessPoolExecutor(args.workers) as pool:
        points = list(pool.map(predict_point, tasks))
    results = [compare_group(args.directory, m, g, [r for r in points if r["model"] == m and r["Gamma_nm2"] == g])
               for m, g in groups]
    write_rows(args.directory / "table_iv_comparison.dat", [table for table, _, _ in results])
    write_rows(args.directory / "heldout_predictions.dat", [p for _, points, _ in results for p in points])
    write_rows(args.directory / "JU_comparison.dat", [r for _, _, ju in results for r in ju])

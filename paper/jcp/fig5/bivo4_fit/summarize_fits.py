# -*- coding: utf-8 -*-
"""把 fit_*.json 汇总成表：fit_params.csv（参数 ± σ、是否顶到边界）、fit_groups.csv（各组标定残差）、
corr_<模型>_G<Γ>.csv（参数相关矩阵）。σ 已按 χ²/dof 放大。"""
import csv
import json
import numpy as np

from fit_bivo4 import NAMES, LO, HI
from predict_fig4a import RUNS

from bivo4_model import here

with open(here("fit_params.csv"), "w", newline="", encoding="utf-8") as fp, \
        open(here("fit_groups.csv"), "w", newline="", encoding="utf-8") as fg:
    wp, wg = csv.writer(fp), csv.writer(fg)
    wp.writerow(["model", "Gamma_nm2", "eta_fixed", "chi2", "dof", "chi2_red"] +
                sum([[n, "sigma_" + n, "at_bound_" + n] for n in NAMES], []) + ["light_norm_ratio"])
    wg.writerow(["model", "Gamma_nm2", "group", "n", "chi2", "chi2_per_pt", "rms_abs", "mean_resid", "kinstep_vs_cf_max_rel"])
    for m, G in RUNS:
        with open(here("fit_%s_G%g.json" % (m, G))) as fh:
            f = json.load(fh)
        row = [m, G, "%.4f" % f["params"].get("eta", 1.0), "%.6g" % f["chi2"], f["dof"], "%.6g" % f["chi2_red"]]
        for i, n in enumerate(NAMES):
            v = f["params"][n]
            free = n in f["free"]
            hit = free and (abs(v - LO[i]) < 1e-6 or abs(v - HI[i]) < 1e-6)
            row += ["%.6g" % v, ("%.3g" % f["sigma_scaled"][n]) if free else "fixed", "yes" if hit else ""]
        wp.writerow(row + ["%.4f" % f["light_norm"]["ratio"]])
        for k, v in f["groups"].items():
            wg.writerow([m, G, k, v["n"], "%.6g" % v["chi2"], "%.4g" % v["chi2_per_pt"], "%.4g" % v["rms_abs"],
                         "%.4g" % v["mean_resid"], "%.1e" % f["kinstep_vs_closed_form_max_rel"][k]])
        with open(here("corr_%s_G%g.csv" % (m, G)), "w", newline="", encoding="utf-8") as fc:
            wc = csv.writer(fc)
            wc.writerow([""] + f["free"])
            for n, r in zip(f["free"], np.array(f["corr"])):
                wc.writerow([n] + ["%.3f" % x for x in r])
print("ok")

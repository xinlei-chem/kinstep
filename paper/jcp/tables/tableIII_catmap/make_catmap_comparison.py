# -*- coding: utf-8 -*-
r"""正文 IV D 与 TABLE III 的 CatMAP 一行：CO 氧化，225 个描述符工况。

做法（KinSTEP 不 import CatMAP，仓库也不分发 CatMAP）：CatMAP（GPLv3，SUNCAT）在隔离环境里跑
它自己的 CO 氧化教程 2 输入（resolution 15、T = 500 K、Ndigits = 1000），导出每个工况的速率常数
kf/kr、覆盖度和三步净速率，存为本目录的 catmap_co_oxidation.json（34 位有效数字）。
KinSTEP 用 mode="given" 读同一组 kf/kr 求稳态，再与 CatMAP 的结果比较。

分别登记同解、不同解与 KinSTEP 未收敛的工况。TABLE III 的速率中位数取同解且
CatMAP 自身三步速率满足质量平衡（r1 = r3、2 r2 = r3，相对残差 < 1e-10）的工况。

产出（写在本目录）：
  catmap_comparison.log   比较结果
  catmap_conditions.csv   描述符、初猜、收敛分类及表 III / 图 2(c) 用到的逐点偏差

    python paper/jcp/tables/tableIII_catmap/make_catmap_comparison.py     # 约 1 分钟

Vacancy-initialization control (Sec. IV D): in a separate copy of the checkout,
apply `git apply --unidiff-zero paper/jcp/tables/tableIII_catmap/vacancy_seed_control.patch`
and rerun this script. Match CSV rows by their two descriptors. The patch supplies the
third exported coverage only as the initial vacancy; Table III uses the unpatched run.
"""
import csv
import json
import os
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import _common                                         # noqa: E402,F401

import numpy as np                                     # noqa: E402

from kinstep import mech as M                          # noqa: E402
from kinstep.rates import Energetics                   # noqa: E402
from kinstep.solve import steady_state                 # noqa: E402

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
SAME_BRANCH = 1e-6        # 覆盖度差超过它的工况落在另一个解支上，不参与速率比较
BALANCE = 1e-10           # CatMAP 自身质量平衡残差的门槛
LOG = []


def say(msg):
    print(msg, flush=True)
    LOG.append(msg)


def main():
    with open(os.path.join(HERE, "catmap_co_oxidation.json"), encoding="utf-8") as fh:
        d = json.load(fh)
    P = d["meta"]["pressures"]
    mech = M.from_text("CO + * <-> CO*\nO2 + 2* <-> 2O*\nCO* + O* <-> CO2 + 2*\n")
    pg = {"CO": P["CO_g"], "O2": P["O2_g"], "CO2": P["CO2_g"]}
    per = {0: [], 1: [], 2: []}
    fluxK, fluxC, dcov = [], [], []
    conditions = []
    n_raise, n_unconv, n_other_branch = 0, 0, 0
    for p in d["points"]:
        kf = [float(x) for x in p["kf"]]
        kr = [float(x) for x in p["kr"]]
        cm = [float(x) for x in p["coverages"]][:2]
        row = dict(descriptor_1=p["descriptor"][0], descriptor_2=p["descriptor"][1],
                   seed_CO=cm[0], seed_O=cm[1], vacancy_CatMAP=p["coverages"][2],
                   classification="", coverage_abs_max="", catmap_balance="",
                   rate1_rel="", rate2_rel="", rate3_rel="")
        conditions.append(row)
        en = Energetics(mech, {j + 1: dict(mode="given", kf0=kf[j], kr0=kr[j]) for j in range(3)})
        try:
            r = steady_state(mech, en, state=dict(T_K=500.0), p_gas=pg, theta_guess={"CO*": cm[0], "O*": cm[1]},
                             ladder=("newton",), tol=1e-14, precision="auto", dps=80, strict_energy=False)
        except Exception:                              # noqa: BLE001
            row["classification"] = "solver_exception"
            n_raise += 1
            continue
        if not r.converged:
            row["classification"] = "not_converged"
            n_unconv += 1
            continue
        dc = max(abs(r.theta[s] - c) for s, c in zip(("CO*", "O*"), cm))
        row["coverage_abs_max"] = dc
        if dc > SAME_BRANCH:
            row["classification"] = "different_solution"
            n_other_branch += 1
            continue
        row["classification"] = "same_solution"
        dcov.append(dc)
        ref = [float(x) for x in p["rates"]]
        got = np.asarray(r.rate_net, float)
        for j in range(3):
            per[j].append(abs(got[j] / ref[j] - 1) if abs(ref[j]) > 1e-300 else np.nan)
            row[f"rate{j + 1}_rel"] = per[j][-1]
        sK = max(abs(got)) or 1.0
        sC = max(abs(np.array(ref))) or 1.0
        fluxK.append(max(abs(got[0] - got[2]), abs(2 * got[1] - got[2])) / sK)
        fluxC.append(max(abs(ref[0] - ref[2]), abs(2 * ref[1] - ref[2])) / sC)
        row["catmap_balance"] = fluxC[-1]
    with open(os.path.join(HERE, "catmap_conditions.csv"), "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=conditions[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(conditions)
    n = len(dcov)
    say("conditions: %d; same steady state as CatMAP: %d (other branch %d, not converged %d, raised %d)"
        % (len(d["points"]), n, n_other_branch, n_unconv, n_raise))
    say("coverage absolute difference: median %.3e  max %.3e" % (np.median(dcov), max(dcov)))
    fc = np.array(fluxC)
    good = fc < BALANCE
    say("conditions where CatMAP's own mass balance holds to %.0e: %d / %d" % (BALANCE, int(good.sum()), n))
    for j in range(3):
        g = np.array(per[j])[good]
        say("  step %d net rate, relative deviation at these conditions: median %.3e  max %.3e"
            % (j + 1, np.nanmedian(g), np.nanmax(g)))
    for j, name in enumerate(("step 1 CO adsorption (quasi-equilibrated)", "step 2 O2 dissociative adsorption",
                              "step 3 CO* + O* -> CO2")):
        a = np.array(per[j])
        say("  %-42s all %d conditions: median %.3e  90th percentile %.3e  below 1e-6 at %d"
            % (name, n, np.nanmedian(a), np.nanpercentile(a, 90), int((a < 1e-6).sum())))
    say("mass-balance residual relative to the largest step rate:")
    say("  KinSTEP median %.3e  max %.3e" % (np.median(fluxK), max(fluxK)))
    say("  CatMAP  median %.3e  max %.3e" % (np.median(fluxC), max(fluxC)))
    with open(os.path.join(HERE, "catmap_comparison.log"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()

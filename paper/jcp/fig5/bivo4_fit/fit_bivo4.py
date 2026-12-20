# -*- coding: utf-8 -*-
"""标定：只用标定集（S4、Fig. 1 暗/光、Fig. 2 暗态 PIA），不读 Fig. 4a。

用法：python fit_bivo4.py M1 100      （模型 M1/M0，Γ nm^-2）
输出：fit_<模型>_G<Γ>.json —— 参数、协方差、相关矩阵、各组残差、归一化比值。

拟合用同一机理的闭式稳态（bivo4_model.cf_*），最优点再由 KinSTEP 逐点重算核对（verify 字段）。
加权最小二乘，权重 1/u²，u 取数字化表的 u 列（判据文档“拟合方法”）。多起点，取 χ² 最小者。
"""
import argparse
import json
from pathlib import Path
import time
import numpy as np
from scipy.optimize import least_squares

import bivo4_model as B

NAMES = ["dG1", "g_over_Gamma", "lk1", "lk3", "lkr", "w"]
LO = np.array([1.0, 0.0, -8.0, -8.0, -40.0, 0.02])
HI = np.array([3.0, 0.6, 8.0, 14.0, 5.0, 5.0])


def light_norm(d):
    """光态 J–U 只拟形状：按 S4 在 1.7 V、12.6 mW cm^-2 的电流归一。返回比值 s = J_S4 / J_Fig1。"""
    s4 = d["s4_j"]
    ph = np.unique(s4[:, 0])
    jm = np.array([s4[s4[:, 0] == v, 1].mean() for v in ph])
    j_s4 = float(np.interp(12.6, ph, jm))
    fl = d["f1_light"]
    j_f1 = float(np.interp(B.U_PHOTO, fl[:, 0], fl[:, 1]))
    return j_s4 / j_f1, j_s4, j_f1


def apce_plateau(d, phi_min=0.7):
    """修订模型 M1η 的 η：S4 在 φ ≥ 0.7 mW cm^-2 各点 APCE（J 除以入射光子流）的平均值。
    依据是标定阶段 S4 光电流的失配（预注册 M1 的 χ²/点 4930），与 Fig. 4a 无关。"""
    s4 = d["s4_j"]
    sel = s4[s4[:, 0] >= phi_min]
    apce = sel[:, 1] * 10.0 / B.Q_E / (sel[:, 0] * B.PHOTON_PER_MW_CM2)
    return float(apce.mean()), float(apce.min()), float(apce.max()), int(len(apce))


def groups(d, s):
    fl = d["f1_light"].copy()
    fl[:, 1:] *= s
    return {"s4_j": d["s4_j"], "s4_pia": d["s4_pia"], "f1_dark": d["f1_dark"], "f1_light": fl, "f2_pia": d["f2_pia"]}


def model_values(p, g, Gam, solver="cf"):
    """各组的模型值（与 g 中数据逐点对应）。solver='cf' 闭式，'ks' KinSTEP。"""
    out = {}
    if solver == "cf":
        lt = lambda U, phi: B.cf_light(p, U, phi, Gam)[:3]
        dk = lambda U: B.cf_dark(p, U, Gam)[:2]
    else:
        lt = lambda U, phi: B.light(p, U, phi, Gam)[:3]
        dk = lambda U: B.dark(p, U, Gam)[:2]
    phis = np.unique(np.r_[g["s4_j"][:, 0], g["s4_pia"][:, 0]])
    L = {v: lt(B.U_PHOTO, v) for v in phis}
    out["s4_j"] = np.array([L[v][0] for v in g["s4_j"][:, 0]])
    out["s4_pia"] = np.array([L[v][1] for v in g["s4_pia"][:, 0]])
    out["f1_light"] = np.array([lt(U, 12.6)[0] for U in g["f1_light"][:, 0]])
    out["f1_dark"] = np.array([dk(U)[0] for U in g["f1_dark"][:, 0]])
    out["f2_pia"] = np.array([dk(U)[1] for U in g["f2_pia"][:, 0]])
    return out


def resid(p, g, Gam):
    mv = model_values(p, g, Gam)
    return np.concatenate([(mv[k] - g[k][:, 1]) / g[k][:, 2] for k in g])


def main(model, Gam, n_start=24, seed=1, *, constant_kr=False, output_dir=None):
    d = B.load_calibration()
    s, j_s4, j_f1 = light_norm(d)
    g = groups(d, s)
    free = [n for n in NAMES if not (model == "M0" and n == "g_over_Gamma")]
    if constant_kr:
        free.remove("w")
    eta = apce_plateau(d)[0] if model == "M1eta" else 1.0
    idx = [NAMES.index(n) for n in free]

    def unpack(v):
        p = {"g_over_Gamma": 0.0}
        for n, x in zip(free, v):
            p[n] = float(x)
        p["eta"] = eta
        return p

    def fun(v):
        try:
            return resid(unpack(v), g, Gam)
        except (ValueError, FloatingPointError, OverflowError):
            return np.full(sum(len(g[k]) for k in g), 1e6)

    rng = np.random.default_rng(seed)
    # 起点：判据文档里的 g/Γ 估计 + 量纲估算附近随机撒点
    base = np.array([1.95 + B.KT * np.log(Gam / 100.0), 0.125, 0.5, 3.0 + 2 * np.log10(Gam / 100.0),
                     -15.0 - np.log10(Gam / 100.0), 0.3])
    span = np.array([0.15, 0.05, 1.5, 2.0, 3.0, 0.2])
    best, runs = None, []
    t0 = time.time()
    for k in range(n_start):
        x0 = base + (0 if k == 0 else 1) * span * rng.uniform(-1, 1, 6)
        x0 = np.clip(x0, LO + 1e-6, HI - 1e-6)[idx]
        try:
            r = least_squares(fun, x0, bounds=(LO[idx], HI[idx]), x_scale="jac", xtol=1e-12, ftol=1e-12,
                              gtol=1e-12, max_nfev=400)
        except Exception as e:  # 起点落在解不出的区域：记下，换下一个
            runs.append({"start": k, "error": str(e)})
            continue
        chi2 = float(np.sum(r.fun ** 2))
        runs.append({"start": k, "chi2": chi2, "x": r.x.tolist(), "status": int(r.status), "nfev": int(r.nfev)})
        print("  起点 %2d  χ² = %.6g  status %d  nfev %d  (%.0f s)" % (k, chi2, r.status, r.nfev, time.time() - t0),
              flush=True)
        if best is None or chi2 < best[0]:
            best = (chi2, r)
    chi2, r = best
    p = unpack(r.x)
    n_dat, n_par = len(r.fun), len(free)
    Jm = r.jac
    cov = np.linalg.pinv(Jm.T @ Jm)
    red = chi2 / (n_dat - n_par)
    sig = np.sqrt(np.diag(cov) * red)
    corr = cov / np.sqrt(np.outer(np.diag(cov), np.diag(cov)))
    mv = model_values(p, g, Gam)
    grp = {}
    for k in g:
        z = (mv[k] - g[k][:, 1]) / g[k][:, 2]
        grp[k] = {"n": int(len(z)), "chi2": float(np.sum(z ** 2)), "chi2_per_pt": float(np.mean(z ** 2)),
                  "rms_abs": float(np.sqrt(np.mean((mv[k] - g[k][:, 1]) ** 2))),
                  "mean_resid": float(np.mean(mv[k] - g[k][:, 1]))}
    # KinSTEP 逐点核对（每组取几个点）
    ver = {}
    sub = {k: g[k][np.linspace(0, len(g[k]) - 1, min(4, len(g[k]))).astype(int)] for k in g}
    mks = model_values(p, sub, Gam, solver="ks")
    mcf = model_values(p, sub, Gam, solver="cf")
    for k in sub:
        ver[k] = float(np.max(np.abs(mks[k] / mcf[k] - 1.0)))
    out = {"model": model, "Gamma_nm2": Gam, "free": free, "params": p,
           "sigma_scaled": dict(zip(free, sig.tolist())), "chi2": chi2, "dof": n_dat - n_par,
           "chi2_red": red, "corr": corr.tolist(), "groups": grp,
           "light_norm": {"ratio": s, "J_S4_12.6": j_s4, "J_Fig1_1.7": j_f1},
           "kinstep_vs_closed_form_max_rel": ver, "starts": runs}
    directory = Path(output_dir) if output_dir is not None else Path(B.HERE)
    if output_dir is None and constant_kr:
        directory /= "constant_kr"
    directory.mkdir(parents=True, exist_ok=True)
    fn = directory / ("fit_%s_G%g.json" % (model, Gam))
    with open(fn, "w") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print("写入 %s  χ²/dof = %.4g  核对 %s" % (fn, red, ver))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=("M0", "M1", "M1eta"))
    parser.add_argument("Gamma", type=float)
    parser.add_argument("--constant-kr", action="store_true", help="Fit a potential-independent recombination rate, omitting w")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    main(args.model, args.Gamma, constant_kr=args.constant_kr, output_dir=args.output_dir)

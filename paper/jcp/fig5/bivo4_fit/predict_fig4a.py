# -*- coding: utf-8 -*-
"""留出预测：读冻结的标定参数（fit_*.json），用 KinSTEP 预测 Fig. 4a 的 V_photo(φ)，按判据算 P1/P2/P3。

判据（BiVO4_模型与判据.md「留出判据」）：
  P1 预测与实测对 log10φ 的回归斜率，预测斜率在实测 ±15% 内
  P2 16 点 RMS(V_pred − V_obs) ≤ 0.10 V
  P3 后 8 点（φ > 3 mW cm^-2）RMS ≤ 0.10 V，且残差对 log10φ 的回归斜率 95% 区间含 0
  基线 前 8 点：S4 的 J(φ) 反查 Fig. 1 暗态 J–U 得 U，V_base = U − 1.7 V
输出：fig4a_predictions.csv、fig4a_criteria.csv、calib_residuals_<模型>_G<Γ>.csv、图。
"""
import csv
import json
import numpy as np
from scipy import stats

import bivo4_model as B
import fit_bivo4 as F

RUNS = [("M1", 100.0), ("M1", 30.0), ("M1", 1000.0), ("M0", 100.0), ("M0", 30.0), ("M0", 1000.0),
        ("M1eta", 100.0), ("M1eta", 30.0), ("M1eta", 1000.0)]   # M1η：事后修订，留出已打开


def load_fig4a():
    rows = B._rows("li2024_Fig4a_Vphoto_vs_LED.csv")
    a = np.array([[float(r[0]), float(r[1]), float(r[3]), float(r[4])] for r in rows])
    return a[np.argsort(a[:, 1], kind="stable")]


def baseline(phi, d):
    s4 = d["s4_j"]
    ph = np.unique(s4[:, 0])
    jm = np.array([s4[s4[:, 0] == v, 1].mean() for v in ph])
    J = np.interp(phi, np.r_[0.0, ph], np.r_[0.0, jm])          # φ → 0 时 J → 0
    dk = B._rows("li2024_Fig1_JU_dark_light.csv")
    dk = np.array([[float(r[1]), float(r[2])] for r in dk if r[0] == "dark"])
    Jmono = np.maximum.accumulate(dk[:, 1])                    # 暗态曲线取单调包络再反查
    keep = np.r_[True, np.diff(Jmono) > 0]
    U = np.interp(J, Jmono[keep], dk[keep, 0])
    return U - B.U_PHOTO, J


def slope_ci(x, y):
    r = stats.linregress(x, y)
    t = stats.t.ppf(0.975, len(x) - 2)
    return r.slope, r.slope - t * r.stderr, r.slope + t * r.stderr


def criteria(phi, vo, vp):
    lx = np.log10(phi)
    so, sp = stats.linregress(lx, vo).slope, stats.linregress(lx, vp).slope
    rms = float(np.sqrt(np.mean((vp - vo) ** 2)))
    hi = phi > 3.0
    rms_hi = float(np.sqrt(np.mean((vp[hi] - vo[hi]) ** 2)))
    s_res, lo_ci, hi_ci = slope_ci(lx[hi], vp[hi] - vo[hi])
    P1 = abs(sp / so - 1.0) <= 0.15
    P2 = rms <= 0.10
    P3 = rms_hi <= 0.10 and lo_ci <= 0.0 <= hi_ci
    verdict = "通过" if (P1 and P2 and P3) else ("只在有暗态数据可依的段成立" if (P1 and P2) else "不通过")
    return dict(slope_obs=so, slope_pred=sp, slope_ratio=sp / so, P1=P1, rms_all=rms, P2=P2, rms_hi=rms_hi,
                resid_slope_hi=s_res, resid_slope_ci_lo=lo_ci, resid_slope_ci_hi=hi_ci, P3=P3,
                rms_lo=float(np.sqrt(np.mean((vp[~hi] - vo[~hi]) ** 2))), verdict=verdict)


def main():
    d = B.load_calibration()
    a = load_fig4a()
    phi, vo = a[:, 1], a[:, 2]
    vb, Jb = baseline(phi, d)
    lo = phi <= 3.0
    pred, crit = {}, []
    for m, G in RUNS:
        with open(B.here("fit_%s_G%g.json" % (m, G))) as fh:
            fit = json.load(fh)
        p = fit["params"]
        vp, cap, warn, vcf = [], [], [], []
        for v in phi:
            J, P, V, info = B.light(p, B.U_PHOTO, v, G)
            vp.append(V)
            cap.append(bool(info.get("qfl_at_cap")))
            warn.append(bool(info.get("warning")))
            vcf.append(B.cf_light(p, B.U_PHOTO, v, G)[2])
        vp = np.array(vp)
        pred[(m, G)] = vp
        c = criteria(phi, vo, vp)
        c.update(model=m, Gamma_nm2=G, chi2_red_calib=fit["chi2_red"], any_cap=any(cap), n_warn=sum(warn),
                 max_dV_kinstep_vs_cf=float(np.max(np.abs(vp - np.array(vcf)))))
        crit.append(c)
        # 各组标定残差逐点
        s = fit["light_norm"]["ratio"]
        g = F.groups(d, s)
        mv = F.model_values(p, g, G, solver="cf")
        with open(B.here("calib_residuals_%s_G%g.csv" % (m, G)), "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["group", "x", "y_obs", "u", "y_model", "resid", "resid_over_u"])
            w.writerow(["-", "U V_RHE 或 φ mW cm-2", "J mA cm-2 或 PIA mΔOD", "同 y", "同 y", "同 y", "-"])
            for k in g:
                for row, ym in zip(g[k], mv[k]):
                    w.writerow([k, row[0], row[1], row[2], "%.6g" % ym, "%.6g" % (ym - row[1]),
                                "%.4g" % ((ym - row[1]) / row[2])])
    rms_base_lo = float(np.sqrt(np.mean((vb[lo] - vo[lo]) ** 2)))
    with open(B.here("fig4a_predictions.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["point", "phi", "V_obs", "u_V_obs", "V_baseline_darkJU", "J_S4_interp"] +
                   ["V_%s_G%g" % k for k in RUNS])
        w.writerow(["-", "mW cm-2", "V", "V", "V（只对 φ ≤ 3 有意义）", "mA cm-2"] + ["V"] * len(RUNS))
        for i in range(len(phi)):
            w.writerow([int(a[i, 0]), phi[i], vo[i], a[i, 3], "%.4f" % vb[i], "%.4f" % Jb[i]] +
                       ["%.4f" % pred[k][i] for k in RUNS])
    keys = ["model", "Gamma_nm2", "chi2_red_calib", "slope_obs", "slope_pred", "slope_ratio", "P1", "rms_all", "P2",
            "rms_lo", "rms_hi", "resid_slope_hi", "resid_slope_ci_lo", "resid_slope_ci_hi", "P3", "verdict", "any_cap", "n_warn",
            "max_dV_kinstep_vs_cf"]
    with open(B.here("fig4a_criteria.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(keys + ["rms_baseline_lo"])
        for c in crit:
            w.writerow([("%.4g" % c[k]) if isinstance(c[k], float) else c[k] for k in keys] + ["%.4g" % rms_base_lo])
    for c in crit:
        print("%s Γ=%-5g 斜率 实测 %.4f 预测 %.4f (比 %.3f) P1=%s | RMS 全 %.4f P2=%s | 前8 %.4f 后8 %.4f "
              "残差斜率 %.4f [%.4f, %.4f] P3=%s | %s  碰上限=%s 告警=%d 与闭式差 %.1e"
              % (c["model"], c["Gamma_nm2"], c["slope_obs"], c["slope_pred"], c["slope_ratio"], c["P1"], c["rms_all"],
                 c["P2"], c["rms_lo"], c["rms_hi"], c["resid_slope_hi"], c["resid_slope_ci_lo"],
                 c["resid_slope_ci_hi"], c["P3"], c["verdict"], c["any_cap"], c["n_warn"], c["max_dV_kinstep_vs_cf"]))
    print("基线（前 8 点，反查暗态 J–U）RMS %.4f V" % rms_base_lo)
    plot(phi, vo, a[:, 3], vb, lo, pred, d)


def plot(phi, vo, uo, vb, lo, pred, d, *, directory=None):
    from pathlib import Path
    directory = Path(directory or B.HERE)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "Noto Sans CJK HK", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.errorbar(phi, vo, yerr=uo, fmt="o", color="k", label="Fig. 4a 实测（留出）")
    ax.plot(phi[lo], vb[lo], "s", mfc="none", color="gray", label="基线：反查暗态 J–U")
    sty = {("M1", 100.0): ("-", "C0"), ("M1", 30.0): ("--", "C0"), ("M1", 1000.0): (":", "C0"),
           ("M0", 100.0): ("-", "C3"), ("M0", 30.0): ("--", "C3"), ("M0", 1000.0): (":", "C3"),
           ("M1eta", 100.0): ("-", "C2"), ("M1eta", 30.0): ("--", "C2"), ("M1eta", 1000.0): (":", "C2")}
    for k, v in pred.items():
        ls, col = sty[k]
        name = {"M1": "M1（预注册）", "M0": "M0（预注册）", "M1eta": "M1η（事后修订）"}[k[0]]
        ax.plot(phi, v, ls, color=col, label="%s  Γ = %g nm$^{-2}$" % (name, k[1]))
    ax.axvline(3.0, color="0.8", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("φ (mW cm$^{-2}$, 365 nm)")
    ax.set_ylabel("V_photo (V)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(directory / ("fig_fig4a_prediction.%s" % ext), dpi=200)
    # 标定各组（Γ = 100）
    fig, axs = plt.subplots(2, 3, figsize=(12, 7))
    with (directory / "fit_M1_G100.json").open() as fh:
        s = json.load(fh)["light_norm"]["ratio"]
    g = F.groups(d, s)
    titles = {"s4_j": ("S4 光电流 @1.7 V", "φ (mW cm$^{-2}$)", "J (mA cm$^{-2}$)"),
              "s4_pia": ("S4 PIA @1.7 V", "φ (mW cm$^{-2}$)", "PIA (mΔOD)"),
              "f1_dark": ("Fig. 1 暗态 J–U（J > 3u）", "U (V_RHE)", "J (mA cm$^{-2}$)"),
              "f1_light": ("Fig. 1 光态 J–U ×%.3f（按 S4 归一）" % s, "U (V_RHE)", "J (mA cm$^{-2}$)"),
              "f2_pia": ("Fig. 2 暗态 PIA(U)", "U (V_RHE)", "PIA (mΔOD)")}
    for ax, k in zip(axs.flat, g):
        ax.errorbar(g[k][:, 0], g[k][:, 1], yerr=g[k][:, 2], fmt="o", ms=3, color="k")
        for m, col in (("M1", "C0"), ("M0", "C3"), ("M1eta", "C2")):
            with (directory / ("fit_%s_G100.json" % m)).open() as fh:
                p = json.load(fh)["params"]
            xs = np.linspace(g[k][:, 0].min(), g[k][:, 0].max(), 60)
            f = {"s4_j": lambda x: B.cf_light(p, B.U_PHOTO, x, 100.0)[0],
                 "s4_pia": lambda x: B.cf_light(p, B.U_PHOTO, x, 100.0)[1],
                 "f1_light": lambda x: B.cf_light(p, x, 12.6, 100.0)[0],
                 "f1_dark": lambda x: B.cf_dark(p, x, 100.0)[0],
                 "f2_pia": lambda x: B.cf_dark(p, x, 100.0)[1]}[k]
            ax.plot(xs, [f(x) for x in xs], color=col, label=m)
        t, xl, yl = titles[k]
        ax.set_title(t, fontsize=9)
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
        ax.legend(fontsize=7)
    axs.flat[-1].axis("off")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(directory / ("fig_calibration_G100.%s" % ext), dpi=200)


def replot():
    """只重画图：预测值从 fig4a_predictions.csv 读回，不重算。"""
    d = B.load_calibration()
    a = load_fig4a()
    with open(B.here("fig4a_predictions.csv"), encoding="utf-8") as fh:
        allrows = list(csv.reader(fh))
    col, rows = allrows[0], allrows[2:]
    arr = np.array([[float(x) for x in r] for r in rows])
    order = np.argsort(arr[:, 1], kind="stable")
    arr = arr[order]
    pred = {k: arr[:, col.index("V_%s_G%g" % k)] for k in RUNS}
    phi = a[:, 1]
    plot(phi, a[:, 2], a[:, 3], arr[:, col.index("V_baseline_darkJU")], phi <= 3.0, pred, d)


if __name__ == "__main__":
    import sys
    replot() if "--plot-only" in sys.argv else main()

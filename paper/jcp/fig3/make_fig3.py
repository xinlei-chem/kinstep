# -*- coding: utf-8 -*-
r"""FIG. 3：(a) 析氢的 Tafel 斜率；(b) 光催化速率对光通量的局部级数与内量子效率；
(c) 合成氨各步的速率控制度沿描述符的变化。

产出（写在本目录）：
  fig3a_her_tafel.dat        U_RHE_V  j_A_per_m2  tafel_mV_per_dec  theta_H （pH 0，41 点）
  fig3b_photo_intensity.dat  photon_flux  rate  IQE  local_order             （20 点）
  fig3c_drc.dat              E_N  X_B1 … X_B5  sum                           （通过求和规则筛选的点）

    python paper/jcp/fig3/make_fig3.py            # 三个面板，约 1 分钟
    python paper/jcp/fig3/make_fig3.py a          # 只算一个面板
"""
import os
import sys
import time
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from _common import (A_PRE_CATKINAS, HER_DG, HER_GA, HER_GAMMA, HER_P_H2, HER_T, HER_TEXT,   # noqa: E402
                     NH3_P, NH3_TEXT, t_eq, u_she)

import numpy as np                                                # noqa: E402

import kinstep.drivers                                            # noqa: E402,F401
from kinstep import mech as M                                     # noqa: E402
from kinstep.analyze import drc, energetics_from_arrays, tafel_slope   # noqa: E402
from kinstep.driver import DriverStack, make_driver               # noqa: E402
from kinstep.drivers.photo import photo_steady                    # noqa: E402
from kinstep.solve import steady_state                            # noqa: E402

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))


def panel_a():
    """析氢（Volmer、Heyrovsky、Tafel 三步可逆，能量见 _common.py），pH 0，电位扫描 −0.30…0 V vs RHE。
    pH 0 时 RHE 与 SHE 重合；0 V 是平衡电位，电流为零，那一点的斜率没有意义。"""
    m = M.from_text(HER_TEXT)
    en = energetics_from_arrays(m, np.array(HER_GA), np.array(HER_DG))
    el = DriverStack([make_driver("electro", U_ref="SHE", gamma_site=HER_GAMMA)])
    US = np.linspace(-0.30, 0.0, 41)
    jj, th, g = [], [], None
    for U in US:                                       # 沿电位续算
        r = steady_state(m, en, state=dict(T_K=HER_T, U_elec=float(u_she(U, 0.0))), driver=el,
                         p_gas={"H2": HER_P_H2}, c_liq={"H+": 1.0}, theta_guess=g,
                         ladder=("newton",) if g else ("ode", "newton"),
                         tol=1e-12, precision="auto", strict_energy=False)
        jj.append(r.obs["j_curr"])
        th.append(r.theta["H*"])
        g = dict(r.theta)
    jj = np.array(jj)
    ts = tafel_slope(US, jj) * 1000
    np.savetxt(os.path.join(HERE, "fig3a_her_tafel.dat"), np.column_stack([US, jj, ts, th]),
               header="U_RHE_V  j_A_per_m2  tafel_mV_per_dec  theta_H  (pH 0)")
    print("  (a) Tafel slope at the cathodic end: median %.1f mV/dec over the first 10 points; "
          "at %.3f V vs RHE %.1f mV/dec; j at 0 V vs RHE %.1e A m^-2"
          % (np.median(np.abs(ts[:10])), US[-3], abs(ts[-3]), jj[-1]))


def panel_b():
    """颗粒光催化剂分解水（载流子自洽），光通量扫 10^13…10^26 m^-2 s^-1。"""
    m = M.from_text("""
H2O(l) + 2* <-> OH* + H*
OH* -> OH(l) + *            {nu_hole_vb: 1}
2H* -> H2 + 2*              {nu_elec_cb: 2}
""")
    en = energetics_from_arrays(m, np.array([0.20, 1.35, 0.50]), np.array([-0.30, 0.25, -0.35]))
    flux = np.logspace(13, 26, 20)
    rate, iqe = [], []
    for F in flux:
        st = dict(T_K=300.0, photon_flux=F, absorptance=0.5, gamma_site_photo=1.5e19,
                  photon_energy_eV=3.2, qfl_frac_n=0.5, recomb_rate_const=1.0e-17,
                  photo_carrier_mode="steady_carrier")
        r, x, info = photo_steady(m, en, st, p_gas={"H2": 1e-6}, c_liq={"H2O": 1.0, "OH": 1e-9}, tol=1e-9)
        if not info["converged"]:
            raise RuntimeError("photo_steady 未收敛：flux = %.3e" % F)
        rate.append(abs(r.rate_net[1]))
        iqe.append(info["IQE"])                        # 分母是被吸收的光子
    rate, iqe = np.array(rate), np.array(iqe)
    sl = np.gradient(np.log10(rate), np.log10(flux))
    np.savetxt(os.path.join(HERE, "fig3b_photo_intensity.dat"), np.column_stack([flux, rate, iqe, sl]),
               header="photon_flux_m-2_s-1  rate_s-1_site-1  IQE  local_order")
    i = np.searchsorted(-sl, -0.75)                    # 级数单调下降，找穿过 0.75 的位置（对数内插）
    lf = np.interp(0.75, [sl[i], sl[i - 1]], np.log10(flux[[i, i - 1]]))
    print("  (b) order %.4f (low flux) -> %.4f (high flux); passes 0.75 at %.3e m^-2 s^-1"
          % (sl[:3].mean(), sl[-3:].mean(), 10 ** lf))


def panel_c():
    """合成氨（CATKINAS 例题的能量），沿描述符的五步速率控制度。"""
    import refdata
    d, _ = refdata.catkinas_vars("curve")
    Ean, G0n = np.asarray(d["Ean"]), np.asarray(d["G0n"])
    E1 = np.arange(-2.0, 2.0001, 0.01)
    T_EQ = t_eq()
    m = M.from_text(NH3_TEXT)
    # 沿描述符续算；DRC 需要一个已收敛的基态。只取中段（控速步在这里切换），关掉 Richardson：
    # 图上不需要 1e-12 的精度，求和规则仍到 ~1e-9。
    sel = np.arange(60, 311, 12)
    XB, SB = np.full((len(sel), 5), np.nan), np.full(len(sel), np.nan)
    guess = None
    for k, i in enumerate(sel):
        en = energetics_from_arrays(m, Ean[i], G0n[i], A_pre=A_PRE_CATKINAS)
        base = None
        for lad, gg in ((("newton",), guess), (("ode", "newton"), None)):
            if lad == ("newton",) and gg is None:
                continue
            b = steady_state(m, en, state=dict(T_K=T_EQ), p_gas=NH3_P, theta_guess=gg, ladder=lad, tol=1e-12,
                             precision="double", strict_energy=False, ode_stages=2, ode_budget_s=2.0)
            if b.converged:
                base = b
                break
        if base is None:
            continue
        guess = dict(base.theta)
        dd = drc(m, en, dict(T_K=T_EQ), p_gas=NH3_P, delta=1e-3, richardson=False, base=base,
                 solve_kw=dict(ode_stages=2, ode_budget_s=2.0))
        XB[k], SB[k] = dd.X_B[:, 4], dd.sum_B[4]
    # 用 Campbell 求和规则筛点：ΣX_B 明显偏离 1 的点其 DRC 不可信
    good = np.isfinite(SB) & (np.abs(SB - 1.0) < 1e-3)
    np.savetxt(os.path.join(HERE, "fig3c_drc.dat"), np.column_stack([E1[sel][good], XB[good], SB[good]]),
               header="E_N_eV  X_B1 X_B2 X_B3 X_B4 X_B5  sum")
    print("  (c) %d/%d points pass the sum rule; max |sum - 1| = %.1e"
          % (good.sum(), len(sel), np.max(np.abs(SB[good] - 1))))


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "abc"
    for key, fn in (("a", panel_a), ("b", panel_b), ("c", panel_c)):
        if key in which:
            t0 = time.time()
            fn()
            print("      %.1f s" % (time.time() - t0))

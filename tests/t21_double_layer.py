# -*- coding: utf-8 -*-
r"""T21 验证：界面电势降随覆盖度变化（double_layer driver）与覆盖度自洽。

① 单步 OH⁻ + * ⇌ OH* + e⁻ 在电位 U 下处于平衡，闭式解是 Frumkin 等温线：
       U = ΔG⁰ + (k_BT/e)·ln[θ/(1−θ)] + c·θ        （a_OH⁻ = 1）
   取强排斥 c = 12.5 V（c·θ 达到几十 k_BT），逐个 U 比数值解与闭式解。
② c = 0 时退回普通 Langmuir，结果与不挂 double_layer 的求解逐位一致。
③ 纯化学步不受电势降影响：OH* 的化学消耗速率严格等于 k·θ。
④ 与光阳极叠加（photo_steady，carrier_extraction='electrons'）：覆盖度自洽与
   电子、空穴两条收支同时闭合。
⑤ 输入错误要报出来：没有一步标 nu_dl、标了 nu_dl 却没给 beta_dl、theta=None 直接调用。
"""
import warnings
import _root  # noqa: F401
warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import brentq

from kinstep import mech as M
from kinstep.analyze import energetics_from_arrays
from kinstep.solve import steady_state
from kinstep.driver import DriverStack, make_driver
from kinstep.drivers.photo import photo_steady, PhotoDriver
from kinstep.units import K_B_EV, N_A
import kinstep.drivers  # noqa: F401

T = 298.15
kT = K_B_EV * T
worst = {}


def note(key, v):
    worst[key] = max(worst.get(key, 0.0), v)


print("══ ① Frumkin 闭式解（强排斥 c = 12.5 V）══")
m1 = M.from_text("OH- + * <-> OH* + e-   {beta_ct: 0.5, nu_dl: 1, beta_dl: 0.5}\n")
G0 = 1.90
en1 = energetics_from_arrays(m1, np.array([2.20]), np.array([G0]))
C = 12.5
for U in (1.80, 1.95, 2.10, 2.40, 2.80):
    st = dict(T_K=T, U_elec=U, dl_coeff_V={"OH*": C})
    drv = DriverStack([make_driver("electro", U_ref="SHE", gamma_site=1e-5), make_driver("double_layer")])
    r = steady_state(m1, en1, state=st, driver=drv, c_liq={"OH-": 1.0}, tol=1e-12)
    th = r.theta["OH*"]
    th_exact = brentq(lambda t: G0 + kT * np.log(t / (1 - t)) + C * t - U, 1e-300, 1 - 1e-16, xtol=1e-300, rtol=1e-15)
    d = abs(th / th_exact - 1.0)
    note("frumkin", d)
    print("   U=%.2f  θ=%.6e  闭式解 %.6e  相对差 %.1e  Δφ=%.4f V  %s"
          % (U, th, th_exact, d, r.obs["dphi_dl_V"], "收敛" if r.converged else "★未收敛"))
    note("frumkin_conv", 0.0 if r.converged else 1.0)
    note("dphi", abs(r.obs["dphi_dl_V"] - C * th))
print("   Frumkin 闭式解最大相对差 %.3e  %s" % (worst["frumkin"], "✓" if worst["frumkin"] < 1e-10 and worst["frumkin_conv"] == 0 else "❌"))
print("   Δφ = c·θ 最大偏差 %.1e  %s" % (worst["dphi"], "✓" if worst["dphi"] < 1e-12 else "❌"))

print("\n══ ② c = 0 退回 Langmuir：与不挂 double_layer 逐位一致 ══")
for U in (1.85, 2.0):
    st = dict(T_K=T, U_elec=U, dl_coeff_V={"OH*": 0.0})
    el = make_driver("electro", U_ref="SHE", gamma_site=1e-5)
    a = steady_state(m1, en1, state=st, driver=DriverStack([el, make_driver("double_layer")]), c_liq={"OH-": 1.0}, tol=1e-12)
    b = steady_state(m1, en1, state=st, driver=DriverStack([el]), c_liq={"OH-": 1.0}, tol=1e-12)
    note("c0", abs(a.theta["OH*"] / b.theta["OH*"] - 1.0))
print("   最大相对差 %.3e  %s" % (worst["c0"], "✓" if worst["c0"] < 1e-12 else "❌"))

print("\n══ ③ 化学步不受电势降影响：r₂ = k₂·θ ══")
m3 = M.from_text("OH- + * <-> OH* + e-   {beta_ct: 0.5, nu_dl: 1, beta_dl: 0.5}\n"
                 "OH* -> Sp_P + *\n", species_formula={"P": "OH"})
en3 = energetics_from_arrays(m3, np.array([2.20, 0.70]), np.array([G0, -1.0]))
k2 = None
for U in (1.9, 2.2, 2.6):
    st = dict(T_K=T, U_elec=U, dl_coeff_V={"OH*": C})
    drv = DriverStack([make_driver("electro", U_ref="SHE", gamma_site=1e-5), make_driver("double_layer")])
    r = steady_state(m3, en3, state=st, driver=drv, c_liq={"OH-": 1.0}, p_gas={"P": 1e-12}, tol=1e-12)
    kk = r.rate_net[1] / r.theta["OH*"]
    k2 = kk if k2 is None else k2
    note("chem", abs(kk / k2 - 1.0))
    print("   U=%.1f  θ=%.4e  r₂/θ = %.10e" % (U, r.theta["OH*"], kk))
print("   r₂/θ 随 U 的最大相对变化 %.3e  %s" % (worst["chem"], "✓" if worst["chem"] < 1e-9 else "❌"))

print("\n══ ④ 与光阳极叠加：覆盖度自洽 + 两条收支 ══")
m4 = M.from_text("OH- + * <-> OH* + e-   {beta_ct: 0.5, nu_hole_vb: 1, nu_dl: 1, beta_dl: 0.5}\n"
                 "OH* -> Sp_P + *\n", species_formula={"P": "OH"})
en4 = energetics_from_arrays(m4, np.array([2.20, 0.90]), np.array([G0, -1.0]))   # 化学步放慢，让 θ 积到 Δφ 明显不为零
GAM = 1e19
for F in (1e20, 1e22, 1e24):
    st = dict(T_K=T, U_elec=1.7, dl_coeff_V={"OH*": C}, photon_flux=F, absorptance=1.0, gamma_site_photo=GAM,
              photon_energy_eV=3.4, qfl_frac_n=0.0, recomb_rate_const=1e-3, photo_carrier_mode="steady_carrier",
              carrier_extraction="electrons")
    drs = [make_driver("electro", U_ref="SHE", gamma_site=GAM / N_A), make_driver("double_layer")]
    res, x, info = photo_steady(m4, en4, st, c_liq={"OH-": 1.0}, p_gas={"P": 1e-12}, drivers=drs, tol=1e-12)
    G, Rr = info["G"], PhotoDriver._recomb(x, 1e-3, 0.0, 0.0)
    bal = max(abs(G - Rr - info["R_hole"]) / G, abs(G - Rr - info["R_elec"] - info["R_back"]) / G)
    note("pec", bal)
    note("pec_sc", 0.0 if res.converged else 1.0)
    note("pec_j", info["j_circuit_mismatch"])
    print("   flux=%.0e  ΔE_qfl=%.4f eV  θ=%.4e  Δφ=%.4f V  两条收支 %.1e  j 互校 %.1e  %s"
          % (F, info["qfl_eV"], res.theta["OH*"], res.obs["dphi_dl_V"], bal, info["j_circuit_mismatch"],
             res.notes[-1].split("：")[-1]))
print("   两条收支最大失衡 %.3e  %s" % (worst["pec"], "✓" if worst["pec"] < 1e-10 and worst["pec_sc"] == 0 else "❌"))
print("   背接触电流 vs electro 最大相对差 %.3e  %s" % (worst["pec_j"], "✓" if worst["pec_j"] < 1e-10 else "❌"))

print("\n══ ⑤ 输入错误 ══")
bad = 0
for tag, fn in (
        ("没有一步标 nu_dl", lambda: make_driver("double_layer").validate(M.from_text("OH- + * <-> OH* + e-  {beta_ct: 0.5}\n"))),
        ("nu_dl 缺 beta_dl", lambda: make_driver("double_layer").validate(M.from_text("OH- + * <-> OH* + e-  {beta_ct: 0.5, nu_dl: 1}\n"))),
        ("theta=None 直接调用", lambda: make_driver("double_layer").modify_energies(m1, np.zeros(1), np.zeros(1), dict(dl_coeff_V={"OH*": 1.0})))):
    try:
        fn()
        print("   %s：没报错 ❌" % tag); bad += 1
    except (ValueError, RuntimeError) as e:
        print("   %s：报错 ✓（%s）" % (tag, str(e).splitlines()[0][:40]))
print("   %s" % ("✓ 三种错误都拦住" if bad == 0 else "❌"))

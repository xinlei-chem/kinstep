# -*- coding: utf-8 -*-
r"""T12 验证：光催化 driver（准费米能级分裂 + 载流子收支自洽）。

★ 判据：**光强幂律必须作为"算出来的结果"浮现**，不是输入的假设
---------------------------------------------------------------
文献共识（2026-10-22 实地检索核对）：
  · 低光强 rate ∝ I¹，高光强 ∝ I^0.5（Turchi & Ollis 1990；K₄Nb₆O₁₇ 实测两区间，
    10.1007/BF00806072）
  · ⚠ 0.5 **不是普适值**：文献给 0.5–1，有体系 ~0.8，极高光强可能转零级；
    *J. Phys. Chem. C* 2018 (10.1021/acs.jpcc.8b09421) 指出半级只在
    "界面转移速率远小于复合速率"时成立

★★ 半级出现的**物理条件**（T12 实测弄清楚的，初版差点搞错）
-----------------------------------------------------------
    覆盖度近似固定且双分子复合占优时，电子控速步的幂指数为 β·ν·f，空穴步为 β·ν·(1−f)。
  f = 0.5（本征）、β = 1（载流子俘获）、ν = 1（**单载流子步**）⇒ 幂指数 0.5 ✓
  若控速步同时吃 1 电子 + 1 空穴，drive = f·ΔE + (1−f)·ΔE = ΔE ⇒ **幂指数 1，没有半级**。
  ⇒ 经典半级定律隐含"控速步只转移一个载流子"。本测试因此用单空穴控速的机理。

算例：检验载流子平衡的简化机理，止于 OH 脱附与 H₂ 生成，无 O₂ 生成步。
    H2O(l) + 2* <-> OH* + H*                      解离吸附
    OH* -> OH(l) + *         {nu_hole_vb: 1}      **单空穴**氧化脱附（控速）
    2H* -> H2 + 2*           {nu_elec_cb: 2}      析氢，2 个电子
  稳态下 r1 = r2 且 r1 = 2·r3 ⇒ 空穴 r2 = 电子 2r3 ⇒ **电荷自动守恒**。

⚠ 初版写成经 H+ 中转的五步机理，**电荷守恒闸当场报 0.989 的失衡**。
  查下来是真缺陷：`H+` 是液相物种、活度被**固定**在 1e-7（缓冲近似），
  于是它不守恒 ⇒ 氧化半反应与还原半反应脱钩，电子/空穴消耗差 90 倍。
  ⇒ 这正是这道闸的价值：**它抓的是建模错误，不是数值误差**。
  换成不经缓冲中间物的机理即可（若确实要显式跟踪 H+，得把它做成未知数，见 FlowReactor）。
"""
import sys, warnings
import _root, refdata  # noqa: F401  ← 包根入 sys.path + 第三方真值定位
warnings.filterwarnings("ignore")
import numpy as np

from kinstep import mech as M
from kinstep.analyze import energetics_from_arrays
from kinstep.solve import steady_state
from kinstep.driver import DriverStack, make_driver
from kinstep.drivers.photo import photo_steady
import kinstep.drivers

mech = M.from_text("""
H2O(l) + 2* <-> OH* + H*
OH* -> OH(l) + *            {nu_hole_vb: 1}
2H* -> H2 + 2*              {nu_elec_cb: 2}
""")
print(mech.summary())

T = 300.0
#  控速 = 第 2 步（单空穴氧化）；吸附/脱附快，避免表面饱和掩盖幂律
# 控速 = 第 2 步（单空穴氧化脱附）；势垒抬高使暗态速率足够小，
# 一级区间才有空间存在（条件：r_dark << G，见下面 k_bi 的注释）
Ga = np.array([0.20, 1.35, 0.50])
dG = np.array([-0.30, 0.25, -0.35])
en = energetics_from_arrays(mech, Ga, dG)
PG = {"H2": 1e-6}
CL = {"H2O": 1.0, "OH": 1e-9}
GAMMA = 1.5e19

def base_state(flux, **kw):
    st = dict(T_K=T, photon_flux=flux, absorptance=0.5, gamma_site_photo=GAMMA,
              photon_energy_eV=3.2, qfl_frac_n=0.5,
              # ★ k_bi 的选取是算出来的不是试出来的：
              #   一级区：rate = G；半级区：k_bi·(G/r_dark)² = G
              #   ⇒ 转折点 G* = r_dark²/k_bi。本例 r_dark ≈ 5e-10，
              #     想让转折落在 G ≈ 3e-2（flux ≈ 1e18）⇒ k_bi ≈ 1e-17。
              recomb_rate_const=1.0e-17, recomb_srh_const=0.0,
              photo_carrier_mode="steady_carrier")
    st.update(kw); return st


def test_srh_defaults():
    """The equal-weight, trap-free default reproduces Eq. 12 point by point."""
    ph = make_driver("photo")
    for f in (0.0, 0.2, 0.5, 0.8, 1.0):
        for x in (0.0, 1e-14, 0.01, 1.0, 12.5, 100.0, 700.0):
            delta = np.expm1(x)
            expected = 1e-17 * delta + 1e-9 * delta / (np.exp(f*x) + np.exp((1-f)*x))
            assert ph._recomb(x, 1e-17, 1e-9, f) == expected, (x, f)


def test_srh_n_type_low_injection():
    """Fixed majority density: the minority excess, p₀ expm1(x), sets the SRH rate."""
    n0, p0, tau_p, tau_n = 1.0, 1e-9, 2.0, 5.0
    n1, p1 = 1e-3, 1e-6
    k_srh = p0/tau_p
    rho, a, b = p0*tau_n/(n0*tau_p), n1/n0, p1/p0
    ph = make_driver("photo")
    for x in (0.01, 0.5, 2.0, 4.0, 6.0):
        rate = ph._recomb(x, 0.0, k_srh, 0.0, rho, a, b)
        numerator = n0*p0*np.expm1(x)
        majority = tau_p*(n0+n1) + tau_n*p1
        np.testing.assert_allclose(rate, numerator/(majority + tau_n*p0*np.exp(x)), rtol=1e-14, atol=0)
        np.testing.assert_allclose(rate/np.expm1(x), n0*p0/majority, rtol=1.1e-6, atol=0)
    st = base_state(1e11, qfl_frac_n=0.0, recomb_rate_const=0.0, recomb_srh_const=k_srh,
                    srh_weight_ratio=rho, srh_n1_over_n0=a, srh_p1_over_p0=b)
    _, x, info = photo_steady(mech, en, st, p_gas=PG, c_liq=CL)
    assert info["converged"] and x > 0
    np.testing.assert_allclose(info["R_rec"], n0*p0*np.expm1(x)/(majority + tau_n*p0*np.exp(x)),
                               rtol=1e-14, atol=0)
    np.testing.assert_allclose(info["R_rec"] + info["R_surf"], info["G"], rtol=1e-7, atol=0)


test_srh_defaults()
test_srh_n_type_low_injection()

print("\n══ ① 暗态极限：ΔE_qfl = 0 必须精确退回纯热催化 ══")
r_dark = steady_state(mech, en, state=dict(T_K=T), p_gas=PG, c_liq=CL,
                      tol=1e-12, strict_energy=False)
ph0 = make_driver("photo")
r_g0 = steady_state(mech, en,
                    state=dict(T_K=T, photo_carrier_mode="given_qfl",
                               qfl_split_eV=0.0, qfl_frac_n=0.5),
                    driver=DriverStack([ph0]), p_gas=PG, c_liq=CL,
                    tol=1e-12, strict_energy=False)
d = max(abs(r_g0.rate_net[i] / r_dark.rate_net[i] - 1)
        for i in range(mech.n_step) if r_dark.rate_net[i] != 0)
print("   最大相对差 %.3e  %s" % (d, "✓" if d < 1e-12 else "❌"))
print("   复合项 R_rec(0) = %.3e  ✓ 暗态精确为零" % ph0._recomb(0.0, 1e3, 1e3, 0.5))

print("\n══ ② ★★ 光强幂律：指数必须自己从 1 走到 0.5 ══")
fluxes = np.logspace(13, 26, 14)
rates, qfl, iqe, imb = [], [], [], []
for F in fluxes:
    res, x, info = photo_steady(mech, en, base_state(F), p_gas=PG, c_liq=CL, tol=1e-9)
    rates.append(abs(res.rate_net[1])); qfl.append(info["qfl_eV"])
    iqe.append(info["IQE"]); imb.append(info["charge_imbalance"])
rates = np.array(rates)
lf, lr = np.log10(fluxes), np.log10(rates)
slope = np.gradient(lr, lf)
print("   光子流         ΔE_qfl(eV)   速率(s⁻¹)      IQE        局域幂指数")
for i in range(len(fluxes)):
    print("   %.2e      %.4f      %.4e   %.3e   %.4f"
          % (fluxes[i], qfl[i], rates[i], iqe[i], slope[i]))
lo_n, hi_n = slope[:3].mean(), slope[-3:].mean()
print("   ⇒ 低光强端 %.4f（应→1）；高光强端 %.4f（应→0.5）" % (lo_n, hi_n))
ok2 = abs(lo_n - 1.0) < 0.06 and abs(hi_n - 0.5) < 0.06
print("   %s" % ("✓ 两个极限都复现，而且是算出来的不是输入的" if ok2 else "❌ 幂律不对"))
print("   ★ IQE 从 %.3f 降到 %.3e —— 高光强下光子被复合浪费掉，这正是半级的物理来源"
      % (iqe[0], iqe[-1]))

print("\n══ ③ 免费自检：电子与空穴消耗速率必须相等 ══")
print("   %d 个光强点的最大电荷失衡 = %.3e  %s"
      % (len(fluxes), max(imb), "✓" if max(imb) < 1e-6 else "❌"))
res_b, x_b, info_b = photo_steady(mech, en, base_state(1e22), p_gas=PG, c_liq=CL, tol=1e-9)
print("   例（flux=1e22）：电子 %.6e  空穴 %.6e" % (info_b["R_elec"], info_b["R_hole"]))

print("\n══ ④ 单分子（SRH/陷阱）复合：幂指数应全程 ≈1（没有半级区间）══")
r2 = []
for F in fluxes:
    res, x, info = photo_steady(mech, en,
                                base_state(F, recomb_rate_const=0.0,
                                           recomb_srh_const=1.0e-9),
                                p_gas=PG, c_liq=CL, tol=1e-9)
    r2.append(abs(res.rate_net[1]))
sl2 = np.gradient(np.log10(np.array(r2)), lf)
print("   低光强 %.4f   高光强 %.4f" % (sl2[:3].mean(), sl2[-3:].mean()))
print("   ⇒ %s" % ("✓ 单分子复合下全程一级 —— 与『半级只在双分子复合主导时出现』一致"
                   if abs(sl2[-3:].mean() - 1.0) < 0.1 else
                   "⚠ 高光强端 %.3f" % sl2[-3:].mean()))

print("\n══ ⑤ ★ 掺杂（qfl_frac_n）：我差点写死 0.5 的那个假设 ══")
print("   控速步只吃空穴 ⇒ 驱动力 = (1−f)·ΔE ⇒ 高光强幂指数应为 (1−f)")
print("   定覆盖度、大分裂近似（交点处 rate = R_rec = G/2）：")
print("       rate = r_dark·e^{(1−f)x} ,  R_rec = k_bi(e^x − 1)")
print("       ⇒ G* = [ r_dark^{1/(1−f)} / k_bi ]^{(1−f)/f}")
print("   所以 f 越小，G* 越大，半级区间越可能跑到扫描范围之外。")
r_dark_est = abs(r_dark.rate_net[1])
G_max = 0.5 * fluxes[-1] / GAMMA
print("\n   本例 r_dark = %.3e，k_bi = 1e-17，扫描到的最大 G = %.3e" % (r_dark_est, G_max))
print("   f      G*(定覆盖度估计)   2G* 在扫描范围内?   扫描上端指数   固定覆盖度极限(1−f)")
for f in (0.5, 0.2, 0.8):
    k_bi = 1.0e-17
    try:
        Gstar = (r_dark_est ** (1.0 / (1.0 - f)) / k_bi) ** ((1.0 - f) / f)
    except (OverflowError, ZeroDivisionError):
        Gstar = float("inf")
    rr = []
    for F in fluxes[::3]:
        res, x, info = photo_steady(mech, en, base_state(F, qfl_frac_n=f),
                                    p_gas=PG, c_liq=CL, tol=1e-9)
        rr.append(abs(res.rate_net[1]))
    sl = np.gradient(np.log10(np.array(rr)), lf[::3])
    inside = 0.5 * fluxes[0] / GAMMA <= 2 * Gstar <= G_max
    print("   %.1f    %-11.2e  %-14s  %.4f           %.1f"
          % (f, Gstar, "是" if inside else "否", sl[-2:].mean(), 1.0 - f))

# Exercise the table generator itself: its old estimate-centred bracket missed
# this root after loss of OH coverage invalidated the fixed-coverage estimate.
from paper.jcp.tables.tableS12_S13.make_tableS12_S13 import crossover_state
cross = crossover_state(0.2, r_dark.rate_net[1])
np.testing.assert_allclose(cross["G"], 5.28692e9, rtol=1e-6, atol=0)
np.testing.assert_allclose([cross["R_surf"], cross["R_rec"]], cross["G"] / 2,
                           rtol=1e-9, atol=0)
print("   f=0.2 自洽交点 G = %.6e，超过扫描上限 %.3e。" % (cross["G"], G_max))

print("\n══ ⑥ ★ 载流子收支的闭式解对照（审稿人要的独立验证）══")
# 原来本套只有"复现 1→1/2 幂律"这一类自洽检查：幂律在相当程度上是模型结构自带的，
# 对求解器本身的约束不强。这里给一条**真正能逐位比的闭式解**：
#   只留双分子复合（k_srh = 0）、且表面消耗相对复合可忽略时，收支方程退化为
#       G = k_bi·(e^x − 1),   x = ΔE_qfl/kT
#   ⇒  ΔE_qfl = kT·ln(1 + G/k_bi)                （无需迭代，直接可写出）
# 把表面反应的能垒抬到 3 eV（表面通道实际关闭），自洽解就必须落在这条曲线上。
from kinstep.units import K_B_EV                      # noqa: E402
en_slow = energetics_from_arrays(mech, np.array([3.0, 3.0, 3.0]), dG)
kT = K_B_EV * T
worst = 0.0
print("   光子流 G_abs(1/site/s)    ΔE_qfl 数值(eV)   闭式解(eV)      相对差")
for F in np.logspace(14, 24, 6):
    st = base_state(F, recomb_srh_const=0.0)
    res, x, info = photo_steady(mech, en_slow, st, p_gas=PG, c_liq=CL, tol=1e-12)
    # 被吸收的光子通量换算成"每位点每秒"，与 k_bi 同量纲
    G = F * st["absorptance"] / st["gamma_site_photo"]
    closed = kT * np.log1p(G / st["recomb_rate_const"])
    dev = abs(info["qfl_eV"] / closed - 1.0)
    worst = max(worst, dev)
    print("   %-10.2e %-14.4e %-16.9f %-14.9f %.3e"
          % (F, G, info["qfl_eV"], closed, dev))
print("   ⇒ 最大相对差 %.3e  %s" % (worst, "✓ 与闭式解一致" if worst < 1e-8 else "❌"))

print("\n══ ⑦ ★ 载流子按对记账：电子、空穴各自的收支都要闭合 ══")
# G 按被吸收的光子计（一个光子一对载流子），R_rec 也按对计，所以界面消耗必须按对计：
#   电子 G = R_rec + R_e，空穴 G = R_rec + R_h。把电子与空穴的消耗相加而不除以 2，
#   每对被记两次：低光强、复合可忽略时 R_e/G 停在 0.5 —— 一半的光生对凭空消失。
# 两个机理：一步同时吃 1 e⁻ + 1 h⁺（最容易出错的情形），以及上面电子、空穴分在两步的水分解。
from kinstep.drivers.photo import PhotoDriver                # noqa: E402
m_eh = M.from_text("Sp_A + * <-> Sp_A*\nSp_A* -> Sp_B + *   {nu_elec_cb: 1, nu_hole_vb: 1}\n",
                   species_formula={"A": "C2H4O", "B": "C2H4O"})
en_eh = energetics_from_arrays(m_eh, np.array([0.10, 1.20]), np.array([-0.10, -0.50]))
worst_e = worst_h = worst_q = 0.0
iqe_low = None
for tag, mm, ee, pg, cl, kbi in (("1 步吃 e⁻+h⁺", m_eh, en_eh, {"A": 1.0, "B": 1e-6}, None, 1e-12),
                                  ("水分解（分两步）", mech, en, PG, CL, 1e-17)):
    for F in (1e14, 1e18, 1e22):
        st = base_state(F, recomb_rate_const=kbi)
        res, x, info = photo_steady(mm, ee, st, p_gas=pg, c_liq=cl, tol=1e-12)
        G, Rr = info["G"], PhotoDriver._recomb(x, kbi, 0.0, 0.5)
        be, bh = abs(G - Rr - info["R_elec"]) / G, abs(G - Rr - info["R_hole"]) / G
        q = abs(info["AQY"] / (info["IQE"] * st["absorptance"]) - 1.0)
        worst_e, worst_h, worst_q = max(worst_e, be), max(worst_h, bh), max(worst_q, q)
        if mm is m_eh and F == 1e14:
            iqe_low = info["IQE"]
        print("   %-14s flux=%.0e  电子收支失衡 %.2e  空穴 %.2e  IQE %.6f  AQY %.6f"
              % (tag, F, be, bh, info["IQE"], info["AQY"]))
print("   电子收支最大失衡 %.3e  %s" % (worst_e, "✓" if worst_e < 1e-8 else "❌"))
print("   空穴收支最大失衡 %.3e  %s" % (worst_h, "✓" if worst_h < 1e-8 else "❌"))
print("   低光强 IQE（1 步吃 e⁻+h⁺，复合可忽略）= %.8f，应 → 1  %s"
      % (iqe_low, "✓" if abs(iqe_low - 1.0) < 1e-4 else "❌"))
print("   AQY = IQE × absorptance（入射 vs 吸收光子）最大偏差 %.3e  %s"
      % (worst_q, "✓" if worst_q < 1e-14 else "❌"))

print("\n══ ⑧ ★ 光电极：背接触抽多子，电子、空穴两条收支分开闭合 ══")
# 光阳极表面只耗空穴（ν_cb = 0），电子从背接触进外电路。按对计数 ½Σ(ν_cb+ν_vb)·r 在这里
# 只记到空穴消耗率的一半 ⇒ 必须按少子定 x：G = R_rec + R_h,surf，
# 再由电中性得背接触抽电子 R_e,back = R_h,surf − R_e,surf，电子收支 G = R_rec + R_e,surf + R_e,back。
# 这里的残差都由 rate_net 在测试里重算；外电路电流再用 electro 按 nu_elec 独立数一遍。
from kinstep.units import N_A                                    # noqa: E402
m_pa = M.from_text("Sp_A + * <-> Sp_A*\nSp_A* -> Sp_B + H+ + * + e-   {nu_hole_vb: 1, beta_ct: 0.5}\n",
                   species_formula={"A": "C2H4O", "B": "C2H3O"})
CL_PA = {"H+": 1.0}
en_pa = energetics_from_arrays(m_pa, np.array([0.10, 1.20]), np.array([-0.10, -0.50]))
el_pa = make_driver("electro", U_ref="SHE", gamma_site=GAMMA / N_A)
nu_vb_pa = np.array([float(s.params.get("nu_hole_vb", 0.0)) for s in m_pa.steps])
nu_cb_pa = np.array([float(s.params.get("nu_elec_cb", 0.0)) for s in m_pa.steps])
worst_pa, worst_j, iqe_pa = 0.0, 0.0, None
for F in (1e14, 1e18, 1e22):
    st = base_state(F, recomb_rate_const=1e-12, qfl_frac_n=0.0, U_elec=0.0,
                    carrier_extraction="electrons")
    res, x, info = photo_steady(m_pa, en_pa, st, p_gas={"A": 1.0, "B": 1e-6}, c_liq=CL_PA,
                                drivers=[el_pa], tol=1e-12)
    G, Rr = info["G"], PhotoDriver._recomb(x, 1e-12, 0.0, 0.0)
    Rh, Re = float(nu_vb_pa @ res.rate_net), float(nu_cb_pa @ res.rate_net)
    bh = abs(G - Rr - Rh) / G
    be = abs(G - Rr - Re - info["R_back"]) / G
    worst_pa = max(worst_pa, bh, be)
    worst_j = max(worst_j, info["j_circuit_mismatch"])
    if F == 1e14:
        iqe_pa = info["IQE"]
    print("   flux=%.0e  空穴收支 %.2e  电子收支 %.2e  j_back %.4e A/m²  与 electro 差 %.1e  IQE %.6f"
          % (F, bh, be, info["j_back"], info["j_circuit_mismatch"], info["IQE"]))
print("   两条收支最大失衡 %.3e  %s" % (worst_pa, "✓" if worst_pa < 1e-10 else "❌"))
print("   背接触电流 vs electro 外电路电流 最大相对差 %.3e  %s" % (worst_j, "✓" if worst_j < 1e-10 else "❌"))
print("   低光强 IQE（复合可忽略）= %.8f，应 → 1  %s" % (iqe_pa, "✓" if abs(iqe_pa - 1.0) < 1e-4 else "❌"))
# 对照：同一光阳极按颗粒计数（'none'），空穴收支应当只闭合一半 —— 证明上面这道闸测得出这个错
st = base_state(1e14, recomb_rate_const=1e-12, qfl_frac_n=0.0, U_elec=0.0)
res, x, info = photo_steady(m_pa, en_pa, st, p_gas={"A": 1.0, "B": 1e-6}, c_liq=CL_PA, drivers=[el_pa],
                            tol=1e-12)
half = float(nu_vb_pa @ res.rate_net) / info["G"]
print("   对照 carrier_extraction='none'：R_h/G = %.6f（应≈2，按对计数把空穴少记一半）%s"
      % (half, "✓ 测得出" if abs(half - 2.0) < 1e-3 else "❌"))
# 光阴极：对称写法，表面只耗电子，背接触抽空穴
m_pc = M.from_text("Sp_A + * <-> Sp_A*\nSp_A* -> Sp_B + *   {nu_elec_cb: 1}\n",
                   species_formula={"A": "C2H4O", "B": "C2H4O"})
st = base_state(1e18, recomb_rate_const=1e-12, qfl_frac_n=1.0, carrier_extraction="holes")
en_pc = energetics_from_arrays(m_pc, np.array([0.10, 1.20]), np.array([-0.10, -0.50]))
res, x, info = photo_steady(m_pc, en_pc, st, p_gas={"A": 1.0, "B": 1e-6}, tol=1e-12)
G, Rr = info["G"], PhotoDriver._recomb(x, 1e-12, 0.0, 1.0)
w_pc = max(abs(G - Rr - info["R_elec"]) / G, abs(G - Rr - info["R_hole"] - info["R_back"]) / G)
print("   光阴极两条收支最大失衡 %.3e  %s" % (w_pc, "✓" if w_pc < 1e-10 else "❌"))

# -*- coding: utf-8 -*-
"""裸 BiVO₄ 水氧化模型（见 ../BiVO4_模型与判据.md）：标定数据读取 + KinSTEP 前向模型。

电位一律用 V_RHE 的数值，H⁺ 活度取 1、参比按 SHE —— 等价于在 RHE 标度上算，ΔG⁰ 吸收 pH 项。
第 4 步（OOH* + h⁺ → O₂）按快步并进第 3 步：每生成一个 O₂ 记 3 个表面空穴，k₃ 吸收这个系数。
"""
import csv
import os
import numpy as np

import kinstep.drivers  # noqa: F401
from kinstep import mech as M
from kinstep.analyze import energetics_from_arrays
from kinstep.driver import DriverStack, make_driver
from kinstep.drivers.photo import photo_steady
from kinstep.solve import steady_state
from kinstep.units import K_B_EV, N_A, Q_E, H_PLANCK, K_B

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "bivo4_data")
T = 298.15
KT = K_B_EV * T
A_TST = K_B * T / H_PLANCK
PS_PER_MDOD = 1e-3 / (1000.0 * 420.0) * N_A * 1e-14     # h+ nm^-2 per mΔOD（ε = 420 M^-1 cm^-1）
PHOTON_PER_MW_CM2 = 10.0 / (1239.84198 / 365.0 * Q_E)    # 365 nm：每 mW cm^-2 的光子数 m^-2 s^-1
U_PHOTO = 1.7

MECH = M.from_text(
    "H2O + * <-> OH* + H+ + e-   {beta_ct: 0.5, nu_hole_vb: 1, nu_dl: 1, beta_dl: 0.5}\n"
    "OH* -> Sp_P + *\n"
    "3OH* -> Sp_Q + 3*\n",
    species_formula={"P": "OH", "Q": "O3H3"})
GA1 = 0.30          # 空穴转移步本征势垒：取小值，使第 1 步近平衡（Li：p_s 只由 E_Fp 定）


def here(fn):
    """标定结果与预测结果都写在本目录，不随当前工作目录变。"""
    return os.path.join(HERE, fn)


def _rows(fn):
    with open(os.path.join(DATA, fn), encoding="utf-8") as fh:
        return list(csv.reader(fh))[2:]


def load_calibration():
    """标定集（不含 Fig. 4a）。返回 dict，单位：U V_RHE，J mA cm^-2，PIA mΔOD，φ mW cm^-2。"""
    s4 = _rows("li2024_SI_FigS4_PIA_J_vs_LED.csv")
    f1 = _rows("li2024_Fig1_JU_dark_light.csv")
    f2 = _rows("li2024_Fig2_dark_PIA_J_vs_U.csv")
    d = {}
    d["s4_pia"] = np.array([[float(r[2]), float(r[4]), float(r[6])] for r in s4 if r[0] == "PIA_550nm"])
    d["s4_j"] = np.array([[float(r[2]), float(r[5]), float(r[6])] for r in s4 if r[0] == "photocurrent"])
    dark = np.array([[float(r[1]), float(r[2]), float(r[4])] for r in f1 if r[0] == "dark"])
    d["f1_dark"] = dark[dark[:, 1] > 3 * dark[:, 2]]
    d["f1_light"] = np.array([[float(r[1]), float(r[2]), float(r[4])] for r in f1 if r[0] == "light_on_end"])
    d["f2_pia"] = np.array([[float(r[2]), float(r[4]), float(r[6])] for r in f2 if r[0] == "PIA_550nm"])
    return d


def energetics(p):
    """p: dict(dG1, lk1, lk3) —— ΔG₁⁰ (eV, RHE 标度), log10 k1, log10 k3 (s^-1 每位点)。"""
    Ga2 = -KT * np.log(10 ** p["lk1"] / A_TST)
    Ga3 = -KT * np.log(10 ** p["lk3"] / A_TST)
    return energetics_from_arrays(MECH, np.array([GA1, Ga2, Ga3]), np.array([p["dG1"], -1.5, -1.5]))


def drivers(p, Gamma_nm2):
    gs_m2 = Gamma_nm2 * 1e18
    return [make_driver("electro", U_ref="SHE", gamma_site=gs_m2 / N_A),
            make_driver("double_layer", dl_coeff_V={"OH*": p["g_over_Gamma"] * Gamma_nm2})]


CL = {"H+": 1.0}
PG = {"H2O": 1.0, "P": 1e-12, "Q": 1e-12}      # 机理解析把 H2O 归为气相，活度取 1


def dark(p, U, Gamma_nm2=100.0, guess=None):
    """暗态：返回 (J mA cm^-2, PIA mΔOD, 结果)。"""
    st = dict(T_K=T, U_elec=float(U))
    r = steady_state(MECH, energetics(p), state=st, driver=DriverStack(drivers(p, Gamma_nm2)),
                     c_liq=CL, p_gas=PG, theta_guess=guess, tol=1e-11, precision="auto",
                     strict_energy=False)
    J = r.obs["j_curr"] / 10.0                       # A m^-2 → mA cm^-2
    return J, r.theta["OH*"] * Gamma_nm2 / PS_PER_MDOD, r


def k_rec(p, U):
    kr = 10 ** p["lkr"]
    if "w" in p:
        return kr * np.exp(-(float(U) - U_PHOTO) / p["w"])
    return kr


# ── 同一机理的闭式稳态（拟合时用；与 KinSTEP 的一致性由 verify_against_kinstep 逐点核对）──
#
# KinSTEP 的数值路径（rates.apply_state + electro/photo/double_layer）落到这个机理上是：
#   第 1 步  Ga = GA1 − ½U + ½cθ − ΔE，  ΔG = ΔG₁⁰ − U + cθ − ΔE
#            k_f = A·e^{−Ga/kT}，k_r = k_f·e^{ΔG/kT}；净速率 k_f(1−θ) − k_r θ（H₂O、H⁺ 活度 1）
#   第 2、3 步不可逆：消耗 OH* 的速率 k₁θ + 3k₃θ³
# 稳态只有一个未知量 θ：暗态 ΔE = 0 直接解；光态给定 θ 后 ΔE 可由第 1 步显式反解，
# 再用空穴收支 G = k_rec·(e^x − 1) + k₁θ + 3k₃θ³ 定 θ。两个方程对 θ 都单调，根唯一。
from scipy.optimize import brentq  # noqa: E402


def _consume(p, th):
    return 10 ** p["lk1"] * th + 3.0 * 10 ** p["lk3"] * th ** 3


def _ln_kf0(U, c, th):            # ΔE = 0 时第 1 步正向常数的对数
    return np.log(A_TST) - (GA1 - 0.5 * U + 0.5 * c * th) / KT


def _ln_kr(p, U, c, th):          # 逆向常数与 ΔE 无关（β_photo = 1）
    return np.log(A_TST) - (GA1 + 0.5 * U - 0.5 * c * th - p["dG1"]) / KT


def cf_dark(p, U, Gamma_nm2=100.0):
    """闭式暗态：返回 (J mA cm^-2, PIA mΔOD, θ)。"""
    c = p["g_over_Gamma"] * Gamma_nm2

    def h(u):
        th = np.exp(u)
        # ln[k_f(1−θ)] − ln[k_r θ + 消耗]：单调减
        return _ln_kf0(U, c, th) + np.log1p(-th) - np.log(np.exp(_ln_kr(p, U, c, th)) * th + _consume(p, th))
    a, b = -690.0, np.log(1 - 1e-15)
    if h(a) <= 0:                # 覆盖度低于 e^-690：按 0 处理
        u = a
    elif h(b) >= 0:              # 饱和
        u = b
    else:
        u = brentq(h, a, b, xtol=1e-14, rtol=1e-15)
    th = np.exp(u)
    return Q_E * Gamma_nm2 * 1e18 * _consume(p, th) / 10.0, th * Gamma_nm2 / PS_PER_MDOD, th


def cf_light(p, U, phi, Gamma_nm2=100.0, qfl_max=2.4):
    """闭式光态：返回 (J mA cm^-2, PIA mΔOD, V_photo V, θ, 碰上限与否)。"""
    c = p["g_over_Gamma"] * Gamma_nm2
    G = p.get("eta", 1.0) * float(phi) * PHOTON_PER_MW_CM2 / (Gamma_nm2 * 1e18)
    kr_ = k_rec(p, U)

    def x_of(th):
        return np.log(np.exp(_ln_kr(p, U, c, th)) * th + _consume(p, th)) - _ln_kf0(U, c, th) - np.log1p(-th)

    def F(u):
        th = np.exp(u)
        x = min(max(x_of(th), 0.0), qfl_max / KT)
        return np.log(kr_ * np.expm1(x) + _consume(p, th)) - np.log(G)
    u_lo = np.log(cf_dark(p, U, Gamma_nm2)[2])
    u_hi = np.log(1 - 1e-15)
    if F(u_hi) < 0:
        th = 1 - 1e-15
        return Q_E * Gamma_nm2 * 1e18 * _consume(p, th) / 10.0, th * Gamma_nm2 / PS_PER_MDOD, qfl_max, th, True
    if F(u_lo) >= 0:
        th = np.exp(u_lo)
        return Q_E * Gamma_nm2 * 1e18 * _consume(p, th) / 10.0, th * Gamma_nm2 / PS_PER_MDOD, 0.0, th, False
    u = brentq(F, u_lo, u_hi, xtol=1e-14, rtol=1e-15)
    th = np.exp(u)
    x = x_of(th)
    capped = x > qfl_max / KT
    return (Q_E * Gamma_nm2 * 1e18 * _consume(p, th) / 10.0, th * Gamma_nm2 / PS_PER_MDOD,
            min(x, qfl_max / KT) * KT, th, capped)


def light(p, U, phi, Gamma_nm2=100.0):
    """光态（光阳极，背接触抽电子）：返回 (J mA cm^-2, PIA mΔOD, V_photo V, info)。"""
    k_r = k_rec(p, U)
    st = dict(T_K=T, U_elec=float(U), photon_flux=float(phi) * PHOTON_PER_MW_CM2, absorptance=p.get("eta", 1.0),
              gamma_site_photo=Gamma_nm2 * 1e18, photon_energy_eV=1239.84198 / 365.0, qfl_frac_n=0.0,
              qfl_max_eV=2.4, recomb_rate_const=k_r, photo_carrier_mode="steady_carrier",
              carrier_extraction="electrons")
    res, x, info = photo_steady(MECH, energetics(p), st, c_liq=CL, p_gas=PG, drivers=drivers(p, Gamma_nm2),
                                tol=1e-11, precision="auto")
    return info["j_back"] / 10.0, res.theta["OH*"] * Gamma_nm2 / PS_PER_MDOD, info["qfl_eV"], info

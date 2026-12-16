# -*- coding: utf-8 -*-
r"""SI TABLE S6a 与 S4 的流量投影实例：CATKINAS 合成氨 401 个工况（回归 T7 的同一算例）。

第一部分（式 (17) 的投影）：对每个工况，双精度牛顿解（残差达标）给出不投影的净速率 rate_net_raw
与投影后的 rate_net；在步 1 准平衡（10⁻¹² < 1 − z < 10⁻⁶）的工况，再用 precision="high"（60 位）
解同一工况作参照，CATKINAS 1000 位算术的 Rnet 作第二参照。
第二部分（表注 a）：60 位参考解与 CATKINAS 之差是否由手抄常数 k_BT、A 的位数决定。
从 CATKINAS 存下的 kf 反解 k_BT 与 A，用反解的常数重解 E_N = −0.41 eV 这一工况。

产出（写在本目录）：
  flux_projection_ammonia_401.csv        满足条件的每个工况一行
  flux_projection_example_E_N-0.41.csv   TABLE S6a 的那一工况与全部工况的统计
  constants_check.log                    表注 a) 的核对

    python paper/jcp/tables/tableS6a/make_tableS6a.py     # 约 1 分钟
"""
import itertools
import os
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from _common import A_PRE_CATKINAS as A_PRE, KT_CATKINAS, NH3_P as P, NH3_TEXT, t_eq   # noqa: E402

import numpy as np                                     # noqa: E402

import refdata                                         # noqa: E402
import kinstep.drivers                                 # noqa: E402,F401
from kinstep import mech as M                          # noqa: E402
from kinstep.rates import Energetics                   # noqa: E402
from kinstep.solve import steady_state                 # noqa: E402
from kinstep.units import K_B_EV                       # noqa: E402

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
MECH = M.from_text(NH3_TEXT)
E1 = np.arange(-2.0, 2.0001, 0.01)
I_EX = 159                                             # E_N = −0.41 eV，TABLE S6a 的那一工况
d, _ = refdata.catkinas_vars("curve")
Ean, G0n, KF, RNET = (np.asarray(d[k], float) for k in ("Ean", "G0n", "kf", "Rnet"))


def en(i, A=A_PRE):
    return Energetics(MECH, {s + 1: dict(Ga_fwd=float(Ean[i, s]), dG_rxn=float(G0n[i, s]), A_pre=A) for s in range(5)})


def solve(i, guess, precision):
    """先沿描述符续算（牛顿），不收敛再从 ODE 起步；两条路都不收敛返回 None（该工况不进表）。"""
    for lad, g in ((("newton",), guess), (("ode", "newton"), None)):
        if lad == ("newton",) and g is None:
            continue
        r = steady_state(MECH, en(i), state=dict(T_K=t_eq()), p_gas=P, theta_guess=g, ladder=lad,
                         tol=1e-12, ode_stages=4, ode_budget_s=6.0, precision=precision, dps=60)
        if r.converged:
            return r
    return None


def projection():
    rows = []
    MID = len(E1) // 2
    for direction in (+1, -1):                         # 从中心向两侧续算
        guess = None
        i = MID if direction > 0 else MID - 1
        while 0 <= i < len(E1):
            rd = solve(i, guess, "double")
            if rd is not None:
                guess = dict(rd.theta)
                omz1 = 1.0 - rd.zrev[0]
                if 1e-12 < omz1 < 1e-6:                # 步 1 准平衡、但 1 − z 仍在双精度可表示范围
                    rh = solve(i, dict(rd.theta), "high")
                    if rh is not None:
                        rows.append((i, E1[i], float(np.max(np.abs(rd.residual))), rd.precision, omz1,
                                     rd.rate_net_raw[0], rd.rate_net[0], rh.rate_net[0], RNET[i, 0],
                                     rd.rate_net_raw[4], rd.rate_net[4]))
            i += direction
    rows.sort()
    out = []
    with open(os.path.join(HERE, "flux_projection_ammonia_401.csv"), "w", encoding="utf-8") as fh:
        fh.write("point,E_N_eV,max_scaled_residual_double,double_result_precision,one_minus_z_step1,"
                 "r1_unprojected,r1_projected,r1_mpmath60,r1_CATKINAS1000,"
                 "relerr_r1_unprojected_vs_mpmath,relerr_r1_projected_vs_mpmath,relerr_r1_mpmath_vs_CATKINAS,"
                 "H_balance_unprojected,H_balance_projected\n")
        for (i, e, res, prec, omz, r1u, r1p, r1h, r1c, r5u, r5p) in rows:
            # H 守恒：步 1 每次生成 2 个 H*，步 3、4、5 各消耗 1 个 ⇒ 稳态下 2·r1 = 3·r5
            row = dict(i=i, e=e, res=res, omz=omz, r1u=r1u, r1p=r1p, r1h=r1h, r1c=r1c,
                       eu=abs(r1u / r1h - 1), ep=abs(r1p / r1h - 1), ec=abs(r1h / r1c - 1),
                       hu=abs(2 * r1u / (3 * r5u) - 1), hp=abs(2 * r1p / (3 * r5p) - 1))
            out.append(row)
            fh.write("%d,%.2f,%.3e,%s,%.6e,%.16e,%.16e,%.16e,%.16e,%.3e,%.3e,%.3e,%.3e,%.3e\n" % (
                i, e, res, prec, omz, r1u, r1p, r1h, r1c, row["eu"], row["ep"], row["ec"], row["hu"], row["hp"]))
    return out


def example(rows):
    ex = [r for r in rows if r["i"] == I_EX][0]
    eu, ep, ec = (np.array([r[k] for r in rows]) for k in ("eu", "ep", "ec"))
    worst = rows[int(np.argmax(eu))]
    n = len(rows)
    lines = [
        ("case", "ammonia synthesis (CATKINAS curve example; same inputs as regression T7)",
         "T=673 K; P(H2:N2:NH3)=75:25:1 bar; E_N=%.2f eV (point %d of 401)" % (E1[I_EX], I_EX)),
        ("step", "H2 + 2* <-> 2H*", "step 1 (dissociative H2 adsorption)"),
        ("one_minus_z_step1", "%.6e" % ex["omz"], "reversibility of step 1 from the double-precision solution"),
        ("max_scaled_residual_double", "%.3e" % ex["res"], "Newton converged (criterion 1e-11)"),
        ("r1_unprojected", "%.16e" % ex["r1u"], "s^-1 site^-1; R_f*(1-z) from the converged double solution"),
        ("r1_projected", "%.16e" % ex["r1p"], "s^-1 site^-1; after weighted flux projection"),
        ("r1_mpmath_reference", "%.16e" % ex["r1h"], "s^-1 site^-1; precision='high' (mpmath; 60 digits)"),
        ("r1_CATKINAS_1000digit", "%.16e" % ex["r1c"], "s^-1 site^-1; independent reference (1000-digit arithmetic)"),
        ("relerr_unprojected_vs_mpmath", "%.3e" % ex["eu"], ""),
        ("relerr_projected_vs_mpmath", "%.3e" % ex["ep"], ""),
        ("relerr_mpmath_vs_CATKINAS", "%.3e" % ex["ec"], "floor set by the precision of the stored input constants"),
        ("H_balance_error_unprojected", "%.3e" % ex["hu"], "|2*r1/(3*r5) - 1|"),
        ("H_balance_error_projected", "%.3e" % ex["hp"], ""),
        ("all_%d_points_median_relerr_unprojected" % n, "%.2e" % np.median(eu),
         "%d converged points with 1e-12 < 1-z(step1) < 1e-6 (full table: flux_projection_ammonia_401.csv)" % n),
        ("all_%d_points_max_relerr_unprojected" % n, "%.2e" % eu.max(),
         "at E_N=%.2f eV (1-z = %.1e)" % (worst["e"], worst["omz"])),
        ("all_%d_points_median_relerr_projected" % n, "%.2e" % np.median(ep), ""),
        ("all_%d_points_max_relerr_projected" % n, "%.2e" % ep.max(), ""),
        ("all_%d_points_range_relerr_mpmath_vs_CATKINAS" % n, "%.1e to %.1e" % (ec.min(), ec.max()), ""),
    ]
    with open(os.path.join(HERE, "flux_projection_example_E_N-0.41.csv"), "w", encoding="utf-8") as fh:
        fh.write("quantity,value,unit_or_note\n")
        for q, v, u in lines:
            fh.write("%s,%s,%s\n" % (q, v, u))
    for q, v, _ in lines[2:]:
        print("  %-46s %s" % (q, v))


def constants():
    """表注 a)：k_BT 与 A 从 kf 反解；两步相减消去前因子，取全部步对的中位数。"""
    kts = []
    for i in range(Ean.shape[0]):
        for a, b in itertools.combinations(range(5), 2):
            dE = Ean[i, a] - Ean[i, b]
            if abs(dE) > 0.05 and KF[i, a] > 0 and KF[i, b] > 0:
                kts.append(-dE / (np.log(KF[i, a]) - np.log(KF[i, b])))
    kts = np.array(kts)
    kt_fit = float(np.median(kts))
    a_fit = float(np.median(KF[KF > 0] * np.exp(Ean[KF > 0] / kt_fit)))
    lines = ["k_BT  typed %.15g   recovered from kf %.15g (%d pairs, relative spread %.1e)  rel. diff %.2e"
             % (KT_CATKINAS, kt_fit, len(kts), np.std(kts) / kt_fit, kt_fit / KT_CATKINAS - 1),
             "A     typed %.15g   recovered from kf %.15g  rel. diff %.2e" % (A_PRE, a_fit, a_fit / A_PRE - 1)]

    def r1(kT, A):
        e = en(I_EX, A)
        g = steady_state(MECH, e, state=dict(T_K=kT / K_B_EV), p_gas=P, tol=1e-12, precision="double",
                         strict_energy=False)
        r = steady_state(MECH, e, state=dict(T_K=kT / K_B_EV), p_gas=P, tol=1e-12, precision="high", dps=60,
                         theta_guess=dict(g.theta), ladder=("newton",), strict_energy=False)
        return r.rate_net[0], r.rate_net[4]

    for tag, kT, A in (("typed constants (TABLE S6a)", KT_CATKINAS, A_PRE), ("constants recovered from kf", kt_fit, a_fit),
                       ("only k_BT recovered", kt_fit, A_PRE), ("only A recovered", KT_CATKINAS, a_fit)):
        a, b = r1(kT, A)
        lines.append("%-28s r1 = %.16e  rel. dev. from CATKINAS %.3e   r5 %.3e"
                     % (tag, a, abs(a / RNET[I_EX, 0] - 1), abs(b / RNET[I_EX, 4] - 1)))
    text = "\n".join(lines) + "\n"
    with open(os.path.join(HERE, "constants_check.log"), "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text, end="")


if __name__ == "__main__":
    example(projection())
    constants()

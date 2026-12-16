# -*- coding: utf-8 -*-
r"""FIG. S1：1 − z 的精度（SI S3，TABLES S4、S5）。
(a) 双精度下 1 − z 的三种算法对真值的相对误差；(b) 高精度解随有效位数收敛（E_N = +2.00 eV）。

产出（写在本目录）：
  figS1a_cancellation.dat  true_1mz  relerr_naive  relerr_expm1_exact  relerr_expm1_abs1e-16   （65 点）
  figS1b_dps.dat           dps  r_net_5  rel_dev_from_reference；表头记参考值与双精度偏差     （6 点）

    python paper/jcp/figS1/make_figS1.py          # 约 10 秒
"""
import os
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from _common import A_PRE_CATKINAS, KT_CATKINAS, NH3_P, NH3_TEXT, T_NOM_CATKINAS, t_eq   # noqa: E402

import mpmath as mp                                    # noqa: E402
import numpy as np                                     # noqa: E402

import refdata                                         # noqa: E402
import kinstep.drivers                                 # noqa: E402,F401
from kinstep import mech as M                          # noqa: E402
from kinstep.analyze import energetics_from_arrays     # noqa: E402
from kinstep.hp import steady_state_hp                 # noqa: E402
from kinstep.solve import steady_state                 # noqa: E402

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))


def panel_a():
    """朴素相减 / expm1（ln z 精确）/ expm1（ln z 带 1e-16 绝对误差），对 60 位真值。"""
    mp.mp.dps = 60
    t_true = np.logspace(-2, -18, 65)
    naive, em1, em1_abs = [], [], []
    for t in t_true:
        lnz_exact = mp.log(mp.mpf(1) - mp.mpf(float(t)))
        lz = float(lnz_exact)                            # double 存得下的 ln z
        lz_pert = float(lnz_exact + mp.mpf("1e-16"))     # ln z 带 1e-16 绝对误差
        naive.append(abs((1.0 - np.exp(lz)) / t - 1.0))
        em1.append(abs((-np.expm1(lz)) / t - 1.0))
        em1_abs.append(abs((-np.expm1(lz_pert)) / t - 1.0))
    np.savetxt(os.path.join(HERE, "figS1a_cancellation.dat"), np.column_stack([t_true, naive, em1, em1_abs]),
               header="true_1mz  relerr_naive  relerr_expm1_exact  relerr_expm1_abs1e-16")
    print("  (a) naive worst %.2e; expm1 with exact ln z max %.1e" % (max(naive), max(em1)))


def panel_b():
    """合成氨 E_N = +2.00 eV（CATKINAS 例题第 401 点），任意精度解随 dps 的收敛；回归 T11 的同一算例。"""
    d, _ = refdata.catkinas_vars("curve")
    Ean, G0n, RNET = (np.asarray(d[k]) for k in ("Ean", "G0n", "Rnet"))
    mech = M.from_text(NH3_TEXT)
    i = 400
    ref = float(RNET[i, 4])
    rd = steady_state(mech, energetics_from_arrays(mech, Ean[i], G0n[i], A_pre=A_PRE_CATKINAS),
                      state=dict(T_K=t_eq()), p_gas=NH3_P, tol=1e-12, strict_energy=False, precision="double")
    dbl_dev = abs(float(rd.rate_net[4]) / ref - 1.0)
    dps_list = [20, 30, 40, 50, 60, 80]
    rvals = []
    for dps in dps_list:
        rh = steady_state_hp(mech, Ean[i], G0n[i], T_NOM_CATKINAS, p_gas=NH3_P, A_pre=A_PRE_CATKINAS,
                             kT_eV=KT_CATKINAS, dps=dps, theta_guess=dict(rd.theta))
        rvals.append(float(rh.rate_net[4]))
    dev = np.abs(np.asarray(rvals) / ref - 1.0)
    np.savetxt(os.path.join(HERE, "figS1b_dps.dat"), np.column_stack([dps_list, rvals, dev]),
               header="dps  r_net_5  rel_dev_from_reference  (reference %.12e  double_dev %.12e)" % (ref, dbl_dev))
    for k, v, e in zip(dps_list, rvals, dev):
        print("  (b) dps %2d  r = %+.10e  dev %.2e" % (k, v, e))
    print("  (b) double precision dev %.2e" % dbl_dev)


if __name__ == "__main__":
    panel_a()
    panel_b()

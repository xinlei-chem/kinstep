# -*- coding: utf-8 -*-
r"""FIG. S3：超声催化的温度分布平均，乙烷脱氢在 热点分数 × 热点温度 上的工况图（SI S9）。

产出（写在本目录）：
  figS3_sono.npz   f, T_hot, rate, ratio, sel（24 × 32 网格）
  figS3_sono.csv   长表：热点分数, 热点温度, 乙烯生成速率, ⟨r(T)⟩/r(⟨T⟩), 乙烯选择性
                   第一行列名，第二行单位；空单元格是该点没有定义的量（不是 0）

ratio 是加权速率与平均温度下速率之比；后者恰为 0 时比值没有定义，后者反号时比值为负。

    python paper/jcp/figS3/make_figS3.py           # 约 5 分钟
"""
import csv
import os
import sys
import time
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import _common                                                   # noqa: E402,F401

import numpy as np                                               # noqa: E402

import kinstep.drivers                                           # noqa: E402,F401
from kinstep import mech as M                                    # noqa: E402
from kinstep.analyze import energetics_from_arrays               # noqa: E402
from kinstep.driver import DriverStack, make_driver              # noqa: E402
from kinstep.solve import steady_state, steady_state_multi       # noqa: E402

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
NX, NY = 32, 24
T_BULK = 350.0


def main():
    mech = M.from_text("C2H6 + 2* <-> C2H5* + H*\nC2H5* + * -> C2H4* + H*\nC2H4* -> C2H4 + *\n"
                       "C2H5* -> C2H5 + *\n2H* -> H2 + 2*\n")
    en = energetics_from_arrays(mech, np.array([0.55, 1.95, 0.60, 0.85, 0.70]),
                                np.array([-0.20, 0.35, 0.25, 0.40, -0.30]))
    PG = {"C2H6": 1.0, "C2H4": 1e-8, "C2H5": 1e-8, "H2": 1e-6}
    DS = DriverStack([make_driver("sono")])
    FH = np.logspace(-5.0, -2.0, NX)
    TH = np.linspace(1500.0, 6000.0, NY)
    RATE, RATIO, SEL = (np.full((NY, NX), np.nan) for _ in range(3))
    bad = []
    for j, Th in enumerate(TH):
        for i, f in enumerate(FH):
            try:
                rm = steady_state_multi(mech, en, dict(T_K=T_BULK, hotspot_T_K=float(Th), hotspot_fraction=float(f)),
                                        DS, p_gas=PG, tol=1e-12, strict_energy=False)
                ra = steady_state(mech, en, state=dict(T_K=float(f * Th + (1.0 - f) * T_BULK)), p_gas=PG,
                                  tol=1e-12, strict_energy=False)
            except Exception as e:                    # noqa: BLE001
                bad.append(("%.3e" % f, float(Th), type(e).__name__))
                continue
            r_c2h4, r_c2h5 = rm.rate_net[2], rm.rate_net[3]      # C2H4 脱附、C2H5 脱附（竞争）
            RATE[j, i] = r_c2h4
            if ra.rate_net[2] != 0:
                RATIO[j, i] = r_c2h4 / ra.rate_net[2]
            tot = abs(r_c2h4) + abs(r_c2h5)
            if tot > 0:
                SEL[j, i] = abs(r_c2h4) / tot
    if bad:
        print("  %d conditions raised and are left undefined: %s" % (len(bad), bad[:10]))
    np.savez_compressed(os.path.join(HERE, "figS3_sono.npz"), f=FH, T_hot=TH, rate=RATE, ratio=RATIO, sel=SEL)
    with open(os.path.join(HERE, "figS3_sono.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["hot-spot fraction", "T_hot", "C2H4 formation rate", "<r(T)>/r(<T>)", "selectivity to C2H4"])
        w.writerow(["", "K", "s^-1 site^-1", "", ""])
        for j in range(NY):
            for i in range(NX):
                w.writerow(["%.6e" % FH[i], "%.6e" % TH[j]]
                           + ["" if not np.isfinite(c[j, i]) else "%.6e" % c[j, i] for c in (RATE, RATIO, SEL)])
    A = np.abs(RATIO)
    print("  |<r(T)>/r(<T>)| from %.2e to %.2e; %d negative, %d undefined; selectivity %.3f-%.3f"
          % (np.nanmin(A), np.nanmax(A), int(np.sum(RATIO < 0)), int(np.isnan(RATIO).sum()),
             np.nanmin(SEL), np.nanmax(SEL)))


if __name__ == "__main__":
    t0 = time.time()
    main()
    print("  %.0f s" % (time.time() - t0))

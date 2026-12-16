# -*- coding: utf-8 -*-
r"""FIG. S2：超声催化的温度分布平均（SI S9，TABLES S14、S15 的同一算例）。
乙烷脱氢，主体 350 K、热点 5000 K、势垒 1.95 eV：加权速率 ⟨r(T)⟩ 与平均温度下的速率 r(⟨T⟩)
随热点分数的变化。

产出（写在本目录）：
  figS2_sono.dat   hotspot_fraction  rate_weighted  rate_at_mean_T   （29 点，s^-1 site^-1）

    python paper/jcp/figS2/make_figS2.py          # 约 5 秒
"""
import os
import sys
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


def main():
    m = M.from_text("C2H6 + 2* <-> C2H5* + H*\nC2H5* + * -> C2H4* + H*\nC2H4* -> C2H4 + *\n"
                    "C2H5* -> C2H5 + *\n2H* -> H2 + 2*\n")
    en = energetics_from_arrays(m, np.array([0.55, 1.95, 0.60, 0.85, 0.70]),
                                np.array([-0.20, 0.35, 0.25, 0.40, -0.30]))
    PG = {"C2H6": 1.0, "C2H4": 1e-8, "C2H5": 1e-8, "H2": 1e-6}
    DS = DriverStack([make_driver("sono")])
    fr = np.logspace(-30, -2, 29)
    rw, ra = [], []
    for f in fr:
        r = steady_state_multi(m, en, dict(T_K=350.0, hotspot_T_K=5000.0, hotspot_fraction=f), DS,
                               p_gas=PG, tol=1e-12, strict_energy=False)
        rw.append(abs(r.rate_net[2]))
        rr = steady_state(m, en, state=dict(T_K=f * 5000.0 + (1 - f) * 350.0), p_gas=PG, tol=1e-12, strict_energy=False)
        ra.append(abs(rr.rate_net[2]))
    rw, ra = np.array(rw), np.array(ra)
    np.savetxt(os.path.join(HERE, "figS2_sono.dat"), np.column_stack([fr, rw, ra]),
               header="hotspot_fraction  rate_weighted  rate_at_mean_T")
    # 两种贡献相等的热点分数 f* = r_bulk / r_hot（低分数端是主体速率，高分数端斜率给出 r_hot）
    print("  f* = r_bulk / r_hot = %.4e; ratio at f = 1e-10: %.3e" % (ra[0] / (rw[-1] / fr[-1]), rw[20] / ra[20]))


if __name__ == "__main__":
    main()

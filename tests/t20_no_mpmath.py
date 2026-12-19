# -*- coding: utf-8 -*-
r"""T20 验证：没装 mpmath 时，需要高精度的求解必须报错，不能悄悄退回 double。

本脚本先把 mpmath 屏蔽掉（`sys.modules["mpmath"] = None` 让 `import mpmath` 抛 ImportError），
再导入 kinstep，模拟只装了 numpy + scipy 的环境。所以有没有真装 mpmath，本套都照跑。

① precision='high'：抛 HighPrecisionUnavailable，信息里写明 pip install mpmath。
② precision='auto' 且通量投影相对改动超过阈值：同样报错。
③ 不需要高精度时照常能跑：'double' 不碰 mpmath；'auto' 判定 double 够用就直接返回。
④ 扫描遇到它整个停下，不把它当成"该点没收敛"吞掉。
"""
import sys
import warnings
from types import SimpleNamespace

sys.modules["mpmath"] = None            # 必须在导入 kinstep 之前
import numpy as np                      # noqa: E402

import _root  # noqa: F401,E402
warnings.filterwarnings("ignore")

from kinstep import mech as M                                    # noqa: E402
from kinstep import hp                                           # noqa: E402
from kinstep.analyze import energetics_from_arrays               # noqa: E402
from kinstep.driver import DriverStack, make_driver              # noqa: E402
from kinstep.hp import HighPrecisionUnavailable                  # noqa: E402
from kinstep.scaling import from_table                           # noqa: E402
from kinstep.scan import scan                                    # noqa: E402
from kinstep.solve import steady_state                           # noqa: E402
import kinstep.drivers                                           # noqa: F401,E402

fail = []


def ok(tag, cond, extra=""):
    print("   %-56s %s %s" % (tag, "✓" if cond else "❌", extra))
    if not cond:
        fail.append(tag)


def expect_hpu(tag, fn):
    try:
        fn()
    except HighPrecisionUnavailable as e:
        ok(tag, "pip install mpmath" in str(e), "（%s）" % str(e).splitlines()[0][:50])
        return
    except Exception as e:
        ok(tag, False, "报了别的错 %r" % e)
        return
    ok(tag, False, "没报错")


ok("mpmath 已屏蔽：hp.available() 为 False", not hp.available())

# 吸附准平衡 + 慢的表面步：Ga2 = 1.5 eV 时吸附步 1−z ~ 1e-25，double 给不出
MECH = M.from_text("Sp_A + * <-> Sp_A*\nSp_A* -> Sp_B + *\n",
                   species_formula={"A": "C2H4O", "B": "C2H4O"})
KW = dict(state=dict(T_K=300.0), p_gas={"A": 1.0, "B": 1e-6}, tol=1e-12, strict_energy=False)


def en(Ga2):
    return energetics_from_arrays(MECH, np.array([0.05, Ga2]), np.array([-0.20, -0.40]))


print("\n══ ① precision='high' ══")
expect_hpu("准平衡算例", lambda: steady_state(MECH, en(0.6), precision="high", **KW))
her = M.from_text("H+ + e- + * <-> H*  {beta_ct: 0.5}\n"
                  "H* + H+ + e- -> H2 + *  {beta_ct: 0.5}\n")
enH = energetics_from_arrays(her, np.array([0.45, 0.60]), np.array([-0.10, -0.30]))
el = DriverStack([make_driver("electro", U_ref="SHE", gamma_site=2.2e-5)])
expect_hpu("电化学算例（HER, U=-0.20 V）",
           lambda: steady_state(her, enH, state=dict(T_K=298.15, U_elec=-0.20), driver=el,
                                p_gas={"H2": 1.0}, c_liq={"H+": 1.0}, tol=1e-12,
                                precision="high", strict_energy=False))

print("\n══ ② precision='auto' 判定 double 不够 ══")
# A reversible step can run backwards (z > 1) or reach equilibrium (z = 1).
probe = SimpleNamespace(zrev=np.array([2.0, 1.0, np.nextafter(1.0, 0.0)]),
                        flux_fix=1e-6, residual_full=np.array([-1e-11]))
ok("双判据恰等于阈值时保持 double", hp.needs_high_precision(probe) == (False, []))
probe.residual_full[0] = -2e-11
ok("完整残差单独超限时升级", hp.needs_high_precision(probe)[0])
probe.flux_fix = 2e-6
ok("两项都超限时分别记录原因", len(hp.needs_high_precision(probe)[1]) == 2)
expect_hpu("Ga2=1.5 eV（通量投影改动超限）",
           lambda: steady_state(MECH, en(1.5), precision="auto", **KW))

print("\n══ ③ 不需要高精度时照常能跑 ══")
r = steady_state(MECH, en(1.5), precision="double", **KW)
ok("'double'：收敛且是 double 结果", r.converged and r.precision == "double")
r = steady_state(MECH, en(0.6), precision="auto", **KW)
ok("'auto' + double 够用（Ga2=0.6）：收敛且没升级", r.converged and r.precision == "double")

print("\n══ ④ 扫描整个停下，不吞成该点不收敛 ══")
sc = from_table(MECH, {1: dict(bep=(0.0, 0.05), scale=(0.0, -0.20)),
                       2: dict(bep=(1.0, 1.9), scale=(1.0, -1.9))},   # Ga2 = E_d
                desc_names=["E_d"])
expect_hpu("scan(precision='auto') 扫到 Ga2=1.5",
           lambda: scan(MECH, sc, dict(T_K=300.0), [np.array([0.6, 1.5])],
                        p_gas={"A": 1.0, "B": 1e-6}, precision="auto"))

print("\n%s" % ("✅ T20 全部通过" if not fail else "❌ 失败：%s" % fail))
sys.exit(1 if fail else 0)

# -*- coding: utf-8 -*-
r"""T18 验证：逐步给活化焓/活化熵（Ha_fwd + Sa_fwd）、反应焓/反应熵（dH_rxn + dS_rxn）。

## 为什么要这一项

变温动力学测到的是表观活化能和表观指前因子。指前因子里藏着活化熵：
k = (k_BT/h)·exp(ΔS‡/k_B)·exp(−ΔH‡/k_BT)。只给一个 Ga_fwd 时，
它在每个温度下都被当成同一个数，等于默认 ΔS‡ = 0，
算不出"指前因子随电位变"这类现象，也无法和变温实验逐温度对照。

## 验什么（全部用手写公式当真值，不依赖任何外部数据）

① 公式逐位对：两个温度下 kf、Keq 与 (k_BT/h)·exp(−(H−TS)/k_BT)、exp(−(ΔH−TΔS)/k_BT) 一致。
② 熵为 0 时与只给 Ga_fwd/dG_rxn **逐位相同**，速率常数和稳态解都是。
③ 控速步加活化熵 S，速率乘 exp(S/k_B)（控速步 X≈1，覆盖度不受影响）。
④ 不随温度变的熵只改指前因子，不改表观活化能；DRC 在带熵的输入上照常满足求和规则。
⑤ 高精度后端（mpmath）收到的是当前温度下的 G = H − TS，与 double 结果一致。
⑥ 电化学 + 高精度：高精度后端必须用加了电位修正的能量（driver 修正），与 double 一致。
⑦ 输入互斥与配对：Ga_fwd 与 Ha_fwd 不能同给；Ha_fwd 必须配 Sa_fwd；TOML 能读这几个键。
⑧ 来源闸：Sa_fwd 是能量类，标 llm_suggested 的值必须被拒绝。
"""
import os
import sys
import tempfile
import warnings

import numpy as np

import _root  # noqa: F401
warnings.filterwarnings("ignore")

from kinstep import mech as M
from kinstep.analyze import drc, energetics_from_arrays
from kinstep.driver import DriverStack, make_driver
from kinstep.provenance import UnverifiedDataError, Val
from kinstep.rates import Energetics, RateModelError, rate_constants
from kinstep.solve import steady_state
from kinstep.units import H_PLANCK, K_B, K_B_EV
import kinstep.drivers  # noqa: F401

fail = []


def chk(tag, got, want, tol):
    dev = abs(got - want) if want == 0 else abs(got / want - 1.0)
    ok = dev <= tol
    print("   %-52s %-16s 偏差 %.3e  %s" % (tag, "%.10g" % got, dev, "✓" if ok else "❌"))
    if not ok:
        fail.append(tag)


def expect_error(tag, fn, exc):
    try:
        fn()
    except exc as e:
        print("   %-52s 报错 ✓（%s）" % (tag, str(e).splitlines()[0][:40]))
        return
    except Exception as e:                      # 报错了，但类型不对
        print("   %-52s 报了别的错 ❌ %r" % (tag, e))
        fail.append(tag)
        return
    print("   %-52s 没报错 ❌" % tag)
    fail.append(tag)


# 两步：吸附准平衡 + 不可逆表面异构化控速（A、B 是同分异构体 C2H4O）
FORMULA = {"A": "C2H4O", "B": "C2H4O"}
MECH = M.from_text("Sp_A + * <-> Sp_A*\nSp_A* -> Sp_B + *\n", species_formula=FORMULA)
HA = np.array([0.30, 1.00])
SA = np.array([0.0, 1.0e-4])            # eV/K；第 2 步活化熵 ≈ 9.6 J/(mol·K)
DH = np.array([-0.20, -0.40])
DS = np.array([-5.0e-4, 0.0])           # 吸附熵为负（气相分子失去平动）
PG = {"A": 1.0, "B": 1e-6}             # 前缀 Sp_ 只在机理文本里用，物种名是 A、B


def en_hs(Sa, dS):
    return Energetics(MECH, {
        1: dict(Ha_fwd=HA[0], Sa_fwd=Sa[0], dH_rxn=DH[0], dS_rxn=dS[0]),
        2: dict(Ha_fwd=HA[1], Sa_fwd=Sa[1], dH_rxn=DH[1], dS_rxn=dS[1]),
    })


def solve(en, T, **kw):
    return steady_state(MECH, en, state=dict(T_K=T), p_gas=PG, tol=1e-12,
                        strict_energy=False, **kw)


print("══ ① 公式逐位对（两个温度）══")
en = en_hs(SA, DS)
for T in (300.0, 600.0):
    kT = K_B_EV * T
    rc = rate_constants(en, T, strict_energy=False)
    for s in range(2):
        kf_true = K_B * T / H_PLANCK * np.exp(-(HA[s] - T * SA[s]) / kT)
        K_true = np.exp(-(DH[s] - T * DS[s]) / kT)
        chk("T=%g 第%d步 kf" % (T, s + 1), rc.kf[s], kf_true, 1e-13)
        chk("T=%g 第%d步 Keq" % (T, s + 1), rc.Keq[s], K_true, 1e-13)

print("\n══ ② 熵为 0 时与只给 G 逐位相同 ══")
en0 = en_hs(np.zeros(2), np.zeros(2))
enG = energetics_from_arrays(MECH, HA, DH)
for T in (300.0, 600.0):
    a, b = rate_constants(en0, T, strict_energy=False), rate_constants(enG, T, strict_energy=False)
    same = np.array_equal(a.kf, b.kf) and np.array_equal(a.Keq, b.Keq)
    print("   T=%g  kf、Keq 逐位相同：%s" % (T, "✓" if same else "❌"))
    if not same:
        fail.append("熵为 0 不逐位相同 T=%g" % T)
r0, rG = solve(en0, 500.0), solve(enG, 500.0)
same = np.array_equal(r0.rate_net, rG.rate_net)
print("   T=500 稳态净速率逐位相同：%s" % ("✓" if same else "❌"))
if not same:
    fail.append("熵为 0 稳态不逐位相同")

print("\n══ ③ 控速步的活化熵把速率乘 exp(S/k_B) ══")
S2 = 1.0e-4
rS = solve(en_hs(np.array([0.0, S2]), np.zeros(2)), 500.0)
chk("r(S)/r(0)", rS.rate_net[1] / r0.rate_net[1], np.exp(S2 / K_B_EV), 1e-5)

print("\n══ ④ 常数熵不改表观活化能；DRC 求和规则照常成立 ══")
st = dict(T_K=500.0)
dS_ = drc(MECH, en_hs(np.array([0.0, S2]), np.zeros(2)), st, p_gas=PG, delta=1e-3)
d0_ = drc(MECH, en0, st, p_gas=PG, delta=1e-3)
chk("Ea_app(有熵) − Ea_app(无熵)  [eV]", dS_.Ea_app[1] - d0_.Ea_app[1], 0.0, 1e-6)
chk("带熵 Σ X_B", float(dS_.sum_B[1]), 1.0, 1e-6)

print("\n══ ⑤ 高精度后端收到 G = H − TS ══")
try:
    import mpmath  # noqa: F401
    have_mp = True
except ImportError:
    have_mp = False
    print("   ⊘ 没装 mpmath，跳过 ⑤⑥")
if have_mp:
    enS = en_hs(SA, DS)
    rd, rh = solve(enS, 500.0), solve(enS, 500.0, precision="high")
    chk("high/double 净速率", rh.rate_net[1] / rd.rate_net[1], 1.0, 1e-8)

    print("\n══ ⑥ 电化学 + 高精度：电位修正必须进到高精度后端 ══")
    her = M.from_text("H+ + e- + * <-> H*  {beta_ct: 0.5}\n"
                      "H* + H+ + e- -> H2 + *  {beta_ct: 0.5}\n")
    enH = energetics_from_arrays(her, np.array([0.45, 0.60]), np.array([-0.10, -0.30]))
    el = DriverStack([make_driver("electro", U_ref="SHE", gamma_site=2.2e-5)])
    for U in (-0.20, 0.0):
        kw = dict(state=dict(T_K=298.15, U_elec=U), driver=el, p_gas={"H2": 1.0},
                  c_liq={"H+": 1.0}, tol=1e-12, strict_energy=False)
        jd = steady_state(her, enH, **kw).obs["j_curr"]
        jh = steady_state(her, enH, precision="high", **kw).obs["j_curr"]
        chk("U=%+.2f V  j(high)/j(double)" % U, jh / jd, 1.0, 1e-8)

print("\n══ ⑦ 输入互斥与配对 ══")
expect_error("Ga_fwd 与 Ha_fwd 同给",
             lambda: Energetics(MECH, {1: dict(Ga_fwd=0.3, Ha_fwd=0.3, Sa_fwd=0.0, dG_rxn=-0.2),
                                       2: dict(Ga_fwd=1.0, dG_rxn=-0.4)}), RateModelError)
expect_error("Ha_fwd 不配 Sa_fwd",
             lambda: Energetics(MECH, {1: dict(Ha_fwd=0.3, dG_rxn=-0.2),
                                       2: dict(Ga_fwd=1.0, dG_rxn=-0.4)}), RateModelError)
expect_error("dS_rxn 不配 dH_rxn",
             lambda: Energetics(MECH, {1: dict(Ga_fwd=0.3, dG_rxn=-0.2, dS_rxn=-5e-4),
                                       2: dict(Ga_fwd=1.0, dG_rxn=-0.4)}), RateModelError)
toml = ("[mechanism]\ntext = '''\nSp_A + * <-> Sp_A*\nSp_A* -> Sp_B + *\n'''\n"
        "species_formula = { A = \"C2H4O\", B = \"C2H4O\" }\n"
        "[conditions]\nT_K = 500.0\np_gas = { A = 1.0, B = 1e-6 }\n"
        "[[steps]]\nHa_fwd = 0.30\nSa_fwd = 0.0\ndH_rxn = -0.20\ndS_rxn = -5.0e-4\n"
        "[[steps]]\nHa_fwd = 1.00\nSa_fwd = 1.0e-4\ndH_rxn = -0.40\ndS_rxn = 0.0\n")
from kinstep import inputs
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "hs.kinstep.toml")
    with open(p, "w") as f:
        f.write(toml)
    spec = inputs.load(p)
rT = rate_constants(spec.energetics, 600.0, strict_energy=False)
chk("TOML 读入后 T=600 第2步 kf", rT.kf[1],
    K_B * 600.0 / H_PLANCK * np.exp(-(1.00 - 600.0 * 1.0e-4) / (K_B_EV * 600.0)), 1e-13)

print("\n══ ⑧ 来源闸：熵也是能量类 ══")
expect_error("Sa_fwd 标 llm_suggested",
             lambda: rate_constants(Energetics(MECH, {
                 1: dict(Ga_fwd=Val(0.3, "user_given"), dG_rxn=Val(-0.2, "user_given")),
                 2: dict(Ha_fwd=Val(1.0, "user_given"), Sa_fwd=Val(1e-4, "llm_suggested"),
                         dG_rxn=Val(-0.4, "user_given"))}), 500.0), UnverifiedDataError)

print("\n" + "═" * 56)
if fail:
    print("  ❌ 失败 %d 项：%s" % (len(fail), "；".join(fail)))
    sys.exit(1)
print("  ✓ T18 全部通过：焓熵公式、零熵归一、控速步熵因子、表观活化能、高精度、输入闸")

# -*- coding: utf-8 -*-
r"""T19 验证：法拉第导纳谱 Y_F(ω, U)（`analyze.faradaic_admittance`）。

## 为什么要这一项

交流伏安、阻抗、方波傅里叶导纳伏安测到的是**频率 × 电位**的导纳谱。
微动力学若只给稳态 j(U)，与这类实验只能比一个数（极化曲线斜率）；
在稳态解处把 dθ/dt = f(θ, U)、j = g(θ, U) 线性化，就得到整张谱：

    Y_F(ω) = ∂g/∂U + (∂g/∂θ)·(iω·I − ∂f/∂θ)⁻¹·(∂f/∂U)

吸附中间体的弛豫在谱上表现为一段"赝电容"，它的频率位置就是机理的指纹。

## 验什么（两条真值都与被测的线性化**互相独立**）

① 低频极限：Y_F(ω→0) 必须等于**逐点重解稳态**得到的 dj/dU（与导纳的推导无关）。
② 高频极限：Y_F(ω→∞) 等于覆盖度冻结时的 ∂g/∂U，虚部趋于 0。
③ 时域对照：用已有的瞬态求解器加一个小正弦电位 U0 + a·sin(ωt)，
   把电流投影到 sin/cos 上得到实部、虚部，与 Y_F(ω) 比（三个频率，跨过弛豫频率）。
④ 符号：阴极区（HER）电位往负走电流更负 ⇒ 低频 Re Y > 0；阳极区同号。
"""
import sys
import warnings

import numpy as np

import _root  # noqa: F401
warnings.filterwarnings("ignore")

from kinstep import mech as M
from kinstep.analyze import energetics_from_arrays, faradaic_admittance
from kinstep.driver import DriverStack, make_driver
from kinstep.solve import Custom, steady_state, transient
import kinstep.drivers  # noqa: F401

fail = []


def chk(tag, got, want, tol):
    dev = abs(got - want) / max(abs(want), 1e-300)
    ok = dev <= tol
    print("   %-46s %-26s 偏差 %.3e  %s" % (tag, "%.8g%+.8gi" % (got.real, got.imag)
                                        if np.iscomplexobj(got) else "%.10g" % got,
                                        dev, "✓" if ok else "❌"))
    if not ok:
        fail.append(tag)


# Volmer–Heyrovsky–Tafel：H* 的吸附弛豫给出一段赝电容
HER = M.from_text("H+ + e- + * <-> H*          {beta_ct: 0.5}\n"
                  "H* + H+ + e- <-> H2 + *     {beta_ct: 0.5}\n"
                  "2H* <-> H2 + 2*\n")
EN = energetics_from_arrays(HER, np.array([0.45, 0.60, 0.75]), np.array([-0.10, -0.30, -0.20]))
EL = DriverStack([make_driver("electro", U_ref="SHE", gamma_site=2.2e-5)])
KW = dict(driver=EL, p_gas={"H2": 1.0}, c_liq={"H+": 1.0})
T = 298.15
U0 = -0.10


def j_ss(U):
    r = steady_state(HER, EN, state=dict(T_K=T, U_elec=U), tol=1e-13, strict_energy=False, **KW)
    assert r.converged
    return r.obs["j_curr"], r


j0, base = j_ss(U0)
st = dict(T_K=T, U_elec=U0)
res = faradaic_admittance(HER, EN, st, freqs_Hz=[1e-6], base=base, strict_energy=False, **KW)
tau = float(np.max(res.tau))
print("   稳态 j = %.6e A/m²，θ_H = %.4f，最慢弛豫时间 τ = %.4e s" % (j0, base.theta["H*"], tau))

print("\n══ ① 低频极限 = 逐点重解稳态的 dj/dU ══")
dU = 1e-5
dj = (j_ss(U0 + dU)[0] - j_ss(U0 - dU)[0]) / (2 * dU)
chk("Y(ω→0) 实部 vs dj/dU", res.Y0.real, dj, 1e-6)
chk("Y(f=1e-6 Hz) vs dj/dU", res.Y[0], dj, 1e-6)

print("\n══ ② 高频极限 = 覆盖度冻结的 ∂g/∂U ══")
hi = faradaic_admittance(HER, EN, st, freqs_Hz=[1e6 / tau], base=base, strict_energy=False, **KW)
chk("Y(f≫1/τ) vs Y_inf", hi.Y[0], hi.Y_inf, 1e-5)
print("   Y_inf = %.6e A m⁻² V⁻¹；Y0/Y_inf = %.4f（<1 说明吸附弛豫拖慢了低频响应）"
      % (hi.Y_inf, res.Y0.real / hi.Y_inf))

print("\n══ ③ 时域对照：小正弦电位 → 瞬态电流 → 傅里叶投影 ══")
a = 2e-4                                # V，远小于 k_BT/e ≈ 25.7 mV ⇒ 线性区
for fac in (0.1, 1.0, 10.0):
    f = fac / (2 * np.pi * tau)
    w = 2 * np.pi * f
    n_skip, n_win, n_pp = 8, 4, 256     # 先跑 8 个周期等瞬态过去，再取 4 个周期
    Tp = 1.0 / f
    t_eval = np.linspace(n_skip * Tp, (n_skip + n_win) * Tp, n_win * n_pp + 1)
    prot = Custom(lambda t: {"U_elec": U0 + a * np.sin(w * t)}, T_K=T)
    tr = transient(HER, EN, dict(base.theta), ((0.0, t_eval[-1])), protocol=prot,
                   t_eval=t_eval, rtol=1e-11, atol=1e-16, strict_energy=False, **KW)
    jt = np.asarray(tr.obs["j_curr"], float)[:-1] - j0
    tt = t_eval[:-1]
    Yt = (2.0 / a) * (np.mean(jt * np.sin(w * tt)) + 1j * np.mean(jt * np.cos(w * tt)))
    Ya = faradaic_admittance(HER, EN, st, freqs_Hz=[f], base=base, strict_energy=False, **KW).Y[0]
    chk("f = %.1f/(2πτ)  时域 vs 线性化" % fac, Yt, Ya, 2e-3)

print("\n══ ④ 符号 ══")
ok = res.Y0.real > 0
print("   阴极区低频 Re Y = %+.4e（应 > 0：电位越负电流越负）%s" % (res.Y0.real, "✓" if ok else "❌"))
if not ok:
    fail.append("阴极区 Re Y 符号")

print("\n" + "═" * 56)
if fail:
    print("  ❌ 失败 %d 项：%s" % (len(fail), "；".join(fail)))
    sys.exit(1)
print("  ✓ T19 全部通过：低频极限、高频极限、时域对照、符号")

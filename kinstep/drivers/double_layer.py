# -*- coding: utf-8 -*-
# KinSTEP - a modality-agnostic microkinetic solver.
# Copyright (C) 2026 The KinSTEP authors.
# This program is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later
# version.  It is distributed WITHOUT ANY WARRANTY; see the GNU General Public
# License (LICENSE) for details.
r"""[English] Coverage-dependent interfacial potential drop (Frumkin-type broadening) acting on
the interfacial charge-transfer steps only; the energies depend on the coverages, so the solver
iterates them to self-consistency.

(The commentary below is in Chinese: it records why each choice was made
and which measurement forced it.)

界面电势降随覆盖度变化（Frumkin 型等温线展宽）。

    Δφ = Σ_i c_i · θ_i                         （V；c_i 由工况参数 `dl_coeff_V` 给）
    对标了 nu_dl 的步：  ΔG += nu_dl · Δφ ,   Ga += beta_dl · nu_dl · Δφ

nu_dl 是该步正向穿过界面的元电荷数（氧化取正，与 electro 里 e⁻ 作产物时的 nu_elec 同号），
beta_dl 是这段电势降进势垒的份额，逐步给，不设全局默认。

★ 只作用在**跨界面的电荷转移步**上，纯化学步不动
  电荷在表面积累，改变的是 Helmholtz 层的电势降；电荷转移步感受到的有效电位因此是
  U − Δφ。纯化学步（如 O–O 成键）不穿过界面，它对覆盖度的依赖只走质量作用。
  若把 gθ 加到吸附物的化学势上（所有步都动），化学步的速率会随 θ 指数变化，
  J 对表面空穴的幂律级数（BiVO₄ 实测 1 与 3）就保不住了。

  与 Frumkin 等温线的关系：某步 * + h⁺ ⇌ h* 在 E_F = U 下平衡时
      U = U₀ + (k_BT/e)·ln[θ/(1−θ)] + c·θ ，即 Frumkin 参数 g = e·c。
  T21 用这个闭式解验收。

能量依赖覆盖度 ⇒ `needs_theta = True`，`steady_state` 会在外层把覆盖度迭代到自洽。
"""
import numpy as np

from ..driver import Driver, register_driver


@register_driver
class DoubleLayerDriver(Driver):
    driver_name = "double_layer"
    state_params = ("dl_coeff_V",)        # {表面物种: 每单位覆盖度的电势降 (V)}
    step_params = ("nu_dl", "beta_dl")
    owns_reserved = ("dl_coeff_V", "nu_dl", "beta_dl")
    needs_theta = True
    is_additive = True                    # 给定 θ 时对能量是线性加项
    provides = ("dphi_dl_V",)

    def _coeff(self, state):
        c = self.get_param(state, "dl_coeff_V", required=True)
        if not isinstance(c, dict) or not c:
            raise ValueError("dl_coeff_V 要写成 {表面物种: V/单位覆盖度}，例如 {'h*': 12.5}；收到 %r" % (c,))
        return {k: float(v) for k, v in c.items()}

    def dphi(self, state, theta):
        c = self._coeff(state)
        missing = [k for k in c if k not in theta]
        if missing:
            raise ValueError("dl_coeff_V 里的 %s 不是机理里的表面物种（有：%s）" % (missing, sorted(theta)))
        return float(sum(v * float(theta[k]) for k, v in c.items()))

    def modify_energies(self, mech, Ga_fwd, dG_rxn, state, theta=None):
        if theta is None:
            raise RuntimeError("double_layer 的能量依赖覆盖度，必须由 steady_state 在外层给 theta；"
                               "不能在 theta=None 下调用。")
        dp = self.dphi(state, theta)
        Ga = np.asarray(Ga_fwd, float).copy()
        dG = np.asarray(dG_rxn, float).copy()
        for sid, step in enumerate(mech.steps):
            nu = float(step.params.get("nu_dl", 0.0))
            if nu == 0.0:
                continue
            dG[sid] += nu * dp
            Ga[sid] += float(step.params["beta_dl"]) * nu * dp
        return Ga, dG

    def observables(self, mech, solution, state):
        th = solution.get("theta")
        return {"dphi_dl_V": self.dphi(state, th)} if th else {}

    def validate(self, mech):
        n = 0
        for sid, step in enumerate(mech.steps):
            if step.params.get("nu_dl"):
                n += 1
                if "beta_dl" not in step.params:
                    raise ValueError("第 %d 步标了 nu_dl 却没给 beta_dl（电势降进势垒的份额，逐步给）。" % (sid + 1))
                b = float(step.params["beta_dl"])
                if not 0.0 <= b <= 1.0:
                    raise ValueError("第 %d 步 beta_dl=%g 不在 [0,1]" % (sid + 1, b))
        if n == 0:
            raise ValueError("启用了 double_layer driver，但没有任何一步标了 nu_dl（跨界面的电荷数）。")

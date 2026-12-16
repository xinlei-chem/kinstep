# -*- coding: utf-8 -*-
r"""FIG. 2：与 CATKINAS 合成氨描述符扫描（401 个工况，673 K）的对照。

一次运行同时产出正文 III C、III E、IV C、TABLE III 与 SI TABLE S2、S2b、S7 用到的数，
保证这些地方引用的是同一次计算。

输入口径（正文 IV C）：KinSTEP 只取发表的标度关系与 BEP 系数，自由能由它们算出；
式 (13) 的气相熵校正由热化学数据算出（`entropy_offsets`，J/mol→eV 用 CATKINAS 的法拉第常数），
不读参考输出里的能量。扫描用 `scan()` 从中心向两侧续算，precision="auto"、60 位。

产出（写在本目录）：
  fig2_data.npz   E1, r_double, r_auto, ref, theta_auto, ref_y, hp（FIG. 2 a、b 的全部绘图列）
  numbers.json    上述各处引用的数，附运行环境与计时
  routes.log      仅 --routes：三种能量输入口径各自的 stage 4 工况数与偏差（SI TABLE S2）

    python paper/jcp/fig2/make_fig2.py            # 主运行，约 1 分钟
    python paper/jcp/fig2/make_fig2.py --routes   # SI TABLE S2 的三种口径
"""
import json
import os
import re
import resource
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from _common import (A_PRE_CATKINAS as A_PRE, NH3_P as P, NH3_TEXT, T_NOM_CATKINAS as T_NOM,   # noqa: E402
                     TESTS, env, t_eq)

import numpy as np                                     # noqa: E402

import refdata                                         # noqa: E402
import kinstep.drivers                                 # noqa: E402,F401
from kinstep import mech as M                          # noqa: E402
from kinstep.scaling import from_table                 # noqa: E402
from kinstep.scan import scan                          # noqa: E402
from kinstep.thermo import entropy_offsets             # noqa: E402
from kinstep.units import K_B_EV                       # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
MECH = M.from_text(NH3_TEXT)
T_EQ = t_eq()
TAB = {1: dict(bep=(0.54, 0.60), scale=(0.30, -0.68)),
       2: dict(bep=(0.78, 1.54), scale=(2.00, 0.00)),
       3: dict(bep=(0.26, 1.45), scale=(-0.15, -0.18)),
       4: dict(bep=(0.43, 1.66), scale=(-0.45, -0.45)),
       5: dict(bep=(0.31, 1.45), scale=(-0.85, 1.17))}
F_CATKINAS = 96485.2608
E1 = np.arange(-2.0, 2.0001, 0.01)
SURF = ["H*", "N*", "NH*", "NH2*"]


def scaling(off_Ga, off_dG):
    return from_table(MECH, TAB, desc_names=["E_N"], offset_Ga=off_Ga, offset_dG=off_dG)


def run_scan(sc, precision, omz_floor=None):
    t0 = time.perf_counter()
    r = scan(MECH, sc, dict(T_K=T_EQ), [E1], p_gas=P, A_pre=A_PRE, precision=precision, dps=60,
             omz_floor=omz_floor)
    return r, time.perf_counter() - t0


def rel(r, R):
    return np.abs(r.rate_of(-1) / R - 1.0)


def peak_rss_mb(who=resource.RUSAGE_SELF):
    return resource.getrusage(who).ru_maxrss / 1024.0          # Linux 上 ru_maxrss 的单位是 KiB


def flow_reactor():
    """流动反应器 315 个工况（CATKINAS result_map）：原样跑回归 T9b，取它打印的出口分压统计与计时。
    这是与描述符扫描不同的算例；输入是参考输出逐点的自由能（T9b 的口径）。"""
    p = subprocess.run([sys.executable, "-W", "ignore", os.path.join(TESTS, "t9b_flow.py")],
                       capture_output=True, text=True, cwd=TESTS, timeout=1800)
    m = re.search(r"出口分压 y\[5:8\]\s+最大 ([0-9.e+-]+)\s+中位 ([0-9.e+-]+)", p.stdout)
    n = re.search(r"(\d+)/(\d+) 收敛，耗时 ([0-9.]+) s", p.stdout)
    if p.returncode != 0 or not m or not n:
        raise RuntimeError("T9b 没跑通：\n" + p.stdout[-2000:] + p.stderr[-2000:])
    return dict(value=float(m.group(2)), statistic="median", max=float(m.group(1)),
                converged="%s/%s" % n.groups()[:2], wall_s=float(n.group(3)),
                peak_rss_MB=peak_rss_mb(resource.RUSAGE_CHILDREN),
                definition="|p_out,KinSTEP / y_CATKINAS − 1| over converged conditions × 3 gases (H2, N2, NH3); "
                           "y = CATKINAS map 'y' columns 5–7; computed by tests/t9b_flow.py from the reference free "
                           "energies of each condition (a separate case from the descriptor scan); wall_s = steady-state "
                           "loop as timed inside t9b_flow.py; peak_rss_MB = maximum resident set size of that process")


def table_III(r_a, d):
    """TABLE III 里来自 CATKINAS 的偏差。描述符扫描的三项取本次运行的 precision='auto' 结果。"""
    Y, Z, RN = (np.asarray(d[k], float) for k in ("y", "Z", "Rnet"))
    th = np.array([r_a.theta[s] for s in SURF]).T                       # (401, 4)
    dev_cov = np.abs(th / Y[:, :4] - 1.0)
    dev_vac = np.abs(r_a.theta_vac["*"] / Y[:, 4] - 1.0)
    dev_z = np.abs(r_a.zrev / Z - 1.0)                                  # 参考 Z 全为正，无需剔除
    dev_r5 = np.abs(r_a.rate_of(-1) / RN[:, 4] - 1.0)
    dev_rall = np.abs(r_a.rate_net / RN - 1.0)
    return {
        "coverages": dict(value=float(dev_cov.max()), statistic="max",
                          definition="|θ_KinSTEP / y_CATKINAS − 1| over 401 conditions × 4 adsorbates (H*, N*, NH*, NH2*); "
                                     "y = CATKINAS curve 'y' columns 0–3",
                          vacancy_max=float(dev_vac.max())),
        "reversibilities": dict(value=float(dev_z.max()), statistic="max",
                                definition="|z_KinSTEP / Z_CATKINAS − 1| over 401 conditions × 5 steps; z = r_rev/r_fwd "
                                           "(KinSTEP zrev), Z = CATKINAS curve 'Z'; all reference Z > 0"),
        "net_rate": dict(value=float(dev_r5.max()), statistic="max",
                         definition="|r5_KinSTEP / Rnet5_CATKINAS − 1| over 401 conditions; r5 = net rate of step 5 "
                                    "(NH2* + H* -> NH3 + 2*), the NH3 formation rate plotted in FIG. 2",
                         all_steps_max=float(dev_rall.max())),
        "flow_reactor_outlet_pressures": flow_reactor(),
    }


def entropy_check(d, off_Ga, off_dG):
    """SI TABLE S2b：热化学数据算的熵校正 vs CATKINAS 内部的熵校正（参考输出的 Ean − Eao、G0n − G0o）。"""
    rGa = np.asarray(d["Ean"], float) - np.asarray(d["Eao"], float)
    rdG = np.asarray(d["G0n"], float) - np.asarray(d["G0o"], float)
    kT = K_B_EV * T_EQ
    return dict(
        note="offset = free-energy correction of Eq. (13) per step, eV; reference offset is constant over the 401 rows",
        ref_offset_spread_over_rows=float(max(np.ptp(rGa, axis=0).max(), np.ptp(rdG, axis=0).max())),
        dGa_thermo_minus_ref_eV=(off_Ga - rGa[0]).tolist(), ddG_thermo_minus_ref_eV=(off_dG - rdG[0]).tolist(),
        max_abs_diff_eV=float(max(np.abs(off_Ga - rGa[0]).max(), np.abs(off_dG - rdG[0]).max())),
        max_abs_diff_over_kT=float(max(np.abs(off_Ga - rGa[0]).max(), np.abs(off_dG - rdG[0]).max()) / kT))


def main():
    d, src = refdata.catkinas_vars("curve")
    R = np.asarray(d["Rnet"], float)[:, 4]
    Y = np.asarray(d["y"], float)
    off_Ga, off_dG, _ = entropy_offsets(MECH, T_NOM, J_per_mol_per_eV=F_CATKINAS)
    sc = scaling(off_Ga, off_dG)

    r_d, t_d = run_scan(sc, "double")
    r_a, t_a = run_scan(sc, "auto")                     # 默认阈值 omz_floor = 1e-10
    rss_scan = peak_rss_mb()                            # 两次正式扫描之后、其余计算之前
    hp = r_a.precision == "high"
    rd, ra = rel(r_d, R), rel(r_a, R)
    big = rd > 1e-6
    th = np.array([r_a.theta[s] for s in SURF])
    cov = float(np.max(np.abs(th.T / Y[:, :4] - 1.0)))
    np.savez(os.path.join(HERE, "fig2_data.npz"), E1=E1, r_double=r_d.rate_of(-1), r_auto=r_a.rate_of(-1),
             ref=R, theta_auto=th, ref_y=Y[:, :4], hp=hp)

    s7 = [dict(threshold="none (double)", n_stage4=0, max_rel_dev=float(rd.max()), wall_s=t_d),
          dict(threshold=1e-10, n_stage4=int(hp.sum()), max_rel_dev=float(ra.max()), wall_s=t_a)]
    for fl in (1e-8, 1e-12):                            # 阈值不同必须另解一遍
        r, t = run_scan(sc, "auto", omz_floor=fl)
        s7.append(dict(threshold=fl, n_stage4=int((r.precision == "high").sum()), max_rel_dev=float(rel(r, R).max()),
                       wall_s=t))
    out = dict(
        ref_source=src, route="scaling + BEP, entropy from thermochemistry (entropy_offsets, F_CATKINAS)",
        n_conditions=len(E1), all_converged_double=bool(r_d.converged.all()), all_converged_auto=bool(r_a.converged.all()),
        n_stage4=int(hp.sum()), stage4_E1_range=[float(E1[hp].min()), float(E1[hp].max())] if hp.any() else None,
        max_rel_dev_double=float(rd.max()), E1_at_max_double=float(E1[np.argmax(rd)]),
        n_double_dev_gt_1em6=int(big.sum()),
        E1_range_double_dev_gt_1em6=[float(E1[big].min()), float(E1[big].max())] if big.any() else None,
        rate_range_double_dev_gt_1em6=[float(np.abs(R[big]).min()), float(np.abs(R[big]).max())] if big.any() else None,
        max_rel_dev_auto=float(ra.max()), E1_at_max_auto=float(E1[np.argmax(ra)]),
        max_rel_dev_coverage_auto=cov,
        wall_double_s=t_d, wall_auto_s=t_a,
        descriptor_scan_peak_rss_MB=rss_scan,
        peak_rss_definition="maximum resident set size of the Python process (imports included) after the double "
                            "and auto scans",
        table_S7=s7, table_III=table_III(r_a, d), entropy_input_check=entropy_check(d, off_Ga, off_dG), env=env())
    with open(os.path.join(HERE, "numbers.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    for k, v in out.items():
        if k not in ("table_S7", "table_III", "entropy_input_check", "env"):
            print("%-34s %s" % (k, v))
    for row in s7:
        print("  S7  %-14s stage4 %3d  max dev %.4e  %.2f s" % (row["threshold"], row["n_stage4"], row["max_rel_dev"],
                                                                 row["wall_s"]))
    tIII = out["table_III"]
    print("  TABLE III  coverage %.3e  Z %.3e  net rate %.3e  flow median %.3e (%s, %.1f s)"
          % (tIII["coverages"]["value"], tIII["reversibilities"]["value"], tIII["net_rate"]["value"],
             tIII["flow_reactor_outlet_pressures"]["value"], tIII["flow_reactor_outlet_pressures"]["converged"],
             tIII["flow_reactor_outlet_pressures"]["wall_s"]))


def routes():
    """SI TABLE S2：同一份代码下三种能量输入口径各自的 stage 4 工况数与偏差。"""
    from kinstep.analyze import energetics_from_arrays
    from kinstep.solve import steady_state
    d, _ = refdata.catkinas_vars("curve")
    R = np.asarray(d["Rnet"], float)[:, 4]
    Ean, G0n = np.asarray(d["Ean"], float), np.asarray(d["G0n"], float)
    lines = []

    # A：逐点读参考输出的自由能，中心向外续算
    order = [200] + [200 + k for k in range(1, 201)] + [200 - k for k in range(1, 201)]
    for prec in ("double", "auto"):
        rn, nh, g = np.zeros(401), 0, None
        for i in order:
            en = energetics_from_arrays(MECH, Ean[i], G0n[i], A_pre=A_PRE)
            kw = dict(state=dict(T_K=T_EQ), p_gas=P, tol=1e-12, dps=60, strict_energy=False, precision=prec)
            r = steady_state(MECH, en, theta_guess=g, ladder=("newton",) if g else ("ode", "newton"), **kw)
            if not r.converged:
                r = steady_state(MECH, en, **kw)
            rn[i], g = r.rate_net[4], dict(r.theta)
            nh += r.precision == "high"
        dev = np.abs(rn / R - 1)
        lines.append("A reference free energies      %-6s stage4 %3d  max dev %.4e  >1e-6: %d"
                     % (prec, nh, dev.max(), int((dev > 1e-6).sum())))
    # B：标度关系 + 从参考输出差出来的熵偏移；C：标度关系 + 热化学数据算的熵偏移（主运行的口径）
    oG, odG, _ = entropy_offsets(MECH, T_NOM, J_per_mol_per_eV=F_CATKINAS)
    for name, sc in (("B scaling + reference entropy  ", scaling((Ean - np.asarray(d["Eao"]))[0],
                                                                 (G0n - np.asarray(d["G0o"]))[0])),
                     ("C scaling + thermochem. entropy", scaling(oG, odG))):
        for prec in ("double", "auto"):
            r, _ = run_scan(sc, prec)
            lines.append("%s %-6s stage4 %3d  max dev %.4e  >1e-6: %d" % (
                name, prec, int((r.precision == "high").sum()), rel(r, R).max(), int((rel(r, R) > 1e-6).sum())))
    e = env()
    head = "# make_fig2.py --routes   (KinSTEP %s, %s, OMP_NUM_THREADS=%s)" % (e["kinstep"], e["git_head"],
                                                                              e["OMP_NUM_THREADS"])
    text = "\n".join([head] + lines) + "\n"
    with open(os.path.join(HERE, "routes.log"), "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text, end="")


if __name__ == "__main__":
    routes() if sys.argv[1:] == ["--routes"] else main()

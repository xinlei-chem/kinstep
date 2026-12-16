# -*- coding: utf-8 -*-
r"""FIG. 4：工况图。(a) 合成氨 T × P；(b) 析氢 ΔG_H* × U_RHE（pH 0）；(c) 光催化 光通量 × 复合系数。
另有 (n)：析氢的 Nernst 一致性检验（ΔG_H* = −0.10 eV，pH 0–4 × U_RHE），不出图。

产出（写在本目录）：
  fig4_maps.npz              各行的网格与各量（键名以 a_/b_/c_/n_ 开头），作图用
  fig4a_thermal.csv          T, P, 净速率, θ_H*, 空位分数                         （48 × 36 = 1728 行）
  fig4b_electro.csv          ΔG_H*, U_RHE, j, log10|j|, θ_H*, |Tafel 斜率|（≥ 400 留空）（48 × 36 = 1728 行）
  fig4b_electro_drc.csv      抽点的电流对 Volmer、Heyrovsky、Tafel 过渡态的速率控制度、其和、控速步（12 × 9 行）
  fig4b_pH_check.csv         (n) 的逐点结果，列同上另加 U_SHE；fig4b_pH_check_drc.csv 为其抽点 DRC
  fig4c_photo.csv            光通量, k_rec, ΔE_qfl, 速率, log10 速率, IQE, 局部级数   （32 × 24 = 768 行）
  numbers.json               正文 V A–C 引用的统计量
CSV 为长表：第一行列名，第二行单位；空单元格是该点没有定义的量（不是 0）。

    python paper/jcp/fig4/make_fig4.py            # 全部四行，约 15 分钟
    python paper/jcp/fig4/make_fig4.py bn         # 只算其中几行；npz 与 numbers.json 里其余行保持不变
"""
import csv
import json
import os
import sys
import time
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from _common import (HER_DG_H, HER_EA, HER_GAMMA, HER_P_H2, HER_T, HER_TEXT, env, her_dg, her_ga,   # noqa: E402
                     u_she)

import numpy as np                                               # noqa: E402

import kinstep.drivers                                           # noqa: E402,F401
from kinstep import mech as M                                    # noqa: E402
from kinstep.analyze import drc, energetics_from_arrays, tafel_slope   # noqa: E402
from kinstep.driver import DriverStack, make_driver              # noqa: E402
from kinstep.drivers.photo import photo_steady                   # noqa: E402
from kinstep.scaling import from_table                           # noqa: E402
from kinstep.solve import steady_state                           # noqa: E402
from kinstep.thermo import entropy_offsets                       # noqa: E402

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
NX, NY = 48, 36            # (a)、(b)
NXP, NYP = 32, 24          # (c)
TAFEL_MAX = 400.0          # mV/dec；超过的在图中截掉，也不进统计
DRC_STRIDE = 4             # (b) 每 4 × 4 个格点算一次速率控制度
STEPS = ("Volmer", "Heyrovsky", "Tafel")


def failed(name, bad):
    """逐点求解抛异常的工况记为缺值并列出来，不静默吞掉。"""
    if bad:
        print("  %s: %d conditions raised and are left undefined: %s" % (name, len(bad), bad[:10]))


def row_a():
    """合成氨（CATKINAS 例题的标度关系，E_N = −0.58 eV，火山峰），熵校正随 T 重算。"""
    mech = M.from_text("N2 + 2* <-> 2N*\nH2 + 2* <-> 2H*\nN* + H* <-> NH* + *\n"
                       "NH* + H* <-> NH2* + *\nNH2* + H* <-> NH3 + 2*\n")
    tab = {1: dict(bep=(0.78, 1.54), scale=(2.00, 0.00)),     # N2 解离
           2: dict(bep=(0.54, 0.60), scale=(0.30, -0.68)),    # H2 解离
           3: dict(bep=(0.26, 1.45), scale=(-0.15, -0.18)),
           4: dict(bep=(0.43, 1.66), scale=(-0.45, -0.45)),
           5: dict(bep=(0.31, 1.45), scale=(-0.85, 1.17))}    # NH3 脱附
    TS = np.linspace(500.0, 900.0, NX)
    PS = np.logspace(0.0, np.log10(200.0), NY)
    R, TH_H, TH_V = (np.full((NY, NX), np.nan) for _ in range(3))
    bad = []
    for i, T in enumerate(TS):
        oGa, odG, _ = entropy_offsets(mech, float(T))
        sc = from_table(mech, tab, desc_names=["E_N"], offset_Ga=oGa, offset_dG=odG)
        en = energetics_from_arrays(mech, *sc.energies([-0.58]))
        # 每个 T 从 ODE 起步，再沿 P 续算；跨 T 带猜测会进错分支
        guess = None
        for j, P in enumerate(PS):
            try:
                r = steady_state(mech, en, state=dict(T_K=float(T)),
                                 p_gas={"N2": 0.25 * P, "H2": 0.75 * P, "NH3": 0.01 * P}, theta_guess=guess,
                                 ladder=("newton",) if guess else ("ode", "newton"),
                                 tol=1e-12, precision="auto", strict_energy=False)
            except Exception as e:                    # noqa: BLE001
                bad.append((round(float(T), 1), round(float(P), 2), type(e).__name__))
                guess = None
                continue
            guess = dict(r.theta)
            R[j, i], TH_H[j, i], TH_V[j, i] = r.rate_net[4], r.theta["H*"], r.theta_vac["*"]
    failed("(a)", bad)
    return dict(T=TS, P=PS, rate=R, thH=TH_H, thV=TH_V)


def her_lines(outer, US, setup, drc_every):
    """析氢（Volmer、Heyrovsky、Tafel 三步可逆）沿电位 US（V vs RHE）逐条扫描。
    outer 的每个值由 setup(v) → (ΔG_H*, pH) 给出一条线，沿 U 续算；Tafel 斜率沿 U 求。
    outer 与 U 的下标都是 drc_every 的倍数时，另算电流对三步过渡态的速率控制度。
    返回的数组形状为 (len(outer), len(US))。"""
    mech = M.from_text(HER_TEXT)
    el = DriverStack([make_driver("electro", U_ref="SHE", gamma_site=HER_GAMMA)])
    n = (len(outer), len(US))
    J, TH, TAF = (np.full(n, np.nan) for _ in range(3))
    XJ = np.full(n + (3,), np.nan)
    bad = []
    for k, v in enumerate(outer):
        dGH, pH = setup(v)
        en = energetics_from_arrays(mech, np.array(her_ga(dGH)), np.array(her_dg(dGH)))
        kw = dict(p_gas={"H2": HER_P_H2}, c_liq={"H+": 10.0 ** (-pH)})
        guess = None
        for i, U in enumerate(US):
            st = dict(T_K=HER_T, U_elec=float(u_she(U, pH)))
            try:
                r = steady_state(mech, en, state=st, driver=el, theta_guess=guess,
                                 ladder=("newton",) if guess else ("ode", "newton"),
                                 tol=1e-12, precision="auto", strict_energy=False, **kw)
            except Exception as e:                    # noqa: BLE001
                bad.append((round(float(v), 3), round(float(U), 3), type(e).__name__))
                guess = None
                continue
            guess = dict(r.theta)
            J[k, i], TH[k, i] = r.obs["j_curr"], r.theta["H*"]
            if k % drc_every == 0 and i % drc_every == 0:
                d = drc(mech, en, st, driver=el, base=r, delta=1e-3, **kw)
                r1, r2 = r.rate_net[0], r.rate_net[1]          # 电流 ∝ r1 + r2（每步一个电子）
                XJ[k, i] = (r1 * d.X_B[:, 0] + r2 * d.X_B[:, 1]) / (r1 + r2)
        with np.errstate(all="ignore"):
            TAF[k] = 1000.0 * np.asarray(tafel_slope(US, J[k]), float)      # V/dec → mV/dec
    return J, TH, TAF, XJ, bad


def row_b():
    """析氢图谱：横轴 ΔG_H* −0.40…+0.40 eV，纵轴 U −0.40…−0.02 V vs RHE，pH 0。
    三步的反应自由能都由 ΔG_H* 推出，每个点上总反应的 ΔG 都是 0；能垒固定，不随 ΔG_H* 变。"""
    DG = np.linspace(-0.40, 0.40, NX)
    US = np.linspace(-0.40, -0.02, NY)
    J, TH, TAF, XJ, bad = her_lines(DG, US, lambda v: (v, 0.0), DRC_STRIDE)
    failed("(b)", bad)
    t = lambda a: np.swapaxes(a, 0, 1)                 # 存成 [U 下标, ΔG_H* 下标]，与其余各行一样 y 在前
    return dict(dGH=DG, U=US, j=t(J), thH=t(TH), tafel=t(TAF), xV=t(XJ[..., 0]), xH=t(XJ[..., 1]), xT=t(XJ[..., 2]))


def row_n():
    """Nernst 一致性检验：ΔG_H* = −0.10 eV，pH 0–4 × U −0.40…−0.02 V vs RHE。
    按 RHE 标度、只走 H⁺ 机理时，结果应与 pH 无关；不出图，只存数据和统计。"""
    PHS = np.linspace(0.0, 4.0, NY)
    US = np.linspace(-0.40, -0.02, NX)
    J, TH, TAF, XJ, bad = her_lines(PHS, US, lambda v: (HER_DG_H, v), DRC_STRIDE)
    failed("(n)", bad)
    return dict(U=US, pH=PHS, j=J, thH=TH, tafel=TAF, xV=XJ[..., 0], xH=XJ[..., 1], xT=XJ[..., 2])


def row_c():
    """颗粒光催化剂分解水（载流子自洽），光通量 × 复合系数。"""
    mech = M.from_text("H2O(l) + 2* <-> OH* + H*\nOH* -> OH(l) + *            {nu_hole_vb: 1}\n"
                       "2H* -> H2 + 2*              {nu_elec_cb: 2}\n")
    en = energetics_from_arrays(mech, np.array([0.20, 1.35, 0.50]), np.array([-0.30, 0.25, -0.35]))
    FX = np.logspace(14.0, 26.0, NXP)
    KR = np.logspace(-18.0, -14.0, NYP)
    QFL, RATE, IQE = (np.full((NYP, NXP), np.nan) for _ in range(3))
    bad = []
    for j, kr in enumerate(KR):
        for i, F in enumerate(FX):
            st = dict(T_K=300.0, photon_flux=float(F), absorptance=0.5, gamma_site_photo=1.5e19,
                      photon_energy_eV=3.2, qfl_frac_n=0.5, recomb_rate_const=float(kr),
                      photo_carrier_mode="steady_carrier")
            try:
                r, x, info = photo_steady(mech, en, st, p_gas={"H2": 1e-6}, c_liq={"H2O": 1.0, "OH": 1e-9}, tol=1e-9)
            except Exception as e:                    # noqa: BLE001
                bad.append(("%.3e" % F, "%.3e" % kr, type(e).__name__))
                continue
            if not info["converged"]:
                bad.append(("%.3e" % F, "%.3e" % kr, "not converged"))
                continue
            QFL[j, i], RATE[j, i], IQE[j, i] = info["qfl_eV"], abs(r.rate_net[1]), info["IQE"]
    SLOPE = np.full_like(RATE, np.nan)                 # 局部级数 ∂log r / ∂log F
    lf = np.log10(FX)
    for j in range(NYP):
        ok = np.isfinite(RATE[j]) & (RATE[j] > 0)
        if ok.sum() > 3:
            SLOPE[j, ok] = np.gradient(np.log10(RATE[j, ok]), lf[ok])
    failed("(c)", bad)
    return dict(flux=FX, krec=KR, qfl=QFL, rate=RATE, iqe=IQE, order=SLOPE)


def write_csv(name, names, units, x, y, cols):
    with open(os.path.join(HERE, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(names)
        w.writerow(units)
        for j in range(len(y)):
            for i in range(len(x)):
                w.writerow(["%.6e" % x[i], "%.6e" % y[j]]
                           + ["" if not np.isfinite(c[j, i]) else "%.6e" % c[j, i] for c in cols])


def write_her(stem, xname, xunit, yname, yunit, x, y, d, extra=()):
    """析氢一行的两份长表：逐点的电流、覆盖度、Tafel 斜率；抽点的速率控制度与控速步。"""
    with np.errstate(all="ignore"):
        lj = np.log10(np.abs(d["j"]))
        taf = np.where(np.abs(d["tafel"]) < TAFEL_MAX, np.abs(d["tafel"]), np.nan)
    write_csv(stem + ".csv", [xname, yname] + [e[0] for e in extra] + ["j", "log10|j|", "theta_H*", "Tafel slope |dU/dlog|j||"],
              [xunit, yunit] + [e[1] for e in extra] + ["A m^-2", "log10(A m^-2)", "", "mV dec^-1"], x, y,
              [e[2] for e in extra] + [d["j"], lj, d["thH"], taf])
    with open(os.path.join(HERE, stem + "_drc.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow([xname, yname, "X_Volmer", "X_Heyrovsky", "X_Tafel", "sum", "rate-controlling step"])
        w.writerow([xunit, yunit, "", "", "", "", ""])
        for j in range(0, len(y), DRC_STRIDE):
            for i in range(0, len(x), DRC_STRIDE):
                v = [d["xV"][j, i], d["xH"][j, i], d["xT"][j, i]]
                ok = np.all(np.isfinite(v))
                w.writerow(["%.6e" % x[i], "%.6e" % y[j]] + ["%.6e" % s for s in v] + ["%.6e" % sum(v)]
                           + [STEPS[int(np.argmax(v))] if ok else ""])


def save(rows):
    keys = {"a": ("T", "P", "rate", "thH", "thV"), "b": ("dGH", "U", "j", "thH", "tafel", "xV", "xH", "xT"),
            "c": ("flux", "krec", "qfl", "rate", "iqe", "order"), "n": ("U", "pH", "j", "thH", "tafel", "xV", "xH", "xT")}
    fn = os.path.join(HERE, "fig4_maps.npz")
    old = dict(np.load(fn)) if os.path.exists(fn) else {}
    for r, d in rows.items():
        old = {k: v for k, v in old.items() if not k.startswith(r + "_")}     # 重算的行整行替换
        old.update({"%s_%s" % (r, k): d[k] for k in keys[r]})
    np.savez_compressed(fn, **old)
    if "a" in rows:
        a = rows["a"]
        write_csv("fig4a_thermal.csv", ["T", "P", "net rate", "theta_H*", "free sites"],
                  ["K", "bar", "s^-1 site^-1", "", ""], a["T"], a["P"], [a["rate"], a["thH"], a["thV"]])
    if "b" in rows:
        b = rows["b"]
        write_her("fig4b_electro", "dG_H*", "eV", "U", "V vs RHE (pH 0)", b["dGH"], b["U"], b)
    if "n" in rows:
        n = rows["n"]
        write_her("fig4b_pH_check", "U", "V vs RHE", "pH", "", n["U"], n["pH"], n,
                  extra=[("U_SHE", "V vs SHE", u_she(n["U"][None, :], n["pH"][:, None]))])
    if "c" in rows:
        c = rows["c"]
        with np.errstate(all="ignore"):
            lr = np.log10(c["rate"])
        write_csv("fig4c_photo.csv", ["photon flux", "k_rec", "dE_qfl", "rate", "log10 rate", "IQE",
                                      "local power-law order"],
                  ["m^-2 s^-1", "s^-1 site^-1", "eV", "s^-1 site^-1", "log10(s^-1 site^-1)", "", ""],
                  c["flux"], c["krec"], [c["qfl"], c["rate"], lr, c["iqe"], c["order"]])


def numbers_a(a):
    R = a["rate"]
    fin = np.isfinite(R)
    jmax = np.unravel_index(np.nanargmax(R), R.shape)
    return dict(converged=int(fin.sum()), conditions=int(R.size), positive_rate_percent=100.0 * (R[fin] > 0).sum() / fin.sum(),
                max_rate=float(np.nanmax(R)), T_at_max=float(a["T"][jmax[1]]), P_at_max=float(a["P"][jmax[0]]),
                free_sites_min=float(np.nanmin(a["thV"])), free_sites_max=float(np.nanmax(a["thV"])))


def numbers_b(b):
    out = her_stats(b)
    # 控速步沿 ΔG_H* 的分区：抽点的每一列（固定 ΔG_H*）列出沿 U 出现的控速步
    X = np.stack([b["xV"], b["xH"], b["xT"]], axis=-1)
    zones = []
    for i in range(0, len(b["dGH"]), DRC_STRIDE):
        col = [STEPS[int(np.argmax(X[j, i]))] for j in range(0, len(b["U"]), DRC_STRIDE) if np.all(np.isfinite(X[j, i]))]
        zones.append(dict(dG_H=float(b["dGH"][i]), steps_from_most_cathodic=col))
    out["rate_controlling_by_dG_H"] = zones
    # 本征能垒 Ea 低于反应自由能的列：这些列的能垒已按 max(Ea, ΔG, 0) 抬高（见 _common.her_ga）
    raised = [dict(dG_H=float(v), steps=[STEPS[s] for s in range(3) if her_ga(v)[s] != HER_EA[s]])
              for v in b["dGH"] if her_ga(v) != tuple(HER_EA)]
    out["barriers"] = dict(rule="forward barrier = max(Ea, dG, 0) for every step", Ea_eV=list(HER_EA),
                           dG_H_columns_raised=raised)
    return out


def numbers_n(n):
    out = her_stats(n)
    with np.errstate(all="ignore"):
        lj = np.log10(np.abs(n["j"]))
    order = -np.diff(lj, axis=0) / np.diff(n["pH"])[:, None]      # −d log|j| / d pH，固定 U_RHE
    out["minus_dlog10j_dpH_min"], out["minus_dlog10j_dpH_max"] = float(np.nanmin(order)), float(np.nanmax(order))
    return out


def her_stats(b):
    T = np.abs(b["tafel"])
    ok = np.isfinite(T) & (T < TAFEL_MAX)
    q1, med, q3 = np.percentile(T[ok], [25, 50, 75])
    X = np.stack([b["xV"], b["xH"], b["xT"]], axis=-1)
    has = np.all(np.isfinite(X), axis=-1)
    ctrl = np.argmax(np.where(np.isfinite(X), X, -np.inf), axis=-1)
    return dict(converged=int(np.isfinite(b["j"]).sum()), conditions=int(b["j"].size),
                abs_j_min=float(np.nanmin(np.abs(b["j"]))), abs_j_max=float(np.nanmax(np.abs(b["j"]))),
                tafel_defined_below_400=int(ok.sum()), tafel_at_or_above_400=int((np.isfinite(T) & (T >= TAFEL_MAX)).sum()),
                tafel_median=float(med), tafel_q1=float(q1), tafel_q3=float(q3),
                band_25_45_percent=100.0 * ((T[ok] >= 25) & (T[ok] <= 45)).sum() / ok.sum(),
                band_100_140_percent=100.0 * ((T[ok] >= 100) & (T[ok] <= 140)).sum() / ok.sum(),
                thetaH_min=float(np.nanmin(b["thH"])), thetaH_max=float(np.nanmax(b["thH"])),
                drc_conditions=int(has.sum()),
                rate_controlling_counts={s: int((has & (ctrl == k)).sum()) for k, s in enumerate(STEPS)},
                drc_sum_max_deviation=float(np.nanmax(np.abs(X.sum(axis=-1) - 1.0))))


def numbers_c(c):
    S = c["order"]
    return dict(converged=int(np.isfinite(c["rate"]).sum()), conditions=int(c["rate"].size),
                order_min=float(np.nanmin(S)), order_max=float(np.nanmax(S)),
                order_mean_first3_flux=float(np.nanmean(S[:, :3])), order_mean_last3_flux=float(np.nanmean(S[:, -3:])),
                order_0p45_0p55_percent=100.0 * ((S >= 0.45) & (S <= 0.55)).sum() / np.isfinite(S).sum(),
                qfl_min=float(np.nanmin(c["qfl"])), qfl_max=float(np.nanmax(c["qfl"])),
                iqe_min=float(np.nanmin(c["iqe"])), iqe_max=float(np.nanmax(c["iqe"])))


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "abcn"
    fn_json = os.path.join(HERE, "numbers.json")
    out = {}
    if os.path.exists(fn_json):
        with open(fn_json, encoding="utf-8") as fh:
            out = json.load(fh)
    rows = {}
    for key, fn, stats in (("a", row_a, numbers_a), ("b", row_b, numbers_b), ("c", row_c, numbers_c),
                           ("n", row_n, numbers_n)):
        if key in which:
            t0 = time.time()
            rows[key] = fn()
            print("  (%s) %.0f s" % (key, time.time() - t0), flush=True)
            out[key] = stats(rows[key])
            print("  %s: %s" % (key, out[key]), flush=True)
    save(rows)
    out["env"] = env()
    with open(fn_json, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)

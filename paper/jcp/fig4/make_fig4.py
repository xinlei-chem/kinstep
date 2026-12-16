# -*- coding: utf-8 -*-
r"""FIG. 4：工况图。(a) 合成氨 T × P；(b) 析氢 U × pH；(c) 光催化 光通量 × 复合系数。

产出（写在本目录）：
  fig4_maps.npz       三行的网格与各量（键名以 a_/b_/c_ 开头），作图用
  fig4a_thermal.csv   T, P, 净速率, θ_H*, 空位分数                       （48 × 36 = 1728 行）
  fig4b_electro.csv   U_RHE, pH, U_SHE, j, log10|j|, θ_H*, |Tafel 斜率|（≥ 400 留空）（48 × 36 = 1728 行）
  fig4b_drc.csv       U_RHE, pH, 电流对 Volmer、Heyrovsky、Tafel 过渡态的速率控制度、控速步（12 × 9 = 108 行）
  fig4c_photo.csv     光通量, k_rec, ΔE_qfl, 速率, log10 速率, IQE, 局部级数 （32 × 24 = 768 行）
  numbers.json        正文 V A–C 引用的统计量
CSV 为长表：第一行列名，第二行单位；空单元格是该点没有定义的量（不是 0）。

    python paper/jcp/fig4/make_fig4.py            # 三行，约 15 分钟
    python paper/jcp/fig4/make_fig4.py b          # 只算一行；npz 与 numbers.json 里其余行保持不变
"""
import csv
import json
import os
import sys
import time
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from _common import HER_DG, HER_GA, HER_GAMMA, HER_P_H2, HER_T, HER_TEXT, env, u_she   # noqa: E402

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


def row_b():
    """析氢（Volmer、Heyrovsky、Tafel 三步可逆），酸性段 pH 0–4 × 阴极侧电位 −0.40…−0.02 V vs RHE。
    Tafel 斜率沿 U 方向求。每隔 DRC_STRIDE 个格点另算一次电流的速率控制度，标出控速步。"""
    mech = M.from_text(HER_TEXT)
    en = energetics_from_arrays(mech, np.array(HER_GA), np.array(HER_DG))
    el = DriverStack([make_driver("electro", U_ref="SHE", gamma_site=HER_GAMMA)])
    US = np.linspace(-0.40, -0.02, NX)                 # V vs RHE
    PHS = np.linspace(0.0, 4.0, NY)
    J, TH, TAF = (np.full((NY, NX), np.nan) for _ in range(3))
    XJ = np.full((NY, NX, 3), np.nan)                  # 电流对三步过渡态的速率控制度
    bad = []
    for j, pH in enumerate(PHS):
        guess = None
        for i, U in enumerate(US):
            st = dict(T_K=HER_T, U_elec=float(u_she(U, pH)))
            kw = dict(p_gas={"H2": HER_P_H2}, c_liq={"H+": 10.0 ** (-pH)})
            try:
                r = steady_state(mech, en, state=st, driver=el, theta_guess=guess,
                                 ladder=("newton",) if guess else ("ode", "newton"),
                                 tol=1e-12, precision="auto", strict_energy=False, **kw)
            except Exception as e:                    # noqa: BLE001
                bad.append((round(float(U), 3), round(float(pH), 2), type(e).__name__))
                guess = None
                continue
            guess = dict(r.theta)
            J[j, i], TH[j, i] = r.obs["j_curr"], r.theta["H*"]
            if j % DRC_STRIDE == 0 and i % DRC_STRIDE == 0:
                d = drc(mech, en, st, driver=el, base=r, delta=1e-3, **kw)
                r1, r2 = r.rate_net[0], r.rate_net[1]          # 电流 ∝ r1 + r2（每步一个电子）
                XJ[j, i] = (r1 * d.X_B[:, 0] + r2 * d.X_B[:, 1]) / (r1 + r2)
        with np.errstate(all="ignore"):
            TAF[j] = 1000.0 * np.asarray(tafel_slope(US, J[j]), float)      # V/dec → mV/dec
    failed("(b)", bad)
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


def save(rows):
    keys = {"a": ("T", "P", "rate", "thH", "thV"), "b": ("U", "pH", "j", "thH", "tafel", "xV", "xH", "xT"),
            "c": ("flux", "krec", "qfl", "rate", "iqe", "order")}
    old = dict(np.load(os.path.join(HERE, "fig4_maps.npz"))) if os.path.exists(os.path.join(HERE, "fig4_maps.npz")) else {}
    for r, d in rows.items():
        old.update({"%s_%s" % (r, k): d[k] for k in keys[r]})
    np.savez_compressed(os.path.join(HERE, "fig4_maps.npz"), **old)
    if "a" in rows:
        a = rows["a"]
        write_csv("fig4a_thermal.csv", ["T", "P", "net rate", "theta_H*", "free sites"],
                  ["K", "bar", "s^-1 site^-1", "", ""], a["T"], a["P"], [a["rate"], a["thH"], a["thV"]])
    if "b" in rows:
        b = rows["b"]
        with np.errstate(all="ignore"):
            lj = np.log10(np.abs(b["j"]))
            taf = np.where(np.abs(b["tafel"]) < TAFEL_MAX, np.abs(b["tafel"]), np.nan)
        ush = u_she(b["U"][None, :], b["pH"][:, None])
        write_csv("fig4b_electro.csv", ["U", "pH", "U_SHE", "j", "log10|j|", "theta_H*", "Tafel slope |dU/dlog|j||"],
                  ["V vs RHE", "", "V vs SHE", "A m^-2", "log10(A m^-2)", "", "mV dec^-1"], b["U"], b["pH"],
                  [ush, b["j"], lj, b["thH"], taf])
        with open(os.path.join(HERE, "fig4b_drc.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["U", "pH", "X_Volmer", "X_Heyrovsky", "X_Tafel", "rate-controlling step"])
            w.writerow(["V vs RHE", "", "", "", "", ""])
            for j in range(0, len(b["pH"]), DRC_STRIDE):
                for i in range(0, len(b["U"]), DRC_STRIDE):
                    x = [b["xV"][j, i], b["xH"][j, i], b["xT"][j, i]]
                    w.writerow(["%.6e" % b["U"][i], "%.6e" % b["pH"][j]] + ["%.6e" % v for v in x]
                               + [STEPS[int(np.nanargmax(x))] if np.all(np.isfinite(x)) else ""])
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
    which = sys.argv[1] if len(sys.argv) > 1 else "abc"
    fn_json = os.path.join(HERE, "numbers.json")
    out = {}
    if os.path.exists(fn_json):
        with open(fn_json, encoding="utf-8") as fh:
            out = json.load(fh)
    rows = {}
    for key, fn, stats in (("a", row_a, numbers_a), ("b", row_b, numbers_b), ("c", row_c, numbers_c)):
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

# -*- coding: utf-8 -*-
r"""SI S8：速率对光强的级数（TABLE S12）、电子与空穴消耗的平衡、式 (S2) 的交叉点（TABLE S13）。
机理与参数取自回归 tests/t12_photo.py（第 2、4、5、7 节）。

产出（写在本目录）：
  tableS12_orders.csv            TABLE S12 五种情形的低光强端、高光强端级数与载流子收支最大失衡
  tableS12_carrier_balance.csv   情形 1 逐个光通量的电子、空穴消耗与失衡、IQE
  tableS13_crossover.csv         式 (S2) 的交叉点 G* 与自洽解的比较
  run.log                        上述各表打印的摘要

    python paper/jcp/tables/tableS12_S13/make_tableS12_S13.py     # 约 1 分钟
"""
import csv
import os
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import _common                                                   # noqa: E402,F401

import numpy as np                                               # noqa: E402
from scipy.optimize import brentq                                # noqa: E402

import kinstep.drivers                                           # noqa: E402,F401
from kinstep import mech as M                                    # noqa: E402
from kinstep.analyze import energetics_from_arrays               # noqa: E402
from kinstep.drivers.photo import photo_steady                   # noqa: E402
from kinstep.rates import rate_constants                         # noqa: E402
from kinstep.solve import steady_state                           # noqa: E402

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
T, GAMMA, ABS = 300.0, 1.5e19, 0.5
LOG = []


def say(msg):
    print(msg, flush=True)
    LOG.append(msg)


# 情形 1–4：OH 脱附与 H2 生成的载流子平衡模型，无 O2 生成步
mech = M.from_text("""
H2O(l) + 2* <-> OH* + H*
OH* -> OH(l) + *            {nu_hole_vb: 1}
2H* -> H2 + 2*              {nu_elec_cb: 2}
""")
en = energetics_from_arrays(mech, np.array([0.20, 1.35, 0.50]), np.array([-0.30, 0.25, -0.35]))
PG, CL = {"H2": 1e-6}, {"H2O": 1.0, "OH": 1e-9}

# 情形 5：一步同时消耗一个电子和一个空穴
m_eh = M.from_text("Sp_A + * <-> Sp_A*\nSp_A* -> Sp_B + *   {nu_elec_cb: 1, nu_hole_vb: 1}\n",
                   species_formula={"A": "C2H4O", "B": "C2H4O"})
en_eh = energetics_from_arrays(m_eh, np.array([0.10, 1.20]), np.array([-0.10, -0.50]))


def state(flux, **kw):
    st = dict(T_K=T, photon_flux=flux, absorptance=ABS, gamma_site_photo=GAMMA,
              photon_energy_eV=3.2, qfl_frac_n=0.5, recomb_rate_const=1.0e-17,
              recomb_srh_const=0.0, photo_carrier_mode="steady_carrier")
    st.update(kw)
    return st


def orders():
    fluxes = np.logspace(13, 26, 20)
    lf = np.log10(fluxes)
    cases = [
        ("n = 1 (hole), f = 0.5, bimolecular recombination", mech, en, PG, CL, {}, 1, "0.5"),
        ("n = 1 (hole), f = 0.8", mech, en, PG, CL, {"qfl_frac_n": 0.8}, 1, "0.2"),
        ("n = 1 (hole), f = 0.2", mech, en, PG, CL, {"qfl_frac_n": 0.2}, 1, "0.8 (fixed coverage, hole-limited)"),
        ("n = 1, Shockley-Read-Hall recombination", mech, en, PG, CL,
         {"recomb_rate_const": 0.0, "recomb_srh_const": 1.0e-9}, 1, "1"),
        ("one electron and one hole", m_eh, en_eh, {"A": 1.0, "B": 1e-6}, None,
         {"recomb_rate_const": 1.0e-12}, 1, "1"),
    ]
    rows, imb_rows = [], []
    for ci, (name, mm, ee, pg, cl, kw, step, pred) in enumerate(cases):
        rates, imb = [], []
        for F in fluxes:
            res, x, info = photo_steady(mm, ee, state(F, **kw), p_gas=pg, c_liq=cl, tol=1e-9)
            if not info["converged"]:
                raise RuntimeError("photo_steady 未收敛：%s, flux %.3e" % (name, F))
            rates.append(abs(res.rate_net[step]))
            imb.append(info["charge_imbalance"])
            if ci == 0:
                imb_rows.append(dict(photon_flux=F, R_elec=info["R_elec"], R_hole=info["R_hole"],
                                     charge_imbalance=info["charge_imbalance"], IQE=info["IQE"]))
        slope = np.gradient(np.log10(np.array(rates)), lf)
        rows.append(dict(case=name, order_low=slope[:3].mean(), order_high=slope[-3:].mean(),
                         predicted=pred, max_charge_imbalance=max(imb)))
        say("%-50s low %.4f  high %.4f  pred %s  max imbalance %.2e"
            % (name, slope[:3].mean(), slope[-3:].mean(), pred, max(imb)))
    with open(os.path.join(HERE, "tableS12_orders.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(HERE, "tableS12_carrier_balance.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(imb_rows[0]))
        w.writeheader()
        w.writerows(imb_rows)
    say("max imbalance case 1 over %d fluxes: %.3e" % (len(fluxes), max(r["charge_imbalance"] for r in imb_rows)))
    return fluxes


def crossover_state(f, r_dark):
    """Find equal pair losses over the full possible generation range of this mechanism."""
    # Below the dark drain the splitting and recombination vanish. At a crossing
    # G = 2 R_surf, and R_surf equals net water adsorption at steady state.
    # Its maximum is bounded by forward adsorption on a completely vacant surface.
    max_adsorption = rate_constants(en, T, strict_energy=False).kf[0] * CL["H2O"]

    def solve(log_g):
        flux = 10**log_g * GAMMA / ABS
        _, _, info = photo_steady(mech, en, state(flux, qfl_frac_n=f),
                                  p_gas=PG, c_liq=CL, tol=1e-12)
        if not info["converged"] or info.get("warning"):
            raise RuntimeError(f"Unresolved carrier balance at f={f}, flux={flux:g}: {info}")
        return info

    def gap(log_g):
        info = solve(log_g)
        return (info["R_surf"] - info["R_rec"]) / info["G"]

    log_g = brentq(gap, np.log10(r_dark), np.log10(2 * max_adsorption), xtol=1e-12)
    return solve(log_g)


def crossover(fluxes):
    """式 (S2)：R_surf = R_rec 的交叉点，两者此时都等于 G*，且 G = 2 G*。
    推导（成对计数、空穴驱动的控速步、β = 1、覆盖度不随光强变）：
      R_surf = r_dark e^{(1-f)x}，R_rec ≈ k_bi e^{x} ⇒ G* = r_dark^{1/f} k_bi^{1-1/f}"""
    dark = steady_state(mech, en, state=dict(T_K=T), p_gas=PG, c_liq=CL, tol=1e-12,
                        strict_energy=False)
    if not dark.converged or dark.rate_net[1] <= 0:
        raise RuntimeError("Expected converged, positive OH desorption in the dark")
    r_dark = dark.rate_net[1]
    k_bi = 1.0e-17

    def G_of(F):
        return ABS * F / GAMMA

    rows = []
    for f in (0.5, 0.8, 0.2):
        Gstar = r_dark ** (1.0 / f) * k_bi ** (1.0 - 1.0 / f)
        info = crossover_state(f, r_dark)
        Gc = info["R_surf"]
        row = dict(f=f, r_dark=r_dark, Gstar_analytic=Gstar,
                   inside_scan=G_of(fluxes[0]) <= info["G"] <= G_of(fluxes[-1]),
                   Gstar_code=Gc, rel_diff=Gc / Gstar - 1.0, G_at_crossover=info["G"],
                   G_over_2Gstar_code=info["G"] / (2 * Gc), note="")
        rows.append(row)
        say("f=%.1f  G*(Eq. S2)=%.4e  inside=%s  G*(code)=%.4e  rel diff %.3e"
            % (f, Gstar, row["inside_scan"], row["Gstar_code"], row["rel_diff"]))
    with open(os.path.join(HERE, "tableS13_crossover.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    say("G max scanned (per site per s): %.3e" % G_of(fluxes[-1]))


if __name__ == "__main__":
    crossover(orders())
    with open(os.path.join(HERE, "run.log"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(LOG) + "\n")

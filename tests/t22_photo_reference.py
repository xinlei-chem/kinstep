"""Independent analytical benchmarks for particle photocatalysis and a biased photoanode."""
import argparse
import csv
import json
from pathlib import Path
import sys

import _root  # noqa: F401
import mpmath as mp
import numpy as np

from kinstep import mech
from kinstep.analyze import energetics_from_arrays
from kinstep.driver import make_driver
from kinstep.drivers.photo import photo_steady
from kinstep.units import N_A, Q_E

GAMMA = 1e19  # sites/m²
K_BI = 2.0    # s⁻¹ per site
T = 300.0
ABS = 0.5


def analytical(particle, generation, bias):
    """Direct roots of the site and carrier balances; no KinSTEP rate or driver calls."""
    with mp.workdps(80):
        kb = mp.mpf("1.380649e-23")
        q = mp.mpf("1.602176634e-19")
        kT = kb*T/q
        A = kb*T/mp.mpf("6.62607015e-34")
        a = A*mp.exp(-mp.mpf("0.68")/kT)
        b = A*mp.exp(-(mp.mpf("0.77")-mp.mpf(str(bias))/2)/kT)
        if particle:
            # Both transitions scale with y=exp(x/2); r=a*b*y/(a+b).
            t = a*b/(a+b)
            y = 2*(generation+K_BI)/(t + mp.sqrt(t*t+4*K_BI*(generation+K_BI)))
            x, theta, rate = 2*mp.log(y), a/(a+b), t*y
        else:
            # y=exp(x); reversible adsorption with k_des=d, hole transfer b*y.
            d = a*mp.exp(-mp.mpf("0.035")/kT)
            c = K_BI*(a+d) + (a-generation-K_BI)*b
            y = 2*(generation+K_BI)*(a+d)/(c+mp.sqrt(c*c+4*K_BI*b*(generation+K_BI)*(a+d)))
            theta = a/(a+d+b*y)
            x, rate = mp.log(y), b*y*theta
        return float(kT*x), float(theta), float(rate), float(q*GAMMA*rate)


def evaluate(particle, generation, bias, precision):
    if particle:
        text = ("Sp_A + * -> Sp_A* {nu_elec_cb: 1}\n"
                "Sp_A* -> Sp_B + * {nu_hole_vb: 1}")
        formulas = {"A":"C2H4O", "B":"C2H4O"}
        stack = []
    else:
        text = ("Sp_A + * <-> Sp_A*\n"
                "Sp_A* -> Sp_B + H+ + e- + * {nu_hole_vb: 1, beta_ct: 0.5}")
        formulas = {"A":"C2H4O", "B":"C2H3O"}
        stack = [make_driver("electro", U_ref="SHE", gamma_site=GAMMA/N_A)]
    m = mech.from_text(text, species_formula=formulas)
    en = energetics_from_arrays(m,np.array([0.68,0.77]),np.array([-0.035,-0.3]))
    state = dict(T_K=T,U_elec=bias,photon_flux=generation*GAMMA/ABS,absorptance=ABS,
                 gamma_site_photo=GAMMA,qfl_frac_n=0.5 if particle else 0.0,
                 recomb_rate_const=K_BI,qfl_max_eV=2.4,
                 carrier_extraction="none" if particle else "electrons")
    res,x,info = photo_steady(m,en,state,drivers=stack,p_gas={"A":1.0,"B":1.0},
                              c_liq={"H+":1.0},tol=1e-13,precision=precision,dps=60)
    assert res.converged and info["converged"] and res.precision==precision
    assert not info["qfl_at_cap"] and "warning" not in info
    if precision == "high":
        assert res.hp.converged and res.hp.dps==60
    qfl,theta,rate,current = analytical(particle,generation,bias)
    # Independent carrier counting from elementary rates and the electrochemical
    # observable; do not just read the solver's two reported balance residuals.
    j = np.nan if particle else res.obs["j_curr"]
    re = res.rate_net[0] if particle else j/(Q_E*GAMMA)
    rh = res.rate_net[1]
    recomb = K_BI*np.expm1(x)
    eb = abs(generation-recomb-re)/generation
    hb = abs(generation-recomb-rh)/generation
    err_r = max(abs((res.rate_net-rate)/rate))
    err_q = abs(info["qfl_eV"]/qfl-1)
    err_t = abs(next(iter(res.theta.values()))/theta-1)
    err_j = np.nan if particle else abs(j/current-1)
    assert max(eb, hb) < 1e-12
    relative_tolerance = 1e-12 if precision == "high" else 1e-10
    assert max(err_r, err_q, err_t) < relative_tolerance
    if not particle:
        assert err_j < relative_tolerance
        assert abs(info["j_back"] / j - 1) < 1e-12
    return dict(case="particle" if particle else "photoanode", U_V=bias,
                G_per_site_s=generation, path=precision, hp_dps=res.hp.dps if res.hp else 0,
                converged=int(res.converged), qfl_ref_eV=qfl,qfl_eV=info["qfl_eV"],
                rate_ref=rate,rate1=res.rate_net[0],rate2=rh,
                j_ref_A_m2=np.nan if particle else current,j_A_m2=j,
                electron_resid_over_G=eb,hole_resid_over_G=hb,qfl_rel=err_q,
                max_step_rate_rel=err_r,j_rel=err_j,theta_rel=err_t)


def benchmark():
    rows = []
    for particle,bias in ((True,0.0),(False,-0.12),(False,0.12)):
        for generation in (8.0,30.0,300.0):
            double,high = [evaluate(particle,generation,bias,p) for p in ("double","high")]
            for row in (double,high):
                row["double_vs_high_qfl_rel"] = abs(double["qfl_eV"]/high["qfl_eV"]-1)
                row["double_vs_high_rate_rel"] = max(abs(double[k]/high[k]-1) for k in ("rate1","rate2"))
                row["double_vs_high_j_rel"] = np.nan if particle else abs(double["j_A_m2"]/high["j_A_m2"]-1)
            rows.extend((double,high))
    return rows


def check_bivo4_low_bias():
    # Frozen fitted parameters and the original low-bias measurement, not a refit.
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root/"paper/jcp/fig5/bivo4_fit"))
    import bivo4_model as b
    gamma = 1000
    u = float(b.load_calibration()["f1_light"][0,0])
    for model in ("M1eta","M0"):
        with open(b.here(f"fit_{model}_G{gamma}.json")) as f:
            params = json.load(f)["params"]
        ref_j, _, ref_v, _, _ = b.cf_light(params,u,12.6,gamma)
        current, _, voltage, info = b.light(params,u,12.6,gamma)
        assert info["converged"] and not info.get("warning")
        assert abs(current/ref_j-1) < 1e-8 and abs(voltage-ref_v) < 1e-9
        assert max(abs(info[k]) for k in ("electron_balance","hole_balance")) < 1e-8


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    results=benchmark()
    check_bivo4_low_bias()
    if args.output:
        with args.output.open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=results[0],delimiter="\t",lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
    print(f"{len(results)} illuminated solves matched the independent analytical reference.")

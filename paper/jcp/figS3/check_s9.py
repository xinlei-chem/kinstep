"""Check S9 against an independent scalar site-balance solution (80 decimal digits).

Eliminating the adsorbates leaves the vacancy fraction v. With q² = theta_ethyl,
theta_ethylene = k2*v*q²/k3 and theta_H = b*q. The site balance then gives q
without subtracting two nearly equal terms. Bisect the remaining adsorption
balance on [0,1]. No KinSTEP steady-state routine or flux projection is used.
"""
from functools import lru_cache
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
mp.mp.dps = 80
KB = mp.mpf("8.31446261815324") / mp.mpf("6.02214076e23")
EV = mp.mpf("1.602176634e-19")


@lru_cache(maxsize=None)
def reference(temperature):
    kt = KB * mp.mpf(str(temperature))
    pref = kt / mp.mpf("6.62607015e-34")
    k1, kr, k2, k3, k4, k5 = [pref * mp.exp(-mp.mpf(e) * EV / kt)
                              for e in ("0.55", "0.75", "1.95", "0.60", "0.85", "0.70")]
    lo, hi = mp.mpf(0), mp.mpf(1)
    for _ in range(180):
        v = (lo + hi) / 2
        a = 1 + k2 * v / k3
        b = mp.sqrt((2 * k2 * v + k4) / (2 * k5))
        q = 2 * (1-v) / (mp.sqrt(b*b + 4*a*(1-v)) + b)
        if k1 * v*v > (kr*b*q + k2*v + k4) * q*q:
            hi = v
        else:
            lo = v
    return k2*v*q*q, k4*q*q


def expected(f, hot):
    cold = reference(350.)
    warm = reference(float(hot))
    ethylene, ethyl = [(1-mp.mpf(float(f)))*a + mp.mpf(float(f))*b for a,b in zip(cold, warm)]
    mean, _ = reference(float((1-f)*350. + f*hot))
    return tuple(float(x) for x in (ethylene, mean, ethylene/mean, ethylene/(ethylene+ethyl)))


def main():
    grid = np.load(HERE/"figS3_sono.npz")
    ref = np.array([[expected(f,t) for f in grid["f"]] for t in grid["T_hot"]])
    stored = np.stack([grid[k] for k in ("rate","ratio","sel")], axis=-1)
    target = ref[:,:,[0,2,3]]
    np.testing.assert_allclose(stored, target, rtol=1e-11, atol=0)
    print("Maximum relative errors (rate, ratio, selectivity):", np.max(np.abs(stored/target-1), axis=(0,1)))
    for f,weighted,mean in np.loadtxt(HERE.parent/"figS2/figS2_sono.dat"):
        np.testing.assert_allclose([weighted,mean], expected(f,5000.)[:2], rtol=1e-11, atol=0)
    s14 = np.loadtxt(HERE.parent/"figS2/tableS14.dat")
    for f,share,weighted,mean,ratio in s14:
        target = expected(f,5000.)
        np.testing.assert_allclose([weighted,mean,ratio],target[:3],rtol=1e-11,atol=0)
        np.testing.assert_allclose(share,float(f * reference(5000.)[0]) / weighted,rtol=1e-11,atol=0)
    s15 = np.loadtxt(HERE.parent/"figS2/tableS15.dat")
    for f,energy in s15:
        fraction = mp.mpf(float(f))
        low, high = [(1-fraction)*reference(t)[0]+fraction*reference(5000.)[0] for t in (345.,355.)]
        energy_ref = KB/EV*350**2*mp.log(high/low)/10
        np.testing.assert_allclose(energy,float(energy_ref),rtol=1e-11,atol=0)


if __name__ == "__main__":
    main()

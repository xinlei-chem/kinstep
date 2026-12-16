"""Pre-registered g estimate from Li 2024 Fig. 2 dark PIA(U) only (Fig. 4a not read).
Frumkin isotherm for * + h+ <-> h* at E_Fp = U:  U = U0 + kT ln(th/(1-th)) + g*th,  th = p_s/Gamma,
p_s (nm^-2) = PIA(mDOD) * 1e-3 / (1000 * 420) mol cm^-2 * N_A * 1e-14 cm^2/nm^2."""
import csv, os, numpy as np
from scipy.optimize import least_squares
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bivo4_data", "")
r = [x for x in csv.reader(open(B + "li2024_Fig2_dark_PIA_J_vs_U.csv", encoding="utf-8"))][2:]
r = [x for x in r if x[0] == "PIA_550nm"]
U = np.array([float(x[2]) for x in r]); P = np.array([float(x[4]) for x in r]); uP = np.array([float(x[6]) for x in r])
PS = P * 1e-3 / 4.2e5 * 6.02214076e23 * 1e-14            # h+ nm^-2
print("p_s range %.2f-%.2f nm^-2 (%d points)" % (PS.min(), PS.max(), len(PS)))
s4 = [x for x in csv.reader(open(B + "li2024_SI_FigS4_PIA_J_vs_LED.csv", encoding="utf-8"))][2:]
pia4 = np.array([float(x[4]) for x in s4 if x[0] == "PIA_550nm"])
print("S4 light PIA range %.3f-%.3f mDOD -> p_s %.2f-%.2f nm^-2" % (pia4.min(), pia4.max(), pia4.min() * 14.34, pia4.max() * 14.34))
kT = 0.025693
def Ufun(p, ps, G):
    U0, g = p; th = ps / G
    return U0 + kT * np.log(th / (1 - th)) + g * th
# residual in PIA direction: invert numerically is awkward; use U residual with effective sigma from local slope
def res(p, G):
    dUdps = kT * (1 / PS + 1 / (G - PS)) + p[1] / G
    sig = np.sqrt(0.004 ** 2 + (dUdps * uP * 14.34) ** 2)
    return (Ufun(p, PS, G) - U) / sig
print("\n Gamma(nm^-2)  U0(V)    g(eV)    g/Gamma(eV nm^2)  chi2/dof   U-rms(V)")
out = []
for G in (10.0, 12.0, 15.0, 20.0, 30.0, 50.0, 100.0, 1000.0):
    f = least_squares(res, [2.0, 1.0], args=(G,))
    J = f.jac; cov = np.linalg.inv(J.T @ J); dof = len(U) - 2; c2 = 2 * f.cost / dof
    se = np.sqrt(np.diag(cov) * c2)
    rms = np.sqrt(np.mean((Ufun(f.x, PS, G) - U) ** 2))
    out.append((G, *f.x, *se, c2))
    print(" %7.0f   %6.3f±%.3f  %6.3f±%.3f   %.4f±%.4f   %6.1f   %.3f" % (G, f.x[0], se[0], f.x[1], se[1], f.x[1] / G, se[1] / G, c2, rms))
# Gamma free (lower bound max p_s)
def res3(p):
    return res(p[:2], p[2])
f = least_squares(res3, [2.0, 3.0, 20.0], bounds=([0, -10, PS.max() * 1.001], [5, 50, 1e4]))
print("\nGamma free: U0 %.3f  g %.3f eV  Gamma %.1f nm^-2  chi2/dof %.1f" % (*f.x, 2 * f.cost / (len(U) - 3)))
# model-free slope for reference
k, b = np.polyfit(PS, U, 1)
print("linear dU/dp_s = %.4f V per h+ nm^-2 (eV nm^2)" % k)

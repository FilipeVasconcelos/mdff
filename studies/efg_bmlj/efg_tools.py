"""Functions shared by analyse.py , czjzek_etendu.py and taille.py : reading of the mdff outputs, Gaussian
isotropic model (GIM, Czjzek), extended Czjzek model (ECM)"""
import os
for v in ("OMP", "OPENBLAS", "MKL"): os.environ[v + "_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import minimize

RAB = 1.2       # A-B first shell (first minimum of g_AB)
NION = 1000

def blocks(f, c0, nc):
    """columns c0..c0+nc-1 (0 = species) of every configuration -> box , (conf , ion , nc)"""
    l = open(f, "rb").read().split(b"\n"); nion = int(l[0]); n = nion + 9; m = len(l) // n
    t = b" ".join(b" ".join(l[k * n + 9:(k + 1) * n]) for k in range(m)).replace(b"A", b"0").replace(b"B", b"1")
    return float(l[2].split()[0]), np.array(t.split(), float).reshape(m, nion, -1)[..., c0:c0 + nc]

def efgall(f):
    """EFG tensors with the sign of NMRFF (lefg_vasp_sign) : xx yy zz xy xz yz , traceless"""
    t = -blocks(f, 2, 6)[1]; t[..., :3] -= t[..., :3].mean(-1, keepdims=True); return t

def principal(t):
    """tensors (...,6) -> vzz , eta (same definitions as efg.f90)"""
    t = t.reshape(-1, 6); w = np.linalg.eigvalsh(t[:, [0, 3, 4, 3, 1, 5, 4, 5, 2]].reshape(-1, 3, 3))
    w = np.take_along_axis(w, np.argsort(abs(w), axis=1), 1)
    return w[:, 2], (w[:, 0] - w[:, 1]) / w[:, 2]

# ---- GIM , exact : P(v,eta) ~ v^4 eta (1 - eta^2/9) exp( -v^2 (1 + eta^2/3) / 8 ) for sigma = 1
GV, GE = np.linspace(0, 16, 1601), np.linspace(0, 1, 401)
_p = GV[:, None]**4 * GE * (1 - GE**2 / 9) * np.exp(-GV[:, None]**2 * (1 + GE**2 / 3) / 8)
gim_v, gim_e = np.trapezoid(_p, GE, axis=1), np.trapezoid(_p, GV, axis=0)
def _norm(x, p): c = np.concatenate([[0], np.cumsum((p[1:] + p[:-1]) / 2 * np.diff(x))]); return p / c[-1], c / c[-1]
gim_v, cdf_v = _norm(GV, gim_v); gim_e, cdf_e = _norm(GE, gim_e)       # gim_v : density of |vzz|
ETA_GIM = float(np.trapezoid(gim_e * GE, GE))

def ks(x, g, cdf):
    x = np.sort(x); n = len(x); c = np.interp(x, g, cdf)
    return max(abs(c - np.arange(n) / n).max(), abs(c - np.arange(1, n + 1) / n).max())
def sigma(v, e):      # rms of one U_i : sum U_i^2 = vzz^2 ( 1 + eta^2 / 3 ) / 4
    return np.sqrt(np.mean(v**2 * (1 + e**2 / 3)) / 20)

def stats(ve):
    """list of (v , e) per seed ; mean over seeds and standard error"""
    q = np.array([[(a > 0).mean(), b.mean(), sigma(a, b), ks(abs(a) / sigma(a, b), GV, cdf_v), ks(b, GE, cdf_e)] for a, b in ve])
    m, s = q.mean(0), q.std(0, ddof=1) / np.sqrt(len(q)) if len(q) > 1 else 0 * q[0]
    return {k: [round(float(x), 4), round(float(y), 4)] for k, x, y in zip(["frac_vzz_pos", "eta_mean", "sigma_U", "KS_vzz", "KS_eta"], m, s)}

def fit_ecm(v, e, nmc=60000):
    """extended Czjzek model  V = V0(vzz0,eta0) + sigma * GIM noise , fitted on the
    2D (vzz,eta) histogram ; returns vzz0 , eta0 , sigma"""
    u = np.random.default_rng(1).standard_normal((nmc, 5)); r3 = np.sqrt(3); s0 = sigma(v, e)
    g = np.stack([-u[:, 0] + r3 * u[:, 4], -u[:, 0] - r3 * u[:, 4], 2 * u[:, 0], r3 * u[:, 3], r3 * u[:, 1], r3 * u[:, 2]], 1)
    b = [np.linspace(-9 * s0, 9 * s0, 46), np.linspace(0, 1, 11)]
    h = np.histogram2d(v, e, b)[0] / len(v)
    def f(p):
        if not (0 <= p[1] <= 1 and p[2] > 0): return 9.
        m = np.histogram2d(*principal(p[2] * g + p[0] * np.array([-(1 - p[1]) / 2, -(1 + p[1]) / 2, 1, 0, 0, 0])), b)[0] / nmc
        return ((np.sqrt(h) - np.sqrt(m))**2).sum()
    sg = np.sign(np.median(v)); best = None
    for r in (0.5, 0.9):
        o = minimize(f, [sg * 2 * np.sqrt(5) * s0 * np.sqrt(1 - r * r), 0.2, r * s0], method="Nelder-Mead",
                     options=dict(xatol=2e-2, fatol=1e-5, maxiter=120))
        if best is None or o.fun < best.fun: best = o
    return [round(float(x), 3) for x in best.x] + [round(float(best.fun), 4)]


def smax(L, p):
    """highest peak of S(k) for |k| < 9 : about 2-4 for a liquid , much more for a crystal"""
    m = int(9 * L / 2 / np.pi); g = np.arange(-m, m + 1); K = np.array(np.meshgrid(np.arange(m + 1), g, g)).reshape(3, -1).T * 2 * np.pi / L
    k = np.linalg.norm(K, axis=1); K = K[(k > 1) & (k < 9)]
    return float((abs(np.exp(1j * K @ p.T).sum(1))**2).max() / len(p))

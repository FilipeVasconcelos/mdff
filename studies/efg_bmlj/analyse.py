#!/usr/bin/env python3
"""EFG distributions of the charged BMLJ : comparison with the Gaussian isotropic
model (GIM, Czjzek). Reads the mdff outputs only (TRAJFF, NMRFF).
usage : python3 analyse.py [runs directory]   -> results.json , efg_*.png"""
import sys, os, glob, json
import numpy as np
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
runs = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "runs")
CASES = [("q0.0_T1.0_shuffled", "espèces mélangées"), ("q0.0_T3.0", "sans charge, T = 3"),
         ("q0.0_T1.0", "sans charge, T = 1"), ("q0.0_T0.5", "sans charge, T = 0,5"),
         ("q0.0_T1.0_IS", "sans charge, trempé depuis T = 1"), ("q0.0_T0.5_IS", "sans charge, trempé depuis T = 0,5"), ("q0.2_T1.0", "q$_A$ = 0,2, T = 1"),
         ("q0.2_T1.0_IS", "q$_A$ = 0,2, trempé"), ("q0.4_T1.0", "q$_A$ = 0,4, T = 1"),
         ("q0.4_T1.0_IS", "q$_A$ = 0,4, trempé")]
RAB = 1.2     # A-B first shell (first minimum of g_AB)
NION, NA = 1000, 800

def nmrff(f):
    v = np.array([l.split()[2:] for l in open(f) if l[0] != "#"], float)
    return v.reshape(-1, NION, 4)[..., 2:]            # vzz , eta

def trajff(f):
    l = open(f).read().splitlines(); n = NION + 9
    L = float(l[2].split()[0])
    return L, np.array([[[float(x) for x in s.split()[1:4]] for s in l[k + 9:k + n]] for k in range(0, len(l) // n * n, n)])

def principal(U):
    """U (n,5) -> vzz , eta (same definitions as efg.f90)"""
    V = np.empty((len(U), 3, 3)); r3 = np.sqrt(3)
    V[:, 2, 2] = 2 * U[:, 0]; V[:, 0, 0] = -U[:, 0] + r3 * U[:, 4]; V[:, 1, 1] = -U[:, 0] - r3 * U[:, 4]
    V[:, 0, 2] = V[:, 2, 0] = r3 * U[:, 1]; V[:, 1, 2] = V[:, 2, 1] = r3 * U[:, 2]; V[:, 0, 1] = V[:, 1, 0] = r3 * U[:, 3]
    w = np.linalg.eigvalsh(V)
    w = np.take_along_axis(w, np.argsort(abs(w), axis=1), 1)
    return w[:, 2], (w[:, 0] - w[:, 1]) / w[:, 2]

rng = np.random.default_rng(0)
gim_v, gim_e = principal(rng.standard_normal((1000000, 5)))
gv, ge = np.sort(abs(gim_v)), np.sort(gim_e)
def ks(x, ref):
    x = np.sort(x); n = len(x); c = np.searchsorted(ref, x) / len(ref)
    return max(abs(c - np.arange(n) / n).max(), abs(c - np.arange(1, n + 1) / n).max())
def sigma(v, e):      # rms of one U_i : sum U_i^2 = vzz^2 ( 1 + eta^2 / 3 ) / 4
    return np.sqrt(np.mean(v**2 * (1 + e**2 / 3)) / 20)

def stats(v, e):
    """v , e : (seed , ion) ; mean over seeds and standard error"""
    q = [[(a > 0).mean(), b.mean(), sigma(a, b), ks(abs(a) / sigma(a, b), gv), ks(b, ge)] for a, b in zip(v, e)]
    q = np.array(q); m, s = q.mean(0), q.std(0, ddof=1) / np.sqrt(len(q)) if len(q) > 1 else 0 * q[0]
    return {k: [round(float(x), 4), round(float(y), 4)] for k, x, y in
            zip(["frac_vzz_pos", "eta_mean", "sigma_U", "KS_vzz", "KS_eta"], m, s)}

def efgall(f):
    """EFG tensors with the sign of NMRFF (lefg_vasp_sign) : xx yy zz xy xz yz"""
    l = open(f).read().splitlines(); n = NION + 9
    return -np.array([[s.split()[2:] for s in l[k + 9:k + n]] for k in range(0, len(l) // n * n, n)], float)

def fit_ecm(v, e, nmc=60000):
    """extended Czjzek model  V = V0(vzz0,eta0) + sigma * GIM noise , fitted on the
    2D (vzz,eta) histogram ; returns vzz0 , eta0 , sigma"""
    g = np.random.default_rng(1).standard_normal((nmc, 5)); s0 = sigma(v, e)
    b = [np.linspace(-9 * s0, 9 * s0, 46), np.linspace(0, 1, 11)]
    h = np.histogram2d(v, e, b)[0] / len(v)
    def f(p):
        if not (0 <= p[1] <= 1 and p[2] > 0): return 9.
        U = p[2] * g; U = U + np.array([p[0] / 2, 0, 0, 0, p[0] * p[1] / (2 * np.sqrt(3))])
        m = np.histogram2d(*principal(U), b)[0] / nmc
        return ((np.sqrt(h) - np.sqrt(m))**2).sum()
    sg = np.sign(np.median(v)); best = None
    for r in (0.5, 0.9):
        o = minimize(f, [sg * 2 * np.sqrt(5) * s0 * np.sqrt(1 - r * r), 0.2, r * s0], method="Nelder-Mead",
                     options=dict(xatol=2e-2, fatol=1e-5, maxiter=120))
        if best is None or o.fun < best.fun: best = o
    return [round(float(x), 3) for x in best.x] + [round(float(best.fun), 4)]

data, res = {}, {"GIM": {"frac_vzz_pos": 0.5, "eta_mean": float(ge.mean())}}
for c, lab in CASES:
    D = [os.path.dirname(f) for f in sorted(glob.glob(f"{runs}/s*/{c}/DTIBUFF"))]   # finished cases
    if not D: continue
    N = [nmrff(d + "/NMRFF") for d in D]
    nb, na, vc, noise = [], [], [], []       # vc , noise : A ions with one B contact
    for d in D:
        T = efgall(d + "/EFGALL")
        L, P = trajff(d + "/TRAJFF"); x = []; y = []
        for ic, p in enumerate(P):
            r = p[:NA, None] - p[None, NA:]; r -= L * np.round(r / L); s = (r**2).sum(-1) < RAB**2
            x.append(s.sum(1)); y.append(s.sum(0))
            i = np.where(x[-1] == 1)[0]; w = r[i, s[i].argmax(1)]; w2 = (w**2).sum(1)
            C = -4 * np.array([(3 * w[:, a] * w[:, b] - (a == b) * w2) / w2**2.5 for a, b in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))]).T
            R = T[ic, i] - C ; vc.append(-8 / w2**1.5)
            noise.append((R[:, :3]**2).sum(1) + 2 * (R[:, 3:]**2).sum(1))    # = 6 sum U_i^2
        nb.append(np.array(x)); na.append(np.array(y))
    r = {}
    for sp, sl in (("A", slice(0, NA)), ("B", slice(NA, None))):
        v = np.array([n[:, sl, 0].ravel() for n in N]); e = np.array([n[:, sl, 1].ravel() for n in N])
        r[sp] = stats(v, e); data[c, sp] = v.ravel(), e.ravel()
    k = np.array(nb).ravel(); v, e = data[c, "A"]
    data[c, "nB"] = k
    r["A_by_nB"] = {int(i): {"pct": round(100 * float((k == i).mean()), 1), "frac_vzz_pos": round(float((v[k == i] > 0).mean()), 3),
                             "eta_mean": round(float(e[k == i].mean()), 3), "absvzz": round(float(abs(v[k == i]).mean()), 2)}
                    for i in range(k.max() + 1) if (k == i).sum() > 200}
    vc, noise = np.concatenate(vc), np.concatenate(noise)
    r["A_one_contact"] = {"true_vzz0": round(float(vc.mean()), 2), "true_vzz0_std": round(float(vc.std()), 2), "true_sigma": round(float(np.sqrt(noise.mean() / 30)), 2),
                          "ecm_fit_vzz0_eta0_sigma_dist": fit_ecm(v[k == 1], e[k == 1])}
    r["nA_around_B"] = [round(float(np.mean(na)), 2), round(float(np.std(na)), 2)]
    r["nB_around_A"] = [round(float(k.mean()), 2), round(float(k.std()), 2)]
    res[c] = r
json.dump(res, open(here + "/results.json", "w"), indent=1)

print(f"GIM : <eta> = {ge.mean():.4f}")
print(f"{'case':22s} sp  P(Vzz>0)        <eta>           sigma_U        KS_V   KS_eta")
for c, _ in CASES:
    if c in res:
        for sp in "AB":
            r = res[c][sp]; print(f"{c:22s} {sp} " + " ".join(f"{r[k][0]:7.3f}+-{r[k][1]:5.3f}" for k in ["frac_vzz_pos", "eta_mean", "sigma_U"]) + f"  {r['KS_vzz'][0]:.3f} {r['KS_eta'][0]:.3f}")
        print("   ", {i: (x["pct"], x["frac_vzz_pos"], x["eta_mean"]) for i, x in res[c]["A_by_nB"].items()}, "nA(B)", res[c]["nA_around_B"]); print("    1 contact :", res[c]["A_one_contact"])

# ---- figures
col = ["#8d99a6", "#257de0", "#f47230", "#00b894"]
sel = [c for c in ("q0.0_T1.0_shuffled", "q0.0_T1.0_IS", "q0.2_T1.0_IS", "q0.4_T1.0_IS") if (c, "A") in data]
lab = dict(CASES); lab["q0.0_T1.0_IS"] = "sans charge, trempé"
fig, ax = plt.subplots(2, 2, figsize=(10, 7.5))
bv, be = np.linspace(-9, 9, 73), np.linspace(0, 1, 26)
for i, sp in enumerate("AB"):
    for j, (b, g) in enumerate(((bv, gim_v), (be, gim_e))):
        h, _ = np.histogram(g, b, density=True); ax[i, j].plot((b[1:] + b[:-1]) / 2, h, "k--", lw=1.6, label="modèle de Czjzek")
    for c, k in zip(sel, col):
        v, e = data[c, sp]
        for j, (b, x) in enumerate(((bv, v / sigma(v, e)), (be, e))):
            h, _ = np.histogram(x, b, density=True); ax[i, j].plot((b[1:] + b[:-1]) / 2, h, color=k, lw=1.8, label=lab[c])
    ax[i, 0].set_title(f"{sp} ({'majoritaire' if sp == 'A' else 'minoritaire'}) : V$_{{zz}}$"); ax[i, 1].set_title(f"{sp} : asymétrie η")
    ax[i, 0].set_xlabel("V$_{zz}$ / σ"); ax[i, 1].set_xlabel("η"); ax[i, 0].set_ylabel("densité de probabilité")
for a in ax.ravel(): a.set_ylim(0); a.spines[["top", "right"]].set_visible(False)
ax[0, 1].legend(frameon=False, fontsize=8.5, loc="lower right")
fig.tight_layout(); fig.savefig(here + "/efg_distributions.png", dpi=170)

#!/usr/bin/env python3
"""EFG distributions of probe charges in BMLJ structures : comparison with the Gaussian
isotropic model (GIM, Czjzek). Reads the mdff outputs only (TRAJFF, EFGALL_q, EFGALL_B).
usage : python3 analyse.py [runs directory]   -> table on stdout , results.json , fig_*.png"""
import os, sys, glob, json
for v in ("OMP", "OPENBLAS", "MKL"): os.environ[v + "_NUM_THREADS"] = "1"
from multiprocessing import Pool
import numpy as np
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
runs = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "runs")
XS = ("0.9", "0.8", "0.7", "0.6", "0.5")
STATES = ("rho1.2_T1.0_shuffled", "rho1.2_T3.0", "rho1.2_T1.0", "rho1.2_T0.7", "rho1.2_T0.5", "rho1.2_T1.0_IS", "rho1.2_T0.5_IS", "rho1.0_T1.0", "rho1.3_T1.0")
SCAN = ("rho1.2_T1.0", "rho1.2_T1.0_shuffled")
RATIOS = (-8, -4, -2, -1, -0.5, -0.25, -0.125, 0)     # q_B / q_A at fixed structure
RAB = 1.2       # A-B first shell (first minimum of g_AB)
NION = 1000
CRYSTAL = 100   # S(k) peak above which a case is not amorphous

def blocks(f, c0, nc):
    """columns c0..c0+nc-1 (0 = species) of every configuration -> box , (conf , ion , nc)"""
    l = open(f, "rb").read().split(b"\n"); n = NION + 9; m = len(l) // n
    t = b" ".join(b" ".join(l[k * n + 9:(k + 1) * n]) for k in range(m)).replace(b"A", b"0").replace(b"B", b"1")
    return float(l[2].split()[0]), np.array(t.split(), float).reshape(m, NION, -1)[..., c0:c0 + nc]

def efgall(f):
    """EFG tensors with the sign of NMRFF (lefg_vasp_sign) : xx yy zz xy xz yz , traceless"""
    t = -blocks(f, 2, 6)[1]; t[..., :3] -= t[..., :3].mean(-1, keepdims=True); return t

def principal(t):
    """tensors (...,6) -> vzz , eta (same definitions as efg.f90)"""
    t = t.reshape(-1, 6); w = np.linalg.eigvalsh(t[:, [0, 3, 4, 3, 1, 5, 4, 5, 2]].reshape(-1, 3, 3))
    w = np.take_along_axis(w, np.argsort(abs(w), axis=1), 1)
    return w[:, 2], (w[:, 0] - w[:, 1]) / w[:, 2]

# ---- GIM , exact : P(v,eta) ~ v^4 eta (1 - eta^2/9) exp( -v^2 (1 + eta^2/3) / 8 ) for sigma = 1
_v, _e = np.linspace(0, 16, 1601), np.linspace(0, 1, 401)
_p = _v[:, None]**4 * _e * (1 - _e**2 / 9) * np.exp(-_v[:, None]**2 * (1 + _e**2 / 3) / 8)
gim_v, gim_e = np.trapezoid(_p, _e, axis=1), np.trapezoid(_p, _v, axis=0)
def _norm(x, p): c = np.concatenate([[0], np.cumsum((p[1:] + p[:-1]) / 2 * np.diff(x))]); return p / c[-1], c / c[-1]
gim_v, cdf_v = _norm(_v, gim_v); gim_e, cdf_e = _norm(_e, gim_e)       # gim_v : density of |vzz|
ETA_GIM = float(np.trapezoid(gim_e * _e, _e))

def ks(x, g, cdf):
    x = np.sort(x); n = len(x); c = np.interp(x, g, cdf)
    return max(abs(c - np.arange(n) / n).max(), abs(c - np.arange(1, n + 1) / n).max())
def sigma(v, e):      # rms of one U_i : sum U_i^2 = vzz^2 ( 1 + eta^2 / 3 ) / 4
    return np.sqrt(np.mean(v**2 * (1 + e**2 / 3)) / 20)

def stats(ve):
    """list of (v , e) per seed ; mean over seeds and standard error"""
    q = np.array([[(a > 0).mean(), b.mean(), sigma(a, b), ks(abs(a) / sigma(a, b), _v, cdf_v), ks(b, _e, cdf_e)] for a, b in ve])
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

BV, BE = np.linspace(-9, 9, 121), np.linspace(0, 1, 41)       # vzz / sigma , eta
BN = np.linspace(-9, 9, 91)
def case(c):
    x = float(c[1:4]); NA = round(NION * x); qB = -x / (1 - x)
    D = [os.path.dirname(f) for f in sorted(glob.glob(f"{runs}/s*/{c}/EFGALL_q"))]
    if not D: return c, None, None
    ve, nb, vc, noise, pk, scan = {"A": [], "B": []}, [], [], [], [], {}
    sl = {"A": slice(0, NA), "B": slice(NA, None)}
    for d in D:
        T = efgall(d + "/EFGALL_q"); L, P = blocks(d + "/TRAJFF", 1, 3); pk.append(smax(L, P[-1]))
        for sp in "AB": ve[sp].append(principal(T[:, sl[sp]]))
        for ic, p in enumerate(P):
            w = p[:NA, None] - p[None, NA:]; w -= L * np.round(w / L); s = (w**2).sum(-1) < RAB**2; nb.append(s.sum(1))
            i = np.where(nb[-1] == 1)[0]; w = w[i, s[i].argmax(1)]; w2 = (w**2).sum(1)
            C = qB * np.array([(3 * w[:, a] * w[:, b] - (a == b) * w2) / w2**2.5 for a, b in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))]).T
            R = T[ic, i] - C; vc.append(2 * qB / w2**1.5); noise.append((R[:, :3]**2).sum(1) + 2 * (R[:, 3:]**2).sum(1))
        if c[5:] in SCAN:       # same structures , other charges : V = q_A V_A + q_B V_B , one configuration out of 5
            B = efgall(d + "/EFGALL_B")[::5]; A = T[::5] - qB * B
            for sp in "AB":
                for a in RATIOS: scan.setdefault((sp, a), []).append(principal(A[:, sl[sp]] + a * B[:, sl[sp]]))
    r = {"n_conf": len(D) * len(P), "S_max": [round(z, 1) for z in pk]}; h = {}
    nb = np.concatenate(nb); r["nB_around_A"] = [round(float(nb.mean()), 2), round(float(nb.std()), 2)]
    for sp in "AB":
        r[sp] = stats(ve[sp]); v, e = (np.concatenate(z) for z in zip(*ve[sp])); s = sigma(v, e)
        h[sp] = np.histogram(v / s, BV)[0] / len(v) / np.diff(BV), np.histogram(e, BE)[0] / len(v) / np.diff(BE)
        if scan: r[sp]["scan_qB_over_qA"] = {str(a): {k: z for k, z in stats(scan[sp, a]).items() if k in ("frac_vzz_pos", "eta_mean")} for a in RATIOS}
        if sp == "A":
            r["A_by_nB"] = {int(i): {"pct": round(100 * float((nb == i).mean()), 1), "frac_vzz_pos": round(float((v[nb == i] > 0).mean()), 3), "eta_mean": round(float(e[nb == i].mean()), 3)}
                            for i in range(nb.max() + 1) if (nb == i).mean() > 0.005}
            h["nB"] = [np.histogram(v[m] / s, BN)[0] / len(v) / np.diff(BN) for m in (nb >= 0, nb == 0, nb == 1, nb == 2, nb > 2)] + [[float(m.mean()) for m in (nb == 0, nb == 1, nb == 2, nb > 2)]]
            if (nb == 1).mean() > 0.1:
                r["A_one_contact"] = {"true_vzz0": round(float(np.concatenate(vc).mean()), 2), "true_sigma": round(float(np.sqrt(np.concatenate(noise).mean() / 30)), 2),
                                      "ecm_fit_vzz0_eta0_sigma_dist": fit_ecm(v[nb == 1], e[nb == 1])}
    return c, r, h

with Pool(4) as pool: out = pool.map(case, [f"x{x}_{st}" for x in XS for st in STATES], chunksize=1)
res = {"GIM": {"frac_vzz_pos": 0.5, "eta_mean": round(ETA_GIM, 4)}}; H = {}
for c, r, h in out:
    if r is None: continue
    res[c] = r; H[c] = h
    print(f"{c}   n_conf {r['n_conf']}   S_max {r['S_max']}   n_B(A) {r['nB_around_A']}")
    for sp in "AB":
        q = r[sp]; print(f"   {sp} " + "  ".join(f"{n} {q[n][0]:.4f}+-{q[n][1]:.4f}" for n in ("frac_vzz_pos", "eta_mean", "sigma_U")) + f"  KS_V {q['KS_vzz'][0]:.3f} KS_eta {q['KS_eta'][0]:.3f}")
    print("   A by nB", {i: tuple(z.values()) for i, z in r["A_by_nB"].items()})
    if "A_one_contact" in r: print("   one contact", r["A_one_contact"])
    for sp in "AB":
        if "scan_qB_over_qA" in r[sp]: print(f"   {sp} qB/qA", {a: (z["frac_vzz_pos"][0], z["eta_mean"][0]) for a, z in r[sp]["scan_qB_over_qA"].items()})
json.dump(res, open(here + "/results.json", "w"), indent=1)

# ---- figures (crystallised cases are left out)
NAME = {"0.9": "90:10", "0.8": "80:20", "0.7": "70:30", "0.6": "60:40", "0.5": "50:50"}
C4 = ("#d63031", "#f4a030", "#00b894", "#257de0")
CX = ("#8e44ad", *C4)      # one colour per composition
ok = lambda c: c in res and max(res[c]["S_max"]) < CRYSTAL
mid = lambda b: (b[1:] + b[:-1]) / 2
def clean(a): a.set_ylim(0); a.spines[["top", "right"]].set_visible(False)
def panel(name, rows):
    """rows : (title , [(case , label , colour)]) ; columns = A vzz , A eta , B vzz , B eta"""
    fig, ax = plt.subplots(len(rows), 4, figsize=(15, 3.5 * len(rows)), squeeze=False)
    for a, (t, cs) in zip(ax, rows):
        for j, sp in ((0, "A"), (2, "B")):
            for c, l, k in cs:
                if not ok(c): continue
                for m, b in enumerate((BV, BE)): a[j + m].plot(mid(b), H[c][sp][m], color=k, lw=1.7, label=l)
            a[j].plot(np.r_[-_v[::-1], _v], np.r_[gim_v[::-1], gim_v] / 2, "k--", lw=1.2, label="modèle de Czjzek"); a[j + 1].plot(_e, gim_e, "k--", lw=1.2, label="modèle de Czjzek")
            a[j].set_xlim(-9, 9); a[j].set_title(f"{t}V$_{{zz}}$ de {sp}", fontsize=10.5); a[j + 1].set_title(f"{t}η de {sp}", fontsize=10.5)
            a[j].set_xlabel("V$_{zz}$ / σ"); a[j + 1].set_xlabel("η")
        a[1].legend(frameon=False, fontsize=8, loc="lower right"); a[0].set_ylabel("densité de probabilité")
        for z in a: clean(z)
    fig.tight_layout(); fig.savefig(f"{here}/{name}", dpi=130); plt.close(fig)
panel("fig_composition.png", [("", [(f"x{x}_rho1.2_T1.0", NAME[x], k) for x, k in zip(XS, CX)])])
panel("fig_temperature.png", [(NAME[x] + " : ", [(f"x{x}_rho1.2_T{t}", "T = " + t.replace(".0", "").replace(".", ","), k) for t, k in zip(("3.0", "1.0", "0.7", "0.5"), C4)]) for x in XS])
panel("fig_densite.png", [(NAME[x] + " : ", [(f"x{x}_rho{r}_T1.0", "ρ = " + r.replace(".", ","), k) for r, k in zip(("1.0", "1.2", "1.3"), (C4[0], C4[2], C4[3]))]) for x in ("0.8", "0.5")])

fig, ax = plt.subplots(1, len(XS), figsize=(16, 3.7), sharey=True)
for a, x in zip(ax, XS):
    if not ok(f"x{x}_rho1.2_T1.0"): continue
    *h, f = H[f"x{x}_rho1.2_T1.0"]["nB"]
    for z, l, k in zip(h, ["tous les A"] + [f"{n} ({100 * q:.0f} %)" for n, q in zip(("0 voisin B", "1 voisin B", "2 voisins B", "3 et plus"), f)], ("k", *C4)):
        a.plot(mid(BN), z, color=k, lw=1.7, label=l)
    a.set_title(f"{NAME[x]} : V$_{{zz}}$ de A, T = 1", fontsize=10.5); a.set_xlabel("V$_{zz}$ / σ"); a.legend(frameon=False, fontsize=7.5, loc="upper right"); a.spines[["top", "right"]].set_visible(False)
ax[0].set_ylim(0, 1.25 * ax[0].dataLim.y1); ax[0].set_ylabel("densité de probabilité"); fig.tight_layout(); fig.savefig(here + "/fig_voisins.png", dpi=130)

fig, ax = plt.subplots(1, 4, figsize=(15, 3.7))
for j, sp in ((0, "A"), (2, "B")):
    for x, k in zip(XS, CX):
        if not ok(f"x{x}_rho1.2_T1.0"): continue
        z = res[f"x{x}_rho1.2_T1.0"][sp]["scan_qB_over_qA"]; q = [a for a in RATIOS if a < 0]
        for m, n in enumerate(("frac_vzz_pos", "eta_mean")): ax[j + m].plot([-a for a in q], [z[str(a)][n][0] for a in q], "o-", ms=4, color=k, label=NAME[x])
    for a, g, l in zip(ax[j:], (0.5, ETA_GIM), (f"P(V$_{{zz}}$ > 0) de {sp}", f"η moyen de {sp}")):
        a.axhline(g, color="k", lw=1.2, ls="--"); a.set_xscale("log", base=2); a.set_xlabel("− q$_B$ / q$_A$ (structure fixée, T = 1)"); a.set_title(l, fontsize=10.5); a.spines[["top", "right"]].set_visible(False)
ax[0].legend(frameon=False, fontsize=8.5); fig.tight_layout(); fig.savefig(here + "/fig_charges.png", dpi=130)

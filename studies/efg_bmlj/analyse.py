#!/usr/bin/env python3
"""EFG distributions of probe charges in BMLJ structures : comparison with the Gaussian
isotropic model (GIM, Czjzek). Reads the mdff outputs only (TRAJFF, EFGALL_q, EFGALL_B).
usage : python3 analyse.py [runs directory]   -> results.json , fig_*.png"""
import sys, os, glob, json
import numpy as np
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
runs = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "runs")
STATES = [("rho1.2_T1.0_shuffled", "espèces mélangées, T = 1"), ("rho1.2_T3.0", "ρ = 1,2, T = 3"), ("rho1.2_T1.0", "ρ = 1,2, T = 1"),
          ("rho1.2_T0.7", "ρ = 1,2, T = 0,7"), ("rho1.2_T0.5", "ρ = 1,2, T = 0,5"), ("rho1.2_T1.0_IS", "ρ = 1,2, trempé depuis T = 1"),
          ("rho1.2_T0.5_IS", "ρ = 1,2, trempé depuis T = 0,5"), ("rho1.0_T1.0", "ρ = 1,0, T = 1"), ("rho1.3_T1.0", "ρ = 1,3, T = 1")]
RAB = 1.2     # A-B first shell (first minimum of g_AB)
NION = 1000

def blocks(f, c0, nc):
    l = open(f).read().splitlines(); n = NION + 9
    return float(l[2].split()[0]), np.array([" ".join(l[k + 9:k + n]).split() for k in range(0, len(l) // n * n, n)]).reshape(len(l) // n, NION, -1)[..., c0:c0 + nc].astype(float)

def efgall(f):
    """EFG tensors with the sign of NMRFF (lefg_vasp_sign) : xx yy zz xy xz yz , traceless"""
    t = -blocks(f, 2, 6)[1]; t[..., :3] -= t[..., :3].mean(-1, keepdims=True); return t

def diag(t):
    """tensors (...,6) -> vzz , eta"""
    s3 = np.sqrt(3.)
    return principal(np.stack([t[..., 2] / 2, t[..., 4] / s3, t[..., 5] / s3, t[..., 3] / s3, (t[..., 0] - t[..., 1]) / (2 * s3)], -1).reshape(-1, 5))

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


def smax(L, p):
    """highest peak of S(k) for |k| < 9 : about 2-4 for a liquid , much more for a crystal"""
    m = int(9 * L / 2 / np.pi); g = np.arange(-m, m + 1); K = np.array(np.meshgrid(np.arange(m + 1), g, g)).reshape(3, -1).T * 2 * np.pi / L
    k = np.linalg.norm(K, axis=1); K = K[(k > 1) & (k < 9)]
    return float((abs(np.exp(1j * K @ p.T).sum(1))**2).max() / len(p))

data, res = {}, {"GIM": {"frac_vzz_pos": 0.5, "eta_mean": round(float(ge.mean()), 4)}}
RATIOS = np.array([-8, -4, -2, -1, -0.5, -0.25, -0.125, 0, 0.25, 0.5, 1, 2, 4])
for x in ("0.8", "0.5"):
    NA = round(1000 * float(x)); qB = -NA / (1000 - NA)
    for st, lab in STATES:
        c = f"x{x}_{st}"
        D = [os.path.dirname(f) for f in sorted(glob.glob(f"{runs}/s*/{c}/DTIBUFF")) if os.path.exists(os.path.dirname(f) + "/EFGALL_q")]
        if not D: continue
        Tq = [efgall(d + "/EFGALL_q") for d in D]; TB = [efgall(d + "/EFGALL_B") for d in D]
        r, nb, vc, noise, pk = {}, [], [], [], []
        for d, T in zip(D, Tq):
            L, P = blocks(d + "/TRAJFF", 1, 3); pk.append(smax(L, P[-1]))
            for ic, p in enumerate(P):
                w = p[:NA, None] - p[None, NA:]; w -= L * np.round(w / L); s = (w**2).sum(-1) < RAB**2; nb.append(s.sum(1))
                i = np.where(nb[-1] == 1)[0]; w = w[i, s[i].argmax(1)]; w2 = (w**2).sum(1)
                C = qB * np.array([(3 * w[:, a] * w[:, b] - (a == b) * w2) / w2**2.5 for a, b in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))]).T
                R = T[ic, i] - C; vc.append(2 * qB / w2**1.5); noise.append((R[:, :3]**2).sum(1) + 2 * (R[:, 3:]**2).sum(1))
        for sp, sl in (("A", slice(0, NA)), ("B", slice(NA, None))):
            ve = np.array([diag(t[:, sl]) for t in Tq]); r[sp] = stats(ve[:, 0], ve[:, 1]); data[c, sp] = ve[:, 0].ravel(), ve[:, 1].ravel()
            if st in ("rho1.2_T1.0", "rho1.2_T1.0_shuffled"):       # same structures , other charges : V = q_A V_A + q_B V_B
                r[sp]["scan_qB_over_qA"] = {}
                for a in RATIOS:
                    z = np.array([diag((q[:, sl] - qB * b[:, sl]) + a * b[:, sl]) for q, b in zip(Tq, TB)])
                    r[sp]["scan_qB_over_qA"][str(a)] = {k: v for k, v in stats(z[:, 0], z[:, 1]).items() if k in ("frac_vzz_pos", "eta_mean")}
        k = np.concatenate(nb); v, e = data[c, "A"]; vc, noise = np.concatenate(vc), np.concatenate(noise)
        r["A_by_nB"] = {int(i): {"pct": round(100 * float((k == i).mean()), 1), "frac_vzz_pos": round(float((v[k == i] > 0).mean()), 3), "eta_mean": round(float(e[k == i].mean()), 3)}
                        for i in range(k.max() + 1) if (k == i).mean() > 0.005}
        r["nB_around_A"] = [round(float(k.mean()), 2), round(float(k.std()), 2)]
        r["S_max"] = [round(x_, 1) for x_ in pk]
        if (k == 1).mean() > 0.1:
            r["A_one_contact"] = {"true_vzz0": round(float(vc.mean()), 2), "true_sigma": round(float(np.sqrt(noise.mean() / 30)), 2), "ecm_fit_vzz0_eta0_sigma_dist": fit_ecm(v[k == 1], e[k == 1])}
        res[c] = r
        print(f"{c}   S_max {r['S_max']}   n_B(A) {r['nB_around_A']}")
        for sp in "AB":
            q = r[sp]; print(f"   {sp} " + "  ".join(f"{n} {q[n][0]:.3f}+-{q[n][1]:.3f}" for n in ("frac_vzz_pos", "eta_mean", "sigma_U")) + f"  KS_V {q['KS_vzz'][0]:.3f} KS_eta {q['KS_eta'][0]:.3f}")
        print("   A by nB", {i: tuple(z.values()) for i, z in r["A_by_nB"].items()})
        if "A_one_contact" in r: print("   one contact", r["A_one_contact"])
json.dump(res, open(here + "/results.json", "w"), indent=1)

# ---- figures
bv, be = np.linspace(-9, 9, 73), np.linspace(0, 1, 26)
def panel(name, keys, titles):
    """keys : list of (case, label, colour) per row ; columns = A vzz , A eta , B vzz , B eta"""
    fig, ax = plt.subplots(len(keys), 4, figsize=(15, 3.6 * len(keys)), squeeze=False)
    for a, ks_, t in zip(ax, keys, titles):
        for j, sp in ((0, "A"), (2, "B")):
            for m, (b, g) in enumerate(((bv, gim_v), (be, gim_e))):
                h, _ = np.histogram(g, b, density=True); a[j + m].plot((b[1:] + b[:-1]) / 2, h, "k--", lw=1.5, label="modèle de Czjzek")
            for c, l, k in ks_:
                if (c, sp) not in data: continue
                v, e = data[c, sp]
                for m, (b, z) in enumerate(((bv, v / sigma(v, e)), (be, e))):
                    h, _ = np.histogram(z, b, density=True); a[j + m].plot((b[1:] + b[:-1]) / 2, h, color=k, lw=1.7, label=l)
            a[j].set_title(f"{t} : V$_{{zz}}$ de {sp}", fontsize=10.5); a[j + 1].set_title(f"{t} : η de {sp}", fontsize=10.5)
            a[j].set_xlabel("V$_{zz}$ / σ"); a[j + 1].set_xlabel("η")
        a[1].legend(frameon=False, fontsize=8, loc="lower right"); a[0].set_ylabel("densité de probabilité")
        for z in a: z.set_ylim(0); z.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{here}/{name}", dpi=130); plt.close(fig)
XT = (("0.8", "80:20"), ("0.5", "50:50"))
panel("fig_temperature.png", [[(f"x{x}_rho1.2_{s}", l, k) for s, l, k in (("T1.0_shuffled", "espèces mélangées", "#8d99a6"), ("T3.0", "T = 3", "#f47230"), ("T1.0", "T = 1", "#257de0"), low)]
      for x, low in (("0.8", ("T0.5", "T = 0,5", "#00b894")), ("0.5", ("T0.7", "T = 0,7", "#00b894")))], [t for _, t in XT])
panel("fig_densite.png", [[(f"x{x}_rho{r}_T1.0", l, k) for r, l, k in (("1.0", "ρ = 1,0", "#f47230"), ("1.2", "ρ = 1,2", "#257de0"), ("1.3", "ρ = 1,3", "#00b894"))] for x, _ in XT], [t for _, t in XT])
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for (x, t), ls in zip(XT, ("-", "--")):
    for sp, k in (("A", "#257de0"), ("B", "#f47230")):
        c = f"x{x}_rho1.2_T1.0"
        if c not in res: continue
        z = res[c][sp]["scan_qB_over_qA"]; q = -np.array([float(i) for i in z if float(i) < 0])
        for a, n in zip(ax, ("frac_vzz_pos", "eta_mean")): a.plot(q, [z[str(-i)][n][0] for i in q], ls, marker="o", ms=4, color=k, label=f"{t}, {sp}")
for a, g, l in zip(ax, (0.5, ge.mean()), ("P(V$_{zz}$ > 0)", "η moyen")):
    a.axhline(g, color="k", lw=1.2, ls=":"); a.set_xscale("log", base=2); a.set_xlabel("− q$_B$ / q$_A$ (structure fixée)"); a.set_ylabel(l); a.spines[["top", "right"]].set_visible(False)
ax[0].legend(frameon=False, fontsize=8.5); fig.tight_layout(); fig.savefig(here + "/fig_charges.png", dpi=150)

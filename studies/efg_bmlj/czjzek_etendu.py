#!/usr/bin/env python3
"""Can the extended Czjzek model (ECM) describe the EFG of A in the A-rich liquids ?
Four models are compared with the simulation (rho = 1.2 , T = 1) :
  GIM       : Czjzek , width of the simulation
  ECM       : one local tensor + isotropic Gaussian noise , fitted on all the A
  ECM_by_nB : one ECM for each number of B neighbours (0 , 1 , 2 , 3 and more)
  contacts  : EFG of the B neighbours at their simulated positions + isotropic Gaussian
              noise ; no fit , the width is that of the rest of the EFG in the simulation
misfit = 1/2 sum |p_model - p_simulation| : fraction of the sites at the wrong place
usage : python3 czjzek_etendu.py [runs directory]  -> table on stdout , czjzek_etendu.json , fig_czjzek_etendu.png"""
import os, sys, glob, json
from multiprocessing import Pool
from efg_tools import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
runs = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "runs")
XS = {"0.9": "90:10", "0.8": "80:20", "0.7": "70:30"}
NMC, STEP = 400000, 2        # samples of a model , one configuration out of STEP
COMP = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
BE = np.linspace(0, 1, 41)

def noise(n):
    u = np.random.default_rng(3).standard_normal((n, 5)); r3 = np.sqrt(3)
    return np.stack([-u[:, 0] + r3 * u[:, 4], -u[:, 0] - r3 * u[:, 4], 2 * u[:, 0], r3 * u[:, 3], r3 * u[:, 1], r3 * u[:, 2]], 1)

def case(x):
    NA = round(NION * float(x)); qB = -NA / (NION - NA); T, C, N = [], [], []
    for f in sorted(glob.glob(f"{runs}/s*/x{x}_rho1.2_T1.0/EFGALL_q")):
        T.append(efgall(f)[::STEP, :NA].reshape(-1, 6)); L, P = blocks(os.path.dirname(f) + "/TRAJFF", 1, 3)
        for p in P[::STEP]:       # EFG of the B neighbours
            w = p[:NA, None] - p[None, NA:]; w -= L * np.round(w / L); r2 = (w**2).sum(-1); s = r2 < RAB**2
            q = np.where(s, qB / r2**2.5, 0); N.append(s.sum(1)); C.append(np.stack([(q * (3 * w[..., a] * w[..., b] - (a == b) * r2)).sum(1) for a, b in COMP], 1))
    T, C, N = np.concatenate(T), np.concatenate(C), np.concatenate(N); v, e = principal(T); s = sigma(v, e); bv = np.linspace(-9, 9, 91) * s; g = noise(NMC)
    hist = lambda v, e: (np.histogram(v, bv)[0] / len(v), np.histogram(e, BE)[0] / len(e))
    ecm = lambda p: principal(p[2] * g + p[0] * np.array([-(1 - p[1]) / 2, -(1 + p[1]) / 2, 1, 0, 0, 0]))
    miss = lambda m, o: [round(float(abs(a - b).sum() / 2), 3) for a, b in zip(m, o)]
    p1 = fit_ecm(v, e); obs = hist(v, e); H = {"GIM": hist(*principal(s * g)), "ECM": hist(*ecm(p1))}; r = {"ECM_fit": p1[:3], "classes": {}}
    by, ct = [0, 0], [0, 0]; rng = np.random.default_rng(5)
    for n, m in (("0", N == 0), ("1", N == 1), ("2", N == 2), ("3+", N > 2)):
        o = hist(v[m], e[m]); p = fit_ecm(v[m], e[m])[:3] if n != "0" else [0, 0, round(float(sigma(v[m], e[m])), 3)]; w = m.mean()
        R = T[m] - C[m]; sr = np.sqrt(((R[:, :3]**2).sum(1) + 2 * (R[:, 3:]**2).sum(1)).mean() / 30)
        h1, h2 = hist(*ecm(p)), hist(*principal(C[rng.choice(np.where(m)[0], NMC)] + sr * g))
        by = [a + w * b for a, b in zip(by, h1)]; ct = [a + w * b for a, b in zip(ct, h2)]
        r["classes"][n] = {"fraction": round(float(w), 3), "ECM_vzz0_eta0_sigma": p, "sigma_rest": round(float(sr), 2), "misfit_ECM": miss(h1, o), "misfit_contacts": miss(h2, o)}
    H["ECM_by_nB"], H["contacts"] = by, ct; k = len(v) // 2
    r["misfit_vzz_eta"] = {n: miss(h, obs) for n, h in H.items()}; r["misfit_vzz_eta"]["half_vs_half"] = miss(hist(v[:k], e[:k]), hist(v[k:], e[k:]))
    return r, obs, H, bv

with Pool(3) as pool: out = dict(zip(XS, pool.map(case, XS)))
json.dump({XS[x]: o[0] for x, o in out.items()}, open(here + "/czjzek_etendu.json", "w"), indent=1)
for x, (r, *_) in out.items():
    print(XS[x], "  misfit (vzz , eta)", r["misfit_vzz_eta"], "  ECM vzz0 eta0 sigma", r["ECM_fit"])
    for n, c in r["classes"].items(): print("   n_B", n, c)

STYLE = (("GIM", "Czjzek", "#8d99a6", "--"), ("ECM", "un seul Czjzek étendu", "#d63031", "-"), ("ECM_by_nB", "somme de 4 modèles (0, 1, 2, 3+ voisins B)", "#257de0", "-"), ("contacts", "voisins B simulés + bruit gaussien", "#00b894", "--"))
fig, ax = plt.subplots(len(XS), 2, figsize=(11, 3.7 * len(XS)))
for a, (x, (r, obs, H, bv)) in zip(ax, out.items()):
    for j, b in enumerate((bv, BE)):
        m = (b[1:] + b[:-1]) / 2; d = np.diff(b); a[j].plot(m, obs[j] / d, "k", lw=2.6, label="simulation")
        for n, l, k, s in STYLE: a[j].plot(m, H[n][j] / d, s, color=k, lw=1.7, label=l)
        a[j].set_ylim(0); a[j].spines[["top", "right"]].set_visible(False); a[j].set_title(f"{XS[x]}, " + ("V$_{zz}$ de A", "η de A")[j] + ", T = 1", fontsize=10.5); a[j].set_xlabel(("V$_{zz}$ (e/σ$_{AA}$³)", "η")[j])
    a[0].set_ylabel("densité de probabilité")
ax[0, 1].legend(frameon=False, fontsize=8, loc="lower center"); fig.tight_layout(); fig.savefig(here + "/fig_czjzek_etendu.png", dpi=130)

#!/usr/bin/env python3
"""Size effect on the EFG distributions at rho = 1.2 , T = 1 : 500 and 4000 ions (run_taille)
against 1000 ions (run), same number of sites.
misfit = 1/2 sum |p_N - p_1000| ; noise = misfit expected for two samples of the same distribution,
from the halves (2 seeds against 2) of the 1000 ions runs
usage : python3 taille.py [runs directory] [runs_taille directory]  -> table on stdout , taille.json , fig_taille.png"""
import os, sys, glob, json
from multiprocessing import Pool
from efg_tools import *
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
runs = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "runs")
rsize = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, "runs_taille")
XS, SIZES = {"0.9": "90:10", "0.8": "80:20"}, (1000, 500, 4000)
BE = np.linspace(0, 1, 41)

def case(a):
    """vzz , eta of A and B per seed , fractions of A with 0 , 1 , 2 , 3+ B neighbours per seed , S(k) peaks"""
    x, N = a; c = f"x{x}_rho1.2_T1.0"; NA = round(N * float(x)); ve = {"A": [], "B": []}; nb, pk = [], []
    for f in sorted(glob.glob(f"{runs}/s*/{c}/EFGALL_q" if N == 1000 else f"{rsize}/s*/N{N}_{c}/EFGALL_q")):
        T = efgall(f); L, P = blocks(os.path.dirname(f) + "/TRAJFF", 1, 3); pk.append(smax(L, P[-1]))
        ve["A"].append(principal(T[:, :NA])); ve["B"].append(principal(T[:, NA:])); k = []
        for p in P:
            w = p[:NA, None] - p[None, NA:]; w -= L * np.round(w / L); k.append(((w**2).sum(-1) < RAB**2).sum(1))
        k = np.concatenate(k); nb.append([(k == 0).mean(), (k == 1).mean(), (k == 2).mean(), (k > 2).mean()])
    return ve, np.array(nb), [round(z, 1) for z in pk]

cat = lambda ve: [np.concatenate(z) for z in zip(*ve)]
keys = [(x, N) for x in XS for N in SIZES]
with Pool(3) as pool: D = dict(zip(keys, pool.map(case, keys, chunksize=1)))
res, H = {}, {}
for x in XS:
    ref = D[x, 1000][0]; bv = {sp: np.linspace(-9, 9, 91) * sigma(*cat(ref[sp])) for sp in "AB"}
    hist = lambda ve, sp: [np.histogram(z, b)[0] / len(z) for z, b in zip(cat(ve), (bv[sp], BE))]
    miss = lambda a, b: [round(float(abs(p - q).sum() / 2), 4) for p, q in zip(a, b)]
    for N in SIZES:
        ve, nb, pk = D[x, N]; r = {"S_max": pk, "A_with_0_1_2_3+_B": [[round(float(m), 4), round(float(s), 4)] for m, s in zip(nb.mean(0), nb.std(0, ddof=1) / len(nb)**.5)]}
        for sp in "AB":
            H[x, N, sp] = hist(ve[sp], sp); r[sp] = stats(ve[sp]); r[sp]["sites"] = int(sum(len(v) for v, _ in ve[sp]))
            if N == 1000: r[sp]["noise_vzz_eta"] = [round(m / 2**.5, 4) for m in miss(hist(ve[sp][:2], sp), hist(ve[sp][2:], sp))]
            else: r[sp]["misfit_vzz_eta"] = miss(H[x, N, sp], H[x, 1000, sp])
        res[f"{XS[x]} N={N}"] = r; print(f"{XS[x]} N={N}  S_max {pk}   A with 0,1,2,3+ B {r['A_with_0_1_2_3+_B']}")
        for sp in "AB": print("  ", sp, {k: v for k, v in r[sp].items() if k[:2] != "KS"})
json.dump(res, open(here + "/taille.json", "w"), indent=1)

fig, ax = plt.subplots(len(XS), 4, figsize=(15, 3.5 * len(XS)))
for a, x in zip(ax, XS):
    for j, sp in ((0, "A"), (2, "B")):
        s = sigma(*cat(D[x, 1000][0][sp])); bins = np.linspace(-9, 9, 91), BE
        for N, k, l in ((500, "#f4a030", "-"), (1000, "k", "-"), (4000, "#257de0", "--")):
            for m, b in enumerate(bins): a[j + m].plot((b[1:] + b[:-1]) / 2, H[x, N, sp][m] / np.diff(b), l, color=k, lw=1.6, label=f"N = {N}")
        for m, (t, l) in enumerate(((f"V$_{{zz}}$ de {sp}", "V$_{zz}$ / σ(N = 1000)"), (f"η de {sp}", "η"))):
            a[j + m].set_title(f"{XS[x]} : {t}", fontsize=10.5); a[j + m].set_xlabel(l); a[j + m].set_ylim(0); a[j + m].spines[["top", "right"]].set_visible(False)
    a[0].set_ylabel("densité de probabilité"); a[1].legend(frameon=False, fontsize=8, loc="lower right")
fig.tight_layout(); fig.savefig(here + "/fig_taille.png", dpi=130)

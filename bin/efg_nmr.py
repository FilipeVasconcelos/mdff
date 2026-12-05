#!/usr/bin/env python3
"""Principal components of the electric field gradient (NMR parameters).

Reads the EFGALL file written by mdff (doefg, lwrite_efg) or mdff23 (doefg true) and prints, for each ion,
the eigenvalues of the EFG tensor sorted as |Vxx| <= |Vyy| <= |Vzz| and the
asymmetry parameter eta = (Vxx - Vyy) / Vzz (same convention as mdff calc='efg'
and GULP).

usage: efg_nmr.py [EFGALL] [--vasp-sign]
  --vasp-sign : change the sign of the tensor (lefg_vasp_sign of mdff, which
                gives the sign convention of VASP / GULP)
"""
import sys
import numpy as np


def read_efgall(fname):
    ions = []
    with open(fname) as f:
        for line in f:
            w = line.split()
            if len(w) != 8:
                continue
            try:
                ia = int(w[0])
                v = [float(x) for x in w[2:]]
            except ValueError:
                continue
            ions.append((ia, w[1], v))
    return ions


def main(argv):
    sign = -1.0 if "--vasp-sign" in argv else 1.0
    files = [a for a in argv if not a.startswith("--")]
    fname = files[0] if files else "EFGALL"
    print("     ia type         Vxx          Vyy          Vzz          eta")
    for ia, t, (xx, yy, zz, xy, xz, yz) in read_efgall(fname):
        V = sign * np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
        w = np.linalg.eigvalsh(V)
        w = w[np.argsort(np.abs(w))]
        eta = (w[0] - w[1]) / w[2] if w[2] != 0.0 else 0.0
        print("%7d %4s %12.4f %12.4f %12.4f %12.4f" % (ia, t, w[0], w[1], w[2], eta))


if __name__ == "__main__":
    main(sys.argv[1:])

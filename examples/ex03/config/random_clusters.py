#!/usr/bin/env python3
"""Random search for the global minimum of a Lennard-Jones cluster.

Identical file in mdff/examples/ex03/config and mdff23/examples/ex03/config.
Each trial puts N atoms at random in a cube, and the code (mdff or mdff23)
relaxes them to the nearest local minimum with LBFGS. The search stops when
the known global minimum energy (Hoare and Pal 1971, CCD) is reached, or after
--nconf trials (--all: always do the --nconf trials, to count how often the
global minimum is found).

Run in a directory holding control_opt.F (mdff) or control_opt.s (mdff23).
Writes history.dat (trial, energy of the local minimum, best energy so far)
and best.xyz (best structure found).
"""
import argparse
import os
import random
import re
import subprocess
from pathlib import Path

# global minima energies (epsilon), Hoare and Pal, Adv. Phys. 20, 161 (1971) / CCD
TARGETS = {2: -1.000000, 3: -3.000000, 4: -6.000000, 5: -9.103852,
           6: -12.712062, 7: -16.505384, 8: -19.821489, 9: -24.113360,
           10: -28.422532, 11: -32.765970, 12: -37.967600, 13: -44.326801}


def write_trajff(pos, filename="TRAJFF"):
    n = len(pos)
    with open(filename, "w") as f:
        f.write(f"{n}\ncluster\n")
        f.write("    500.0   0.0   0.0\n      0.0 500.0   0.0\n      0.0   0.0 500.0\n")
        f.write(f"1\nA\n{n}\nC\n")
        for x, y, z in pos:
            f.write(f"A {x:.10f} {y:.10f} {z:.10f}\n")


def read_iscff(filename="ISCFF"):
    """positions from ISCFF (same layout in both codes: 9 header lines)"""
    lines = open(filename).read().split("\n")
    return [[float(v) for v in l.split()[1:4]] for l in lines[9:] if l.split()]


def relax(cmd, code):
    """run one LBFGS relaxation, return the final energy"""
    out = subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout
    if code == "mdff":
        m = re.findall(r"final energy&pressure =\s*(\S+)", out)
    else:
        m = re.findall(r"^\s*U = (\S+)", out, re.M)
    return float(m[-1]) if m else float("nan")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("-n", "--natm", type=int, required=True, help="number of atoms")
    p.add_argument("--nconf", type=int, default=1000, help="maximum number of random starts")
    p.add_argument("--seed", type=int, default=None, help="random seed (default: system)")
    p.add_argument("--all", action="store_true",
                   help="do all --nconf trials, even after the global minimum is found (statistics)")
    p.add_argument("--exe", default=None, help="code command (default: mdff.x or mdff23.x)")
    a = p.parse_args()

    if Path("control_opt.F").exists():
        code, control = "mdff", "control_opt.F"
    else:
        code, control = "mdff23", "control_opt.s"
    cmd = f"{a.exe or os.environ.get('EXEMDFF') or code + '.x'} {control}"
    target = TARGETS.get(a.natm)
    rng = random.Random(a.seed)
    side = a.natm ** (1.0 / 3.0) * 5.0          # cube half-side (angstrom, sigma = 3.405)

    print(f"LJ{a.natm}: random starts relaxed by {code} (LBFGS)"
          + (f", target {target:.6f}" if target is not None else ", no target energy"))
    best, best_pos = float("inf"), None
    with open("history.dat", "w") as h:
        h.write("# trial  E(local minimum)  E(best so far)   (epsilon)\n")
        for it in range(1, a.nconf + 1):
            write_trajff([[(2 * rng.random() - 1) * side for _ in range(3)] for _ in range(a.natm)])
            e = relax(cmd, code)
            if e < best:
                best, best_pos = e, read_iscff()
            h.write(f"{it:6d} {e:16.6f} {best:16.6f}\n")
            h.flush()
            if not a.all and target is not None and abs(best - target) < 1e-4:
                break
    found = target is not None and abs(best - target) < 1e-4
    print(f"LJ{a.natm}: best {best:.6f} after {it} trials"
          + (" (global minimum)" if found else ""))
    if target is not None:
        with open("history.dat") as h:
            hits = sum(1 for l in h if not l.startswith("#") and abs(float(l.split()[1]) - target) < 1e-4)
        print(f"LJ{a.natm}: global minimum found in {hits} of {it} trials")
    with open("best.xyz", "w") as f:
        f.write(f"{a.natm}\nLJ{a.natm} E = {best:.6f} epsilon (positions in angstrom)\n")
        for x, y, z in best_pos:
            f.write(f"Ar {x:14.8f} {y:14.8f} {z:14.8f}\n")


if __name__ == "__main__":
    main()

"""Tests of the two Poisson solvers: python3 tests/run_tests.py (needs numpy).

Every case is compiled and run in a temporary folder:
 - order of convergence against analytic potentials,
 - residual of the discrete equation,
 - same potential on different numbers of processors.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXE = {"RKL": "poisson_rkl", "Multigrid": "poisson_mg"}
# options of Open MPI to run more processes than cores; other MPI versions reject them
FLAGS = ["--oversubscribe", "--bind-to", "none"]
if subprocess.run(["mpirun", *FLAGS, "-np", "1", "true"], capture_output=True).returncode:
    FLAGS = []
TMP = tempfile.mkdtemp()


def build(solver, problem, **options):
    """Compile a test problem; options replace the values in definitions.h."""
    path = os.path.join(TMP, "_".join([solver, problem, *options.values()]))
    shutil.copytree(os.path.join(ROOT, solver), path)
    for name in ("init.c", "definitions.h", "poisson.ini"):
        shutil.copy(os.path.join(path, "Test_Problems", problem, name), path)
    header = os.path.join(path, "definitions.h")
    with open(header) as f:
        text = f.read()
    for name, value in options.items():
        text, n = re.subn(rf"(#define +{name} +)\S+", rf"\g<1>{value}", text)
        assert n == 1, name
    with open(header, "w") as f:
        f.write(text)
    subprocess.run(["make", "clean"], cwd=path, check=True, capture_output=True)
    subprocess.run(["make", "-j2"], cwd=path, check=True, capture_output=True)
    return path


def run(path, n, nproc=1, box=None):
    """Run on n = (n1, n2, n3) cells; return the potential, residual and error."""
    solver = os.path.basename(path).split("_")[0]
    lo, hi = box or ((0, 1) if "Periodic" in path else (-1, 1))
    work = tempfile.mkdtemp(dir=TMP)
    with open(os.path.join(work, "poisson.ini"), "w") as f:
        f.write("[Grid]\n")
        for i in range(3):
            f.write(f"X{i+1}-grid 1 {lo} {n[i]} u {hi}\n")
    out = subprocess.run(["mpirun", *FLAGS, "-np", str(nproc), os.path.join(path, EXE[solver])],
                         cwd=work, capture_output=True, text=True, timeout=60)
    assert out.returncode == 0, out.stdout + out.stderr
    phi = np.fromfile(os.path.join(work, "phi.dbl")).reshape(n[2], n[1], n[0])
    find = lambda label: re.search(label + r"\s*= (\S+?),?\s", out.stdout + " ")
    residual = float(find(r"residual \(L2\)").group(1))
    error = find("solution: L2")
    return phi, residual, float(error.group(1)) if error else None


def convergence(solver, problem, **options):
    path = build(solver, problem, **options)
    runs = [run(path, (n, n, n), 2) for n in (32, 64)]
    order = np.log2(runs[0][2]/runs[1][2])
    residual = max(r[1] for r in runs)
    return 1.9 < order < 2.2 and residual < 1e-5, f"order {order:.2f}, residual {residual:.0e}"


def processors(solver, problem, n, procs):
    path = build(solver, problem)
    first, *others = [run(path, n, p)[0] for p in procs]
    diff = max(np.ptp(first - phi) for phi in others)/np.ptp(first)
    return diff < 1e-6, f"processors {procs}, max difference {diff:.0e}"


def main():
    cases = [(convergence, "RKL", "Gaussian_Sphere", {}),
             (convergence, "RKL", "Gaussian_Sphere", {"S_TYPE": "STAT"}),
             (convergence, "RKL", "Periodic_Wave", {})]
    for smoother, kernel in (("MG_GS", "MG_RKL"), ("MG_SOR", "MG_SOR"),
                             ("MG_RKL", "MG_RKL"), ("MG_GS", "MG_GS")):
        cases.append((convergence, "Multigrid", "Gaussian_Sphere",
                      {"MG_SMOOTHER": smoother, "MG_KERNEL": kernel}))
    cases.append((convergence, "Multigrid", "Periodic_Wave", {}))
    cases.append((processors, "RKL", "Two_Spheres", {"n": (40, 33, 27), "procs": (1, 3, 6)}))
    cases.append((processors, "Multigrid", "Two_Spheres", {"n": (64, 32, 32), "procs": (1, 2, 8)}))

    def do(case):
        test, solver, problem, options = case
        try:
            return test(solver, problem, **options)
        except (AssertionError, subprocess.SubprocessError) as error:
            return False, f"failed to run: {error}"

    failed = 0
    with ThreadPoolExecutor(3) as pool:
        for case, (ok, text) in zip(cases, pool.map(do, cases)):
            choice = " ".join(str(v) for v in case[3].values())
            print(f"{'PASS' if ok else 'FAIL'}  {case[1]:9s} {case[2]:15s} {choice:24s} {text}", flush=True)
            failed += not ok
    shutil.rmtree(TMP)
    print("All tests passed" if not failed else f"{failed} test(s) failed")
    return failed


if __name__ == "__main__":
    sys.exit(main() > 0)

#!/usr/bin/env python3
"""Validation of the state-specific ACTIVE-space 2-RDM export (DIRAC_PGA_EXPORT_2RDM=1).

Runs a small KR-SA-GASSCF job (LiH/STO-3G, Levy-Leblond, spin-free reference) through pam with the export enabled and
checks, for every root, the defining identities of the exported symmetric Gamma(p,q,r,s) = <a+_p a+_r a_s a_q>
(DIRAC itself stores only one triangle of the pair index (pq)<->(rs); the exporter symmetrises it):

  (i)   total contraction      sum_{p,r} G(p,p,r,r)  == N_act (N_act - 1)
  (ii)  partial contraction    sum_r P(p,q,r,r)      == (N_act - 1) D(p,q)     [D = state 1-RDM, either orientation]
  (iii) pair symmetry          P(p,q,r,s) == P(r,s,p,q)
  (iv)  hermiticity            P(p,q,r,s) == conj P(q,p,s,r)

It reports which convention (D or D^T; P or its alternative contraction) matches, so the importer can be written against
a verified convention.  Usage:  python3 utils/test_dirac_2rdm_export.py [case]   (case = a | b ; default both)
"""
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent
def _default_pam() -> Path:
    env = os.environ.get("DIRAC_PAM")
    if env:
        return Path(env)
    for rel in ("build_ecbrown", "build"):
        c = REPO_ROOT / rel / "pam"
        if c.is_file():
            return c
    return REPO_ROOT / "build_ecbrown" / "pam"


PAM = _default_pam()

MOL = """INTGRL
LiH R=3.015 Bohr C2v
Exact Bohr coordinates
C   2    2  X  Y
        3.    1
Li      0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        1.    1
H       0.0000000000000000   0.0000000000000000   3.0150000000000000
LARGE BASIS STO-3G
FINISH
"""

# case a: 2 active electrons in 5 Kramers pairs, 1 inactive pair, 17 weighted roots (exactly the repo's LL test)
W_5S3T = [0.125, 1 / 24, 1 / 24, 1 / 24, 0.125] + [1 / 24] * 6 + [0.125, 0.125, 0.0, 0.0, 0.0, 0.125]
INP_A = f"""**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
.LEVY-LEBLOND
**WAVE FUNCTIONS
.SCF
.KRMCSCF
*SCF
.CLOSED SHELL
4
.EVCCNV
1.0D-10  1.0D-9
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
1
.GAS SHELLS
1
2 2 / 5
.CIROOTS
-1 17
.WSTATE
{" ".join(f"{w:.16f}" for w in W_5S3T)}
.MAX MACRO
30
.THRESH
1.0D-11
**PROPERTIES
.DIPOLE
.WFX
*END OF
"""

# case b: all 4 electrons active in 5 Kramers pairs (N_act = 4, tests (N-1) factors beyond N=2), 4 equal-weight roots
INP_B = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
.LEVY-LEBLOND
**WAVE FUNCTIONS
.SCF
.KRMCSCF
*SCF
.CLOSED SHELL
4
.EVCCNV
1.0D-10  1.0D-9
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
0
.GAS SHELLS
1
4 4 / 5
.CIROOTS
-1 4
.MAX MACRO
30
.THRESH
1.0D-11
**PROPERTIES
.DIPOLE
.WFX
*END OF
"""


def run_case(name, inp):
    wdir = Path(tempfile.mkdtemp(prefix=f"dirac2rdm_{name}_"))
    (wdir / "mol.mol").write_text(MOL)
    (wdir / "job.inp").write_text(inp)
    env = os.environ.copy()
    env["DIRAC_PGA_EXPORT_2RDM"] = "1"
    cmd = [str(PAM), "--noarch", "--nobackup", "--wfx", "--inp=job.inp", "--mol=mol.mol", "--get=CHECKPOINT.h5 DIRAC.wfx"]
    res = subprocess.run(cmd, cwd=wdir, env=env, capture_output=True, text=True)
    out = wdir / "job_mol.out"
    txt = out.read_text(errors="replace") if out.is_file() else ""
    if res.returncode != 0 or not (wdir / "CHECKPOINT.h5").is_file():
        print(f"[{name}] pam FAILED (rc={res.returncode})\n{res.stderr[-1500:]}\n{txt[-2500:]}")
        return None
    return wdir, txt


def analyse(name, wdir):
    with h5py.File(wdir / "CHECKPOINT.h5", "r") as f:
        g = f["/result/krmcscf_sagasscf"]
        has = int(g["has_kdm2"][0]) if "has_kdm2" in g else 0
        if not has:
            print(f"[{name}] FAIL: has_kdm2 flag missing/0")
            return False
        n_act = int(g["kdm2_n_act"][0])
        amap = np.asarray(g["kdm2_act_map"][:], dtype=int)            # canonical spinor index (1-based) per active index
        n_roots = int(g["n_roots"][0])
        n_sp = int(g["n_spinors"][0])
        n_aelec = int(g["n_active_elec"][0])
        p_re = np.asarray(g["kdm2_act_re"][:], dtype=float).reshape(n_roots, n_act, n_act, n_act, n_act)
        p_im = np.asarray(g["kdm2_act_im"][:], dtype=float).reshape(n_roots, n_act, n_act, n_act, n_act)
        d_re = np.asarray(g["krdm_unrel_re"][:], dtype=float).reshape(n_roots, n_sp, n_sp)
        d_im = np.asarray(g["krdm_unrel_im"][:], dtype=float).reshape(n_roots, n_sp, n_sp)
        weights = np.asarray(g["weights"][:], dtype=float)
    ok = True
    print(f"[{name}] n_roots={n_roots} n_act_spinors={n_act} N_act={n_aelec} n_spinors={n_sp}")
    worst = dict(tot=0.0, part=0.0, partT=0.0, pair=0.0, herm=0.0)
    for ir in range(n_roots):
        P = p_re[ir] + 1j * p_im[ir]
        D = (d_re[ir] + 1j * d_im[ir])[np.ix_(amap - 1, amap - 1)]          # active block of the state 1-RDM
        tot = np.einsum("ppqq->", P)
        worst["tot"] = max(worst["tot"], abs(tot - n_aelec * (n_aelec - 1)))
        part = np.einsum("pqrr->pq", P)
        worst["part"] = max(worst["part"], np.max(np.abs(part - (n_aelec - 1) * D)))
        worst["partT"] = max(worst["partT"], np.max(np.abs(part - (n_aelec - 1) * D.T)))
        worst["pair"] = max(worst["pair"], np.max(np.abs(P - np.transpose(P, (2, 3, 0, 1)))))
        worst["herm"] = max(worst["herm"], np.max(np.abs(P - np.conj(np.transpose(P, (1, 0, 3, 2))))))
    for k, v in worst.items():
        print(f"    max residual {k:5s} = {v:.3e}")
    tol = 1e-9
    d_ok = min(worst["part"], worst["partT"]) < tol
    print(f"    D orientation matching the partial contraction: {'D' if worst['part'] < tol else ('D^T' if worst['partT'] < tol else 'NONE')}")
    ok = (worst["tot"] < tol) and d_ok and (worst["pair"] < tol) and (worst["herm"] < tol)
    print(f"[{name}] {'PASS' if ok else 'FAIL'}")
    return ok


def check_wfx(name, wdir):
    """Round trip: native Fortran DIRAC.wfx block == Python-converted job_mol.wfx block == checkpoint data, and the
    parsed Gamma obeys the contraction identity (the full pipeline an importer will use)."""
    import re
    sys.path.insert(0, str(THIS_DIR))
    from dirac_to_expanded_wfx import parse_expanded_wfx_relativistic

    def block_arrays(path):
        txt = Path(path).read_text(errors="replace")
        sec = re.search(r"<Kramers State Specific Active 2-RDMs>\s*(.*?)\s*</Kramers State Specific Active 2-RDMs>", txt, re.DOTALL)
        if not sec:
            return None
        out = []
        for blk in re.findall(r"<K2RDM Block>\s*(.*?)\s*</K2RDM Block>", sec.group(1), re.DOTALL):
            re_t = np.fromstring(re.search(r"<Real Part>\s*(.*?)\s*</Real Part>", blk, re.DOTALL).group(1), sep=" ")
            out.append(re_t)
        return out

    nat = block_arrays(wdir / "DIRAC.wfx")
    pyc = block_arrays(wdir / "job_mol.wfx")
    ok = nat is not None and pyc is not None and len(nat) == len(pyc) > 0
    if ok:
        diff = max(np.max(np.abs(a - b)) for a, b in zip(nat, pyc))
        print(f"[{name}] native Fortran WFX vs Python-converted WFX: {len(nat)} blocks, max |diff| = {diff:.3e}")
        ok = diff < 1e-12
    else:
        print(f"[{name}] FAIL: 2-RDM block missing in native ({nat is not None}) or converted ({pyc is not None}) WFX")
    parsed = parse_expanded_wfx_relativistic(str(wdir / "job_mol.wfx"))
    blks = parsed.get("k2rdm_blocks", [])
    ok = ok and len(blks) > 0 and parsed.get("k2rdm_map") is not None
    n_el = None
    with h5py.File(wdir / "CHECKPOINT.h5", "r") as f:
        n_el = int(f["/result/krmcscf_sagasscf/n_active_elec"][0])
    for b in blks:
        tot = np.einsum("ppqq->", b["gamma"])
        ok = ok and abs(tot - n_el * (n_el - 1)) < 1e-9
    print(f"[{name}] parser: {len(blks)} blocks, Tr Gamma = N(N-1) for all: {ok}")
    return ok


def main():
    import argparse
    global PAM
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument("--pam", dest="pam_path", default=None)
    ns, rest = p.parse_known_args(sys.argv[1:])
    if ns.pam_path:
        PAM = Path(ns.pam_path)
    cases = {"a": INP_A, "b": INP_B}
    sel = rest or list(cases)
    allok = True
    for c in sel:
        r = run_case(c, cases[c])
        if r is None:
            allok = False
            continue
        wdir, txt = r
        print("   export banner in output:", "DIRAC_PGA_EXPORT_2RDM=1" in txt)
        wfx = (wdir / "DIRAC.wfx").read_text(errors="replace") if (wdir / "DIRAC.wfx").is_file() else ""
        print("   WFX block present:", "<Kramers State Specific Active 2-RDMs>" in wfx, "| K2RDM blocks:", wfx.count("<K2RDM Block>"))
        allok &= analyse(c, wdir)
        allok &= check_wfx(c, wdir)
        if os.environ.get("KEEP") != "1":
            shutil.rmtree(wdir, ignore_errors=True)
        else:
            print("   kept:", wdir)
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()

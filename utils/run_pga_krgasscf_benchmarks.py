#!/usr/bin/env python3
"""Canonical DIRAC KR-SA-GASSCF (N_GAS = 1..8) + Coupled-Perturbed Quaternion
Z-Vector + Spinor PGA-WFX-2.0 Benchmark Runner.

Generates:
  1. LiH (R = 3.015 Bohr, STO-3G & cc-pVDZ): 14-active-spinor-root (5S+3T)
     KR-SA-CASSCF in LEVY-LEBLOND, 2c-X2C, and 4c-DC + central finite-field
     (+-0.0005 and +-0.0001 au) Z-vector dipole verification.
  2. H2CO (C2v, STO-3G): 14-spinor-root KR-SA-CASSCF(4e, 4-Kramers) in 2c-X2C
     and 4c-DC (plus 12-root complete-multiplet LEVY-LEBLOND reference).
  3. Odd-electron Kramers doublets:
     - OH (R = 1.8324 Bohr, 9e-, STO-3G & cc-pVDZ): 4-spinor-root (2Pi_{3/2} +
       2Pi_{1/2}) KR-SA-GASSCF in 2c-X2C & 4c-DC + finite-Bz KU Zeeman splitting.
     - HCl+ (R = 2.4086 Bohr, 17e-, STO-3G & dyall.v2z): 4-spinor-root
       (2Pi_{3/2} + 2Pi_{1/2}) KR-SA-GASSCF in 2c-X2C (with AMFI) & 4c-DC.
  4. Multi-GAS (N_GAS = 3 RAS & N_GAS = 4 L_{2,3} Core-Hole CVS-GASSCF) & AuH:
     - HCl (R = 2.4086 Bohr, 18e-, STO-3G & dyall.v2z): N_GAS = 3 KR-SA-RASSCF
       and N_GAS = 4 Cl 2p_{1/2,3/2} L_{2,3} core-hole CVS-KR-SA-GASSCF (.CVSROT 1)
       in 2c-X2C & 4c-DC.
     - AuH (R = 2.8794 Bohr, 80e-, dyall.v2z): N_GAS = 3 (5d, 6s-sigma, sigma*)
       5-spinor-root KR-SA-GASSCF in 2c-X2C (AMFI +1) & 4c-DC.
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

import h5py
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent
sys.path.insert(0, str(THIS_DIR))

from dirac_to_expanded_wfx import convert_dirac_to_expanded_wfx  # noqa: E402

PAM_BIN = REPO_ROOT / "build_ecbrown" / "pam"
TMP_OUT_DIR = Path("/tmp/pga_dirac_benchmarks/krgasscf")
GA_BENCH_DIR = Path(
    "/run/media/ecbrown/wd20t/ecbrown/Google Drive/Documents/Mathematics/"
    "Geometric Algebra/Response/Benchmarks/DIRAC"
)
PYSCF_REF_JSON = Path(
    "/run/media/ecbrown/wd20t/ecbrown/Google Drive/Documents/Mathematics/"
    "Geometric Algebra/Response/Benchmarks/PySCF/pyscf_reference_summary.json"
)


def make_diatomic_mol(
    title: str,
    z1: int,
    sym1: str,
    z2: int,
    sym2: str,
    r_bohr: float,
    basis: str,
    sym_gen: str = "C   2    2  X  Y",
) -> str:
    return f"""INTGRL
{title}
Exact Bohr coordinates
{sym_gen}
       {z1:2d}.    1
{sym1:<6s}  0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS {basis}
       {z2:2d}.    1
{sym2:<6s}  0.0000000000000000   0.0000000000000000   {r_bohr:.16f}
LARGE BASIS {basis}
FINISH
"""


def make_h2co_mol(basis: str = "STO-3G") -> str:
    # C(0,0,0), O(0,0,2.273), H(0, +-1.774, -1.112) Bohr in C2v (reflections X and Y)
    return f"""INTGRL
H2CO C2v {basis}
Exact Bohr coordinates
C   3    2  X  Y
        6.    1
C       0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS {basis}
        8.    1
O       0.0000000000000000   0.0000000000000000   2.2730000000000000
LARGE BASIS {basis}
        1.    1
H       0.0000000000000000   1.7740000000000000  -1.1120000000000000
LARGE BASIS {basis}
FINISH
"""


def build_krmcscf_inp(
    title: str,
    ham: str,
    is_contracted_basis: bool,
    closed_elec: int,
    open_elec: int,
    open_orbs: int,
    inactive_kp: int,
    gas_rows: List[str],
    nroots: int,
    weights: Optional[List[float]] = None,
    ez: float = 0.0,
    cvs_gas: int = 0,
    amfi_ch: Optional[int] = None,
    max_macro: int = 35,
    thr_grd: str = "1.0D-10",
) -> str:
    ham_lines: List[str] = []
    if ham == "LEVY-LEBLOND":
        ham_lines.append(".LEVY-LEBLOND")
    elif ham == "2C-X2C":
        ham_lines.append(".X2C")
        if is_contracted_basis:
            ham_lines.append(".NOAMFI")
    elif ham == "4C-DC":
        ham_lines.append(".LVCORR")
    else:
        raise ValueError(f"Unknown Hamiltonian: {ham}")

    if abs(ez) > 0.0:
        ham_lines.extend([
            ".OPERATOR",
            " 'ZDIPLEN '",
            " COMFACTOR",
            f" {ez:.12f}",
        ])

    if ham == "2C-X2C" and (not is_contracted_basis) and amfi_ch is not None:
        ham_lines.extend(["*AMFI", ".AMFICH", f"{amfi_ch:+d}"])

    scf_occ = [f".CLOSED SHELL\n{closed_elec}"]
    if open_elec > 0:
        scf_occ.append(f".OPEN SHELL\n1\n{open_elec}/{2 * open_orbs}")

    gas_blk = f".GAS SHELLS\n{len(gas_rows)}\n" + "\n".join(gas_rows)
    w_blk = ""
    if weights is not None:
        w_blk = ".WSTATE\n" + " ".join(f"{w:.16f}" for w in weights) + "\n"
    cvs_blk = f".CVSROT\n{cvs_gas}\n" if cvs_gas > 0 else ""

    return f"""**DIRAC
.TITLE
{title}
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
{chr(10).join(ham_lines)}
**WAVE FUNCTIONS
.SCF
.KRMCSCF
*SCF
{chr(10).join(scf_occ)}
.MAXITR
90
.EVCCNV
1.0D-9  1.0D-8
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
{inactive_kp}
{gas_blk}
{cvs_blk}.CIROOTS
-1 {nroots}
{w_blk}.MAX MACRO
{max_macro}
.THRESH
{thr_grd}
**PROPERTIES
.DIPOLE
.WFX
*END OF
"""


def run_dirac_job(
    tag: str,
    mol_txt: str,
    inp_txt: str,
    wfx_dest: Optional[Path] = None,
    extra_env: Optional[Dict[str, str]] = None,
    mpi_procs: Optional[int] = None,
    omp_threads: int = 2,
) -> Dict[str, Any]:
    t0 = time.time()
    if wfx_dest is not None:
        cache_json = wfx_dest.with_suffix(".summary.json")
        if os.environ.get("PGA_REUSE_CACHED_WFX") == "1" and wfx_dest.is_file() and cache_json.is_file():
            return json.loads(cache_json.read_text(encoding="utf-8"))
    if mpi_procs is None:
        tl = tag.lower()
        mpi_procs = 8 if any(k in tl for k in ("dyall", "ccpvdz", "auh")) else 2
    wdir = Path(tempfile.mkdtemp(prefix=f"pga_bench_{tag}_"))
    try:
        (wdir / "mol.mol").write_text(mol_txt, encoding="utf-8")
        (wdir / "job.inp").write_text(inp_txt, encoding="utf-8")
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(omp_threads)
        env["MKL_NUM_THREADS"] = str(omp_threads)
        env["OPENBLAS_NUM_THREADS"] = str(omp_threads)
        if extra_env:
            env.update(extra_env)

        cmd = [
            str(PAM_BIN),
            f"--mpi={mpi_procs}",
            "--noarch",
            "--nobackup",
            "--inp=job.inp",
            "--mol=mol.mol",
            "--get=CHECKPOINT.h5 PGA_WFX_META.txt",
        ]
        res = subprocess.run(cmd, cwd=wdir, env=env, capture_output=True, text=True)
        out_path = wdir / "job_mol.out"
        out_txt = out_path.read_text(encoding="utf-8", errors="replace") if out_path.is_file() else ""
        if res.returncode != 0:
            raise RuntimeError(
                f"DIRAC benchmark '{tag}' failed (rc={res.returncode}):\n"
                f"STDERR:\n{res.stderr}\nOUT tail:\n{out_txt[-3500:]}"
            )

        h5_path = wdir / "CHECKPOINT.h5"
        meta_path = wdir / "PGA_WFX_META.txt"
        target_wfx = wfx_dest if wfx_dest is not None else (wdir / f"{tag}.wfx")
        summary = convert_dirac_to_expanded_wfx(
            h5_path=str(h5_path),
            wfx_path=str(target_wfx),
            out_path=str(out_path),
            meta_path=str(meta_path) if meta_path.is_file() else None,
        )
        summary["wall_time_s"] = round(time.time() - t0, 3)
        summary["mpi_procs"] = mpi_procs
        summary["omp_threads"] = omp_threads
        if wfx_dest is not None and wfx_dest.is_file():
            summary["wfx_size_bytes"] = int(wfx_dest.stat().st_size)
            wfx_dest.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
        return summary
    finally:
        shutil.rmtree(wdir, ignore_errors=True)


def run_fd_zvec_check(
    base_tag: str,
    mol_txt: str,
    ham: str,
    is_contracted: bool,
    inactive_kp: int,
    gas_rows: List[str],
    nroots: int,
    weights: Optional[List[float]],
    z_Summary_0: Dict[str, Any],
    ez_step: float,
) -> Dict[str, Any]:
    inp_p = build_krmcscf_inp(
        f"{base_tag} +Ez", ham, is_contracted, 4, 0, 0, inactive_kp, gas_rows,
        nroots, weights=weights, ez=+ez_step, thr_grd="1.0D-11"
    ).replace("\n.PROPERTIES", "").replace("**PROPERTIES\n.DIPOLE\n.WFX\n", "")
    inp_p = inp_p.replace("*KRMCSCF\n", "*KRMCSCF\n.NOZVEC\n")

    inp_m = build_krmcscf_inp(
        f"{base_tag} -Ez", ham, is_contracted, 4, 0, 0, inactive_kp, gas_rows,
        nroots, weights=weights, ez=-ez_step, thr_grd="1.0D-11"
    ).replace("\n.PROPERTIES", "").replace("**PROPERTIES\n.DIPOLE\n.WFX\n", "")
    inp_m = inp_m.replace("*KRMCSCF\n", "*KRMCSCF\n.NOZVEC\n")

    sp = run_dirac_job(f"{base_tag}_ezp", mol_txt, inp_p)
    sm = run_dirac_job(f"{base_tag}_ezm", mol_txt, inp_m)

    ep = np.array(sp["kr_sagasscf"]["state_energies_with_nuc_field_au"], dtype=float)
    em = np.array(sm["kr_sagasscf"]["state_energies_with_nuc_field_au"], dtype=float)
    fd_muz = -(ep - em) / (2.0 * ez_step)

    dip_list = z_Summary_0["kr_sagasscf"]["state_dipoles"]
    per_state = []
    max_err_active = 0.0
    wts = z_Summary_0["kr_sagasscf"]["weights"]
    for idx_0, st_d in enumerate(dip_list):
        zvec_z = float(st_d["DIPLEN"][2])
        unrel_z = float(st_d["DIPLEN_UNRELAXED"][2])
        fd_z = float(fd_muz[idx_0])
        err = abs(zvec_z - fd_z)
        if wts[idx_0] > 0.0 and err > max_err_active:
            max_err_active = err
        per_state.append({
            "state_idx": idx_0 + 1,
            "weight": wts[idx_0],
            "mu_z_unrelaxed_au": unrel_z,
            "mu_z_zvec_relaxed_au": zvec_z,
            "mu_z_finite_field_au": fd_z,
            "abs_err_au": err,
        })
    return {
        "ez_step_au": ez_step,
        "max_abs_err_active_roots_au": max_err_active,
        "states": per_state,
    }


def main() -> int:
    TMP_OUT_DIR.mkdir(parents=True, exist_ok=True)
    GA_BENCH_DIR.mkdir(parents=True, exist_ok=True)

    pyscf_refs = {}
    if PYSCF_REF_JSON.is_file():
        pyscf_refs = json.loads(PYSCF_REF_JSON.read_text(encoding="utf-8")).get("benchmarks", {})

    results: Dict[str, Any] = {
        "schema_version": "PGA-WFX-2.0",
        "phase": "KR-SA-GASSCF (N_GAS=1..8) + Quaternion Z-Vector + Spinor WFX",
        "generator": "DIRAC (build_ecbrown, branch ecbrown)",
        "pam_binary": str(PAM_BIN),
        "benchmarks": {},
    }

    t_w = 0.125 / 3.0
    w_lih_5s3t = [
        0.125, t_w, t_w, t_w, 0.125,
        t_w, t_w, t_w, t_w, t_w, t_w,
        0.125, 0.125,
        0.0, 0.0, 0.0,
        0.125,
    ]

    # =========================================================================
    # 1. LiH (R = 3.015 Bohr, STO-3G & cc-pVDZ): 14-spinor-root (5S+3T)
    # =========================================================================
    print("=== [1/4] Running LiH (STO-3G & cc-pVDZ) KR-SA-CASSCF + Z-Vector Benchmarks ===")
    lih_group: Dict[str, Any] = {}
    for basis, b_slug, pyscf_key in [
        ("STO-3G", "STO3G", "LiH_R3015_STO3G_Ez0"),
        ("cc-pVDZ", "ccpVDZ", "LiH_R3015_cc-pVDZ_Ez0"),
    ]:
        mol_lih = make_diatomic_mol(f"LiH R=3.015 Bohr {basis}", 3, "Li", 1, "H", 3.015, basis)
        lih_group[basis] = {}
        for ham, h_slug in [("LEVY-LEBLOND", "LevyLeblond"), ("2C-X2C", "2cX2C"), ("4C-DC", "4cDC")]:
            wfx_name = f"LiH_R3015_{b_slug}_{h_slug}_KRSACASSCF.wfx"
            wfx_path = TMP_OUT_DIR / wfx_name
            inp = build_krmcscf_inp(
                f"LiH {basis} {ham} KR-SA-CASSCF(2e,5o)",
                ham, True, 4, 0, 0, 1, ["2 2 / 5"], 17,
                weights=w_lih_5s3t, thr_grd="1.0D-11"
            )
            s = run_dirac_job(f"lih_{b_slug}_{h_slug}", mol_lih, inp, wfx_path)
            if ham == "LEVY-LEBLOND" and pyscf_key in pyscf_refs:
                pref = pyscf_refs[pyscf_key]
                s["pyscf_5s3t_parity"] = {
                    "pyscf_sa_energy_au": pref["sa_average_energy"],
                    "abs_sa_energy_diff_au": abs(s["energy_dirac_au"] - pref["sa_average_energy"]),
                    "pyscf_s1_zvec_muz_au": pref["state_dipoles"][0]["DIPLEN_zvec_relaxed"][2],
                    "dirac_s1_zvec_muz_au": s["kr_sagasscf"]["state_dipoles"][0]["DIPLEN"][2],
                    "abs_s1_zvec_muz_diff_au": abs(
                        s["kr_sagasscf"]["state_dipoles"][0]["DIPLEN"][2]
                        - pref["state_dipoles"][0]["DIPLEN_zvec_relaxed"][2]
                    ),
                }
            if ham in ("2C-X2C", "4C-DC"):
                s["zvec_vs_finite_field_0005"] = run_fd_zvec_check(
                    f"lih_{b_slug}_{h_slug}", mol_lih, ham, True, 1, ["2 2 / 5"], 17, w_lih_5s3t, s, 5.0e-4
                )
                s["zvec_vs_finite_field_0001"] = run_fd_zvec_check(
                    f"lih_{b_slug}_{h_slug}", mol_lih, ham, True, 1, ["2 2 / 5"], 17, w_lih_5s3t, s, 1.0e-4
                )
            print(
                f"  LiH {basis:7s} {ham:12s}: E_SA = {s['energy_dirac_au']:.14f}  "
                f"||g|| = {s['kr_sagasscf']['gnorm']:.2e}  ({s['wall_time_s']}s)"
            )
            lih_group[basis][ham] = s
    results["benchmarks"]["LiH_R3015"] = lih_group

    # =========================================================================
    # 2. H2CO (C2v, STO-3G): 14-spinor-root KR-SA-CASSCF(4e, 4-Kramers)
    # =========================================================================
    print("\n=== [2/4] Running H2CO (C2v, STO-3G) KR-SA-CASSCF(4e, 4-Kramers) ===")
    mol_h2co = make_h2co_mol("STO-3G")
    h2co_group: Dict[str, Any] = {}
    # 12-root complete-multiplet (3S+3T) Levy-Leblond + 14-spinor-root 2c-X2C & 4c-DC
    for ham, h_slug, nrt in [
        ("LEVY-LEBLOND", "LevyLeblond", 12),
        ("2C-X2C", "2cX2C", 14),
        ("4C-DC", "4cDC", 14),
    ]:
        wfx_path = TMP_OUT_DIR / f"H2CO_C2v_STO3G_{h_slug}_KRSACASSCF.wfx"
        inp = build_krmcscf_inp(
            f"H2CO STO-3G {ham} KR-SA-CASSCF(4e,4o)",
            ham, True, 16, 0, 0, 6, ["4 4 / 4"], nrt,
            max_macro=40, thr_grd="1.0D-10"
        )
        s = run_dirac_job(f"h2co_{h_slug}", mol_h2co, inp, wfx_path)
        print(
            f"  H2CO STO-3G {ham:12s} ({nrt} roots): E_SA = {s['energy_dirac_au']:.14f}  "
            f"||g|| = {s['kr_sagasscf']['gnorm']:.2e}  ({s['wall_time_s']}s)"
        )
        h2co_group[ham] = s
    results["benchmarks"]["H2CO_C2v_STO3G"] = h2co_group

    # =========================================================================
    # 3. Odd-Electron Kramers Doublets: OH (9e-) & HCl+ (17e-)
    # =========================================================================
    print("\n=== [3/4] Running Odd-Electron Kramers Doublets (OH & HCl+) ===")
    odd_group: Dict[str, Any] = {"OH_R18324": {}, "HClPlus_R24086": {}}

    for basis, b_slug in [("STO-3G", "STO3G"), ("cc-pVDZ", "ccpVDZ")]:
        mol_oh = make_diatomic_mol(f"OH R=1.8324 Bohr {basis}", 8, "O", 1, "H", 1.8324, basis)
        odd_group["OH_R18324"][basis] = {}
        for ham, h_slug in [("2C-X2C", "2cX2C"), ("4C-DC", "4cDC")]:
            wfx_path = TMP_OUT_DIR / f"OH_R18324_{b_slug}_{h_slug}_KRSAGASSCF.wfx"
            inp = build_krmcscf_inp(
                f"OH {basis} {ham} 4-root Kramers Doublets",
                ham, True, 8, 1, 1, 1, ["7 7 / 5"], 4, thr_grd="1.0D-10"
            )
            s = run_dirac_job(f"oh_{b_slug}_{h_slug}", mol_oh, inp, wfx_path)
            en = s["kr_sagasscf"]["state_energies_au"]
            s["kramers_degeneracy_err_au"] = max(abs(en[1] - en[0]), abs(en[3] - en[2]))
            s["spin_orbit_splitting_2Pi_au"] = en[2] - en[0]
            s["spin_orbit_splitting_2Pi_cm1"] = (en[2] - en[0]) * 219474.6313632
            print(
                f"  OH   {basis:7s} {ham:6s}: E(2Pi3/2)={en[0]:.12f}  "
                f"dE_SO={s['spin_orbit_splitting_2Pi_cm1']:.3f} cm^-1  "
                f"Kramers_deg={s['kramers_degeneracy_err_au']:.2e}"
            )
            odd_group["OH_R18324"][basis][ham] = s

    # Finite-Bz KU Zeeman benchmark on OH STO-3G 4c-DC (B_z = 0.002 au in C2(z) symmetry)
    mol_oh_c2 = make_diatomic_mol(
        "OH R=1.8324 Bohr STO-3G Bz=0.002", 8, "O", 1, "H", 1.8324, "STO-3G", sym_gen="C   2    1  XY"
    )
    inp_oh_ku = build_krmcscf_inp(
        "OH STO-3G 4C-DC Bz=0.002 KU", "4C-DC", True, 8, 1, 1, 1, ["7 7 / 5"], 4, thr_grd="1.0D-10"
    )
    s_oh_ku = run_dirac_job(
        "oh_sto3g_4cdc_bz0002_ku",
        mol_oh_c2,
        inp_oh_ku,
        TMP_OUT_DIR / "OH_R18324_STO3G_4cDC_Bz0002_KU.wfx",
        extra_env={"PGA_DIRAC_BZ": "0.002"},
    )
    en_ku = s_oh_ku["kr_sagasscf"]["state_energies_au"]
    s_oh_ku["zeeman_splitting_2Pi32_au"] = en_ku[1] - en_ku[0]
    s_oh_ku["zeeman_splitting_2Pi12_au"] = en_ku[3] - en_ku[2]
    odd_group["OH_R18324"]["STO-3G"]["4C-DC_Bz0002_KU"] = s_oh_ku

    for basis, b_slug, is_cont in [("STO-3G", "STO3G", True), ("dyall.v2z", "dyallv2z", False)]:
        mol_hclp = make_diatomic_mol(f"HCl+ R=2.4086 Bohr {basis}", 17, "Cl", 1, "H", 2.4086, basis)
        odd_group["HClPlus_R24086"][basis] = {}
        for ham, h_slug in [("2C-X2C", "2cX2C"), ("4C-DC", "4cDC")]:
            wfx_path = TMP_OUT_DIR / f"HClPlus_R24086_{b_slug}_{h_slug}_KRSAGASSCF.wfx"
            inp = build_krmcscf_inp(
                f"HCl+ {basis} {ham} 4-root Kramers Doublets",
                ham, is_cont, 16, 1, 1, 5, ["7 7 / 5"], 4, thr_grd="1.0D-10"
            )
            s = run_dirac_job(f"hclp_{b_slug}_{h_slug}", mol_hclp, inp, wfx_path)
            en = s["kr_sagasscf"]["state_energies_au"]
            s["kramers_degeneracy_err_au"] = max(abs(en[1] - en[0]), abs(en[3] - en[2]))
            s["spin_orbit_splitting_2Pi_au"] = en[2] - en[0]
            s["spin_orbit_splitting_2Pi_cm1"] = (en[2] - en[0]) * 219474.6313632
            print(
                f"  HCl+ {basis:9s} {ham:6s}: E(2Pi3/2)={en[0]:.12f}  "
                f"dE_SO={s['spin_orbit_splitting_2Pi_cm1']:.3f} cm^-1  "
                f"Kramers_deg={s['kramers_degeneracy_err_au']:.2e}  ({s['wall_time_s']}s)"
            )
            odd_group["HClPlus_R24086"][basis][ham] = s

    results["benchmarks"]["OddElectron_KramersDoublets"] = odd_group

    # =========================================================================
    # 4. Multi-GAS (N_GAS = 3 RAS & N_GAS = 4 L_{2,3} Core-Hole) on HCl + AuH
    # =========================================================================
    print("\n=== [4/4] Running Multi-GAS (N_GAS=3 & N_GAS=4) HCl & Heavy AuH Benchmarks ===")
    mgas_group: Dict[str, Any] = {"HCl_R24086_RAS3": {}, "HCl_R24086_CVS_GAS4": {}, "AuH_R28794_dyallv2z_GAS3": {}}

    for basis, b_slug, is_cont, gas3_rows in [
        ("STO-3G", "STO3G", True, ["1 2 / 1", "6 8 / 3", "8 8 / 1"]),
        ("dyall.v2z", "dyallv2z", False, ["1 2 / 1", "6 8 / 3", "8 8 / 2"]),
    ]:
        mol_hcl = make_diatomic_mol(f"HCl R=2.4086 Bohr {basis}", 17, "Cl", 1, "H", 2.4086, basis)
        mgas_group["HCl_R24086_RAS3"][basis] = {}
        mgas_group["HCl_R24086_CVS_GAS4"][basis] = {}

        for ham, h_slug in [("2C-X2C", "2cX2C"), ("4C-DC", "4cDC")]:
            # N_GAS = 3 valence RAS (1Sigma+ + 3Pi_{2,1,0+,0-} = 7 spinor roots)
            wfx_ras3 = TMP_OUT_DIR / f"HCl_R24086_{b_slug}_{h_slug}_RAS3_KRSAGASSCF.wfx"
            inp_ras3 = build_krmcscf_inp(
                f"HCl {basis} {ham} N_GAS=3 KR-SA-RASSCF",
                ham, is_cont, 18, 0, 0, 5, gas3_rows, 7, thr_grd="1.0D-9"
            )
            s_r3 = run_dirac_job(f"hcl_{b_slug}_{h_slug}_ras3", mol_hcl, inp_ras3, wfx_ras3)
            print(
                f"  HCl RAS3 {basis:9s} {ham:6s}: E_SA = {s_r3['energy_dirac_au']:.12f}  "
                f"||g|| = {s_r3['kr_sagasscf']['gnorm']:.2e}  ({s_r3['wall_time_s']}s)"
            )
            mgas_group["HCl_R24086_RAS3"][basis][ham] = s_r3

            # N_GAS = 4 Cl L_{2,3} (2p_{1/2,3/2}^{-1} sigma*) core-excited CVS-KR-SA-GASSCF (.CVSROT 1)
            wfx_cvs4 = TMP_OUT_DIR / f"HCl_R24086_{b_slug}_{h_slug}_CVS_GAS4_KRSAGASSCF.wfx"
            inp_cvs4 = build_krmcscf_inp(
                f"HCl {basis} {ham} N_GAS=4 Cl L23 Core-Hole CVS-KR-SA-GASSCF",
                ham, is_cont, 18, 0, 0, 2,
                ["5 5 / 3", "7 7 / 1", "13 13 / 3", "14 14 / 1"],
                12, cvs_gas=1, thr_grd="1.0D-9"
            )
            s_c4 = run_dirac_job(f"hcl_{b_slug}_{h_slug}_cvs4", mol_hcl, inp_cvs4, wfx_cvs4)
            en_c4 = s_c4["kr_sagasscf"]["state_energies_au"]
            s_c4["cl_2p_L23_spin_orbit_splitting_au"] = en_c4[8] - en_c4[0]
            s_c4["cl_2p_L23_spin_orbit_splitting_eV"] = (en_c4[8] - en_c4[0]) * 27.211386245988
            print(
                f"  HCl CVS4 {basis:9s} {ham:6s}: E_SA = {s_c4['energy_dirac_au']:.12f}  "
                f"L23_SO = {s_c4['cl_2p_L23_spin_orbit_splitting_eV']:.4f} eV  ({s_c4['wall_time_s']}s)"
            )
            mgas_group["HCl_R24086_CVS_GAS4"][basis][ham] = s_c4

    # Heavy relativistic AuH (R = 2.8794 Bohr, dyall.v2z, 80e-, N_GAS = 3, 5 spinor roots)
    mol_auh = make_diatomic_mol("AuH R=2.8794 Bohr dyall.v2z", 79, "Au", 1, "H", 2.8794, "dyall.v2z")
    for ham, h_slug in [("2C-X2C", "2cX2C"), ("4C-DC", "4cDC")]:
        wfx_auh = TMP_OUT_DIR / f"AuH_R28794_dyallv2z_{h_slug}_GAS3_KRSAGASSCF.wfx"
        inp_auh = build_krmcscf_inp(
            f"AuH dyall.v2z {ham} N_GAS=3 KR-SA-GASSCF",
            ham, False, 80, 0, 0, 34,
            ["9 10 / 5", "10 12 / 1", "12 12 / 2"],
            5, amfi_ch=(+1 if ham == "2C-X2C" else None),
            max_macro=14, thr_grd="1.0D-7"
        )
        s_auh = run_dirac_job(f"auh_dyallv2z_{h_slug}", mol_auh, inp_auh, wfx_auh)
        en_auh = s_auh["kr_sagasscf"]["state_energies_au"]
        s_auh["3Sigma_0minus_1_zero_field_splitting_cm1"] = (en_auh[2] - en_auh[1]) * 219474.6313632
        print(
            f"  AuH GAS3 dyall.v2z {ham:6s}: E_SA = {s_auh['energy_dirac_au']:.12f}  "
            f"||g|| = {s_auh['kr_sagasscf']['gnorm']:.2e}  "
            f"int(psi^+psi)={s_auh['integrated_psi_dag_psi']:.10f}  "
            f"int(bar(psi)psi)={s_auh['integrated_psi_bar_psi']:.10f}  ({s_auh['wall_time_s']}s)"
        )
        mgas_group["AuH_R28794_dyallv2z_GAS3"][ham] = s_auh

    results["benchmarks"]["MultiGAS_and_HeavyRelativistic"] = mgas_group

    # =========================================================================
    # 5. Export Summary JSON & Sync All KR-SA-GASSCF WFX Files to Workspace
    # =========================================================================
    copied_wfx: List[str] = []
    for wfx_file in sorted(TMP_OUT_DIR.glob("*.wfx")):
        dest = GA_BENCH_DIR / wfx_file.name
        shutil.copy2(wfx_file, dest)
        copied_wfx.append(str(dest))

    results["exported_workspace_wfx_files"] = copied_wfx
    tmp_json = TMP_OUT_DIR / "dirac_krgasscf_summary.json"
    ga_json = GA_BENCH_DIR / "dirac_krgasscf_summary.json"
    tmp_json.write_text(json.dumps(results, indent=2), encoding="utf-8")
    shutil.copy2(tmp_json, ga_json)
    print(f"\n=== Wrote {ga_json} and copied {len(copied_wfx)} WFX files to {GA_BENCH_DIR} ===")
    return 0


if __name__ == "__main__":
    sys.exit(main())

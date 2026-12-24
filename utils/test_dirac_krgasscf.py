#!/usr/bin/env python3
"""End-to-end verification suite for DIRAC KR-SA-GASSCF (N_GAS = 1..8),
coupled-perturbed quaternion Z-vector relaxed properties, odd-electron Kramers
doublets + Zeeman KU splitting, core-hole CVS-GASSCF, and spinor PGA-WFX-2.0 export.
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Dict, Optional, Tuple

import h5py
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent
sys.path.insert(0, str(THIS_DIR))

from dirac_to_expanded_wfx import (  # noqa: E402
    WFX_TYPE_TO_LMN,
    build_canonical_probe_points,
    compute_raw_primitive_overlap,
    evaluate_wfx_relativistic_fields,
    parse_expanded_wfx_relativistic,
)


def read_mcdens_density(path: Path) -> Optional[np.ndarray]:
    """Flat 'MC  DENS' record of a DIRAC MCDENS file (Fortran sequential, 4-byte markers), or None."""
    data = path.read_bytes()
    recs, pos = [], 0
    while pos + 4 <= len(data):
        n = int(np.frombuffer(data[pos:pos + 4], dtype="<i4")[0])
        recs.append(data[pos + 4:pos + 4 + n])
        pos += 8 + n
    for i, rec in enumerate(recs[:-1]):
        if len(rec) == 32 and rec[:8] == b"********" and rec[24:32] == b"MC  DENS":
            return np.frombuffer(recs[i + 1], dtype="<f8")
    return None


def read_state_blocks(path: Path) -> Tuple[Dict[Tuple[int, str], np.ndarray], list]:
    """<State Specific 1-RDMs> blocks {(root, kind): matrix} and the <State Ensemble Metadata> rows."""
    txt = path.read_text(encoding="utf-8")
    sec = txt.split("<State Specific 1-RDMs>")[1].split("</State Specific 1-RDMs>")[0]
    blocks = {}
    for blk in re.findall(r"<RDM Block>\s*(.*?)\s*</RDM Block>", sec, re.DOTALL):
        lines = blk.splitlines()
        hdr = lines[0].split()
        vals = np.array(" ".join(lines[1:]).split(), dtype=float)
        n = int(round(np.sqrt(vals.size)))
        blocks[(int(hdr[0]), hdr[1])] = vals.reshape(n, n)
    meta = txt.split("<State Ensemble Metadata>")[1].split("</State Ensemble Metadata>")[0]
    rows = [ln.split() for ln in meta.strip().splitlines()[1:]]
    return blocks, rows


def sa_probe_points(nuc_coords: np.ndarray) -> np.ndarray:
    """Converter probe points (nuclei, near-nucleus, bond) plus two off-axis points."""
    pts = build_canonical_probe_points(nuc_coords)
    ctr = nuc_coords.mean(axis=0)
    return np.vstack([pts, ctr + np.array([[0.3, -0.2, 0.4], [-0.7, 0.5, -0.1]])])


def find_pam_binary() -> Path:
    env_pam = os.environ.get("DIRAC_PAM")
    if env_pam and Path(env_pam).is_file():
        return Path(env_pam)
    for rel in ("build_ecbrown", "build"):
        cand = REPO_ROOT / rel / "pam"
        if cand.is_file():
            return cand
    raise FileNotFoundError("Could not locate compiled DIRAC pam executable.")


class TestDiracKRSAGASSCF(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.pam = find_pam_binary()
        cls.tmpdir = Path(tempfile.mkdtemp(prefix="test_dirac_krgasscf_"))

    @classmethod
    def tearDownClass(cls) -> None:
        shutil.rmtree(cls.tmpdir, ignore_errors=True)

    def _run_job(
        self,
        name: str,
        mol_text: str,
        inp_text: str,
        extra_env: Optional[Dict[str, str]] = None,
        restart_h5: Optional[Path] = None,
        expect_converged: bool = True,
        expect_fail: bool = False,
    ) -> Tuple[Path, Path, Path, str]:
        wdir = self.tmpdir / name
        wdir.mkdir(parents=True, exist_ok=True)
        mol_path = wdir / "mol.mol"
        inp_path = wdir / "job.inp"
        mol_path.write_text(mol_text, encoding="utf-8")
        inp_path.write_text(inp_text, encoding="utf-8")
        if restart_h5 is not None:
            shutil.copyfile(restart_h5, wdir / "CHECKPOINT.h5")

        env = os.environ.copy()
        if extra_env:
            env.update(extra_env)

        cmd = [
            str(self.pam),
            "--noarch",
            "--nobackup",
            "--wfx",
            "--inp=job.inp",
            "--mol=mol.mol",
            "--get=CHECKPOINT.h5 DIRAC.wfx MCDENS",
        ]
        if restart_h5 is not None:
            cmd.append("--put=CHECKPOINT.h5")
        res = subprocess.run(cmd, cwd=wdir, env=env, capture_output=True, text=True)
        out_path = wdir / "job_mol.out"
        out_txt = out_path.read_text(encoding="utf-8", errors="replace") if out_path.is_file() else ""
        if expect_fail:
            self.assertNotEqual(res.returncode, 0, f"{name}: pam was expected to stop with an input error")
            return wdir, wdir / "CHECKPOINT.h5", wdir / "job_mol.wfx", out_txt
        self.assertEqual(
            res.returncode,
            0,
            msg=f"pam failed in {name}:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}\nOUT:\n{out_txt[-3500:]}",
        )
        wfx_path = wdir / "job_mol.wfx"
        self.assertTrue(wfx_path.is_file(), f"Missing {wfx_path}")
        f90_wfx = wdir / "DIRAC.wfx"
        self.assertTrue(f90_wfx.is_file(), f"Missing native Fortran {f90_wfx}")
        h5_path = wdir / "CHECKPOINT.h5"
        self.assertTrue(h5_path.is_file(), f"Missing {h5_path}")
        with h5py.File(h5_path, "r") as f:
            is_sagas = "/result/krmcscf_sagasscf/active" in f
        if is_sagas:
            self._assert_sa_density_exports(wdir, out_txt, expect_converged=expect_converged)
        return wdir, h5_path, wfx_path, out_txt

    def _assert_sa_density_exports(self, wdir: Path, out_txt: str, expect_converged: bool = True) -> None:
        """After KR-SA-GASSCF every density output must hold the state-averaged density
        dbar = sum_I w_I D_I (CI_UNRELAXED) of /result/krmcscf_sagasscf, or say what it holds:
        occupations_C1 (its diagonal, labelled), MCDENS, and the standard (scalar natural orbital)
        and spinor parts of the native DIRAC.wfx, which must agree with the converter's job_mol.wfx.
        The KR-SA-GASSCF orbitals and their C1 data are in /result/krmcscf_sagasscf/mobasis; the SCF
        group keeps the SCF wave function. The convergence status is on the checkpoint and in both
        WFX files, and "Converged" is printed only for a converged run."""
        with h5py.File(wdir / "CHECKPOINT.h5", "r") as f:
            sg = f["/result/krmcscf_sagasscf"]
            n_sp, n_rt = int(sg["n_spinors"][0]), int(sg["n_roots"][0])
            n_in, n_akp, n_ae = int(sg["n_inactive_kp"][0]), int(sg["n_active_kp"][0]), int(sg["n_active_elec"][0])
            kp_igas = np.asarray(sg["kp_igas"][:], dtype=int)
            has_zvec = int(sg["has_zvec"][0]) == 1
            e_sa_h5 = float(sg["sa_energy"][0])
            w = np.asarray(sg["weights"][:], dtype=float)
            d_all = (np.asarray(sg["krdm_unrel_re"][:]) + 1j * np.asarray(sg["krdm_unrel_im"][:])).reshape(n_rt, n_sp, n_sp)
            pair_diag = np.real(np.einsum("r,rpp->p", w, d_all).reshape(-1, 2).sum(axis=1))
            # convergence status of the orbital optimization
            converged = int(sg["converged"][0]) == 1
            conv_txt = sg["convergence"][()].decode().strip()
            self.assertEqual(converged, expect_converged, f"{wdir.name}: {conv_txt}")
            self.assertEqual(int(sg["convergence_status"][0]) == 0, converged)
            self.assertEqual(conv_txt.startswith("converged"), converged)
            self.assertLess(abs(float(sg["e_ci_minus_e_dm"][0])), 1e-8, f"{wdir.name}: E_CI - E_DM")
            if converged:
                self.assertLessEqual(float(sg["gnorm"][0]), float(sg["gnorm_threshold"][0]))
            groups = [g for g in ("/result/krmcscf_sagasscf/mobasis", "/result/krmcscf_sagasscf/x2c_mobasis/mobasis")
                      if g + "/occupations_C1" in f]
            self.assertGreater(len(groups), 0)
            # the SCF group still describes the SCF wave function
            for g_scf in ("/result/wavefunctions/scf/mobasis", "/result/wavefunctions/scf/x2c_mobasis/mobasis"):
                if g_scf + "/occupations_C1_source" in f:
                    self.assertEqual(f[g_scf + "/occupations_C1_source"][()].decode().strip(), "SCF occupations")
                if g_scf + "/orbitals_source" in f:
                    self.assertTrue(f[g_scf + "/orbitals_source"][()].decode().startswith("SCF orbitals"))
            exp_shid = np.where(np.arange(n_sp // 2) < n_in, -1, np.where(kp_igas > 0, 1, 0))
            for g in groups:
                mo = f[g]
                shid = np.asarray(mo["shell_id_C1"][:], dtype=int)
                occ_el = np.asarray(mo["occupations_C1"][:], dtype=float)[shid != -2]
                self.assertLess(np.max(np.abs(2.0 * occ_el - pair_diag)), 1e-12, f"{wdir.name} {g} occupations_C1")
                np.testing.assert_array_equal(shid[shid != -2], exp_shid, err_msg=f"{wdir.name} {g} shell_id_C1")
                occ_lbl = mo["occupations_C1_source"][()].decode()
                if converged:
                    self.assertTrue(occ_lbl.startswith("KR-SA-GASSCF state-averaged"))
                else:
                    self.assertTrue(occ_lbl.startswith("NOT CONVERGED"), occ_lbl)
                self.assertTrue(mo["orbitals_source"][()].decode().startswith("KR-SA-GASSCF final orbitals"))
                # occupations next to the orbitals: the same diagonal, in DIRAC orbital order
                self.assertLess(abs(2.0 * float(np.sum(mo["occupations"][:])) - float(np.sum(pair_diag))), 1e-10)
                # the case must discriminate: the SCF occupations (SCF group) are different
                g_scf = g.replace("/result/krmcscf_sagasscf", "/result/wavefunctions/scf")
                if g_scf + "/occupations" in f:
                    occ_scf = np.sort(2.0 * np.asarray(f[g_scf + "/occupations"][:], dtype=float))[::-1][: len(pair_diag)]
                    self.assertGreater(np.max(np.abs(np.sort(pair_diag)[::-1] - occ_scf)), 1e-3)

        # MCDENS: the state-averaged active density in quaternion form, trace = active electrons
        dv = read_mcdens_density(wdir / "MCDENS")
        self.assertIsNotNone(dv, f"{wdir.name}: no 'MC  DENS' record in MCDENS")
        nz_mc = dv.size // (n_akp * n_akp)
        self.assertIn(nz_mc, (1, 2, 4))
        self.assertEqual(dv.size, nz_mc * n_akp * n_akp)
        self.assertLess(abs(np.trace(dv[: n_akp * n_akp].reshape(n_akp, n_akp)) - n_ae), 1e-10)

        # Native DIRAC.wfx == converter job_mol.wfx (state-averaged density, every root listed)
        nat = parse_expanded_wfx_relativistic(str(wdir / "DIRAC.wfx"))
        conv = parse_expanded_wfx_relativistic(str(wdir / "job_mol.wfx"))
        for name, p, path in (("native", nat, wdir / "DIRAC.wfx"), ("converter", conv, wdir / "job_mol.wfx")):
            txt_w = path.read_text(encoding="utf-8")
            self.assertIn("KR-SA-GASSCF", txt_w.split("<Model>")[1].split("</Model>")[0])
            self.assertIsNotNone(p["sagas_convergence"], name)
            self.assertEqual(p["sagas_convergence"]["converged"], expect_converged, name)
            self.assertEqual("NOT CONVERGED" in txt_w.split("<Title>")[1].split("</Title>")[0], not expect_converged)
            # total energy of the file = state-averaged energy (the SCF group now keeps the SCF energy)
            m_e = re.search(r"<Energy = T \+ Vne \+ Vee \+ Vnn>\s*(\S+)", txt_w)
            self.assertIsNotNone(m_e, name)
            self.assertLess(abs(float(m_e.group(1)) - e_sa_h5), 1e-10, name)
            self.assertEqual(len(p["state_weights"]), n_rt, name)
            self.assertEqual(sum(b["kind"] == "CI_UNRELAXED" for b in p["krdm_blocks"]), n_rt, name)
            self.assertLess(np.max(np.abs(p["kp_occs"] - pair_diag)), 1e-12, name)
        self.assertEqual(nat["n_elec"], conv["n_elec"])
        self.assertEqual(nat["kramers_mode"], conv["kramers_mode"])
        self.assertEqual(len(nat["no_occs"]), len(conv["no_occs"]))
        self.assertLess(np.max(np.abs(nat["no_occs"] - conv["no_occs"])), 1e-10)
        pts = sa_probe_points(nat["nuc_coords"])
        fn = evaluate_wfx_relativistic_fields(nat, pts)
        fc = evaluate_wfx_relativistic_fields(conv, pts)
        rel = np.max(np.abs(fn["rho_core_no"] - fc["rho_core_no"]) / np.maximum(1e-12, np.abs(fc["rho_core_no"])))
        self.assertLess(rel, 1e-9, f"{wdir.name}: native vs converter standard-section density")
        self.assertLess(np.max(np.abs(fn["rho_core_no"] - fn["rho_large"])), 1e-10)
        self.assertLess(np.max(np.abs(fn["psi_dag_psi"] - fc["psi_dag_psi"])), 1e-10)
        # Per-root blocks and ensemble rows: same roots, weights, energies; the blocks are written in each
        # file's own natural orbitals (sign / degenerate rotation may differ), so compare invariants
        bn, rows_n = read_state_blocks(wdir / "DIRAC.wfx")
        bc, rows_c = read_state_blocks(wdir / "job_mol.wfx")
        self.assertEqual(sorted(bn), sorted(bc))
        self.assertEqual(len(bn), n_rt * (2 if has_zvec else 1))
        for key, mat_c in bc.items():
            mat_n = bn[key]
            self.assertLess(abs(np.trace(mat_n) - np.trace(mat_c)), 1e-10, f"{wdir.name} {key}")
            ev_n = np.sort(np.linalg.eigvalsh(0.5 * (mat_n + mat_n.T)))
            ev_c = np.sort(np.linalg.eigvalsh(0.5 * (mat_c + mat_c.T)))
            self.assertLess(np.max(np.abs(ev_n - ev_c)), 1e-10, f"{wdir.name} {key}")
        self.assertEqual(len(rows_n), n_rt)
        self.assertEqual(len(rows_c), n_rt)
        for r_n, r_c in zip(rows_n, rows_c):
            self.assertEqual((r_n[0], r_n[1], r_n[2], r_n[5]), (r_c[0], r_c[1], r_c[2], r_c[5]))
            self.assertLess(abs(float(r_n[3]) - float(r_c[3])), 1e-14)
            self.assertLess(abs(float(r_n[4]) - float(r_c[4])), 1e-12)
        # DHF properties after KR-SA-GASSCF are those of the SCF wave function, and say so
        if "Properties for DHF wave function" in out_txt:
            self.assertIn("NOTE: KR-SA-GASSCF was run.", out_txt)
        # "Converged" only when converged, and a visible warning otherwise
        self.assertEqual("Converged KR-SA-GASSCF Ensemble Energy" in out_txt, expect_converged)
        self.assertEqual("*** WARNING: KR-SA-GASSCF NOT CONVERGED ***" in out_txt, not expect_converged)

    def _assert_spinor_wfx_invariants(
        self,
        wfx_path: Path,
        expected_n_elec: int,
        expected_n_gas: int,
        expected_mode: str = "KR",
        expect_x2c_pc: bool = False,
        expect_4c_small: bool = False,
    ) -> Dict:
        txt = wfx_path.read_text(encoding="utf-8")
        for tag in [
            "<PGA Extended WFX Version>",
            "<Extended MO Count>",
            "<Extended MO Primitive Coefficients>",
            "<State Ensemble Metadata>",
            "<State Specific 1-RDMs>",
            "<State Interaction Matrix Elements>",
            "<Relativistic Hamiltonian>",
            "<Kramers Symmetry Mode>",
            "<GAS Subspace Specification>",
            "<Kramers Spinor Count>",
            "<Quaternion Kramers Spinor Basis>",
            "<Kramers State Specific Spinor 1-RDMs>",
        ]:
            self.assertIn(tag, txt, f"Missing tag {tag} in {wfx_path.name}")

        parsed = parse_expanded_wfx_relativistic(str(wfx_path))
        self.assertEqual(parsed["n_elec"], expected_n_elec)
        self.assertEqual(parsed["kramers_mode"], expected_mode)
        self.assertIsNotNone(parsed["gas_spec"])
        self.assertEqual(parsed["gas_spec"]["n_gas"], expected_n_gas)
        self.assertIsNotNone(parsed["sp_basis_l"])
        n_sp = parsed["n_spinors"]
        self.assertEqual(parsed["sp_basis_l"].shape[0], n_sp)

        # Verify explicit spinor metric orthonormality <psi_r | psi_s> = delta_{rs}
        coords_l = parsed["nuc_coords"][parsed["prim_l"][0] - 1]
        lmn_l = np.array([WFX_TYPE_TO_LMN[int(t)] for t in parsed["prim_l"][1]], dtype=int)
        s_prim_l = compute_raw_primitive_overlap(coords_l, lmn_l, parsed["prim_l"][2])
        gram_sp = np.einsum("ric,ij,sjc->rs", np.conj(parsed["sp_basis_l"]), s_prim_l, parsed["sp_basis_l"])
        if expect_4c_small:
            self.assertGreater(parsed["n_prim_s"], 0)
            coords_s = parsed["nuc_coords"][parsed["prim_s"][0] - 1]
            lmn_s = np.array([WFX_TYPE_TO_LMN[int(t)] for t in parsed["prim_s"][1]], dtype=int)
            s_prim_s = compute_raw_primitive_overlap(coords_s, lmn_s, parsed["prim_s"][2])
            gram_sp = gram_sp + np.einsum(
                "ric,ij,sjc->rs", np.conj(parsed["sp_basis_s"]), s_prim_s, parsed["sp_basis_s"]
            )
        self.assertLess(np.max(np.abs(gram_sp - np.eye(n_sp))), 1e-11)

        # Verify CI_UNRELAXED & ZVEC_RELAXED <KRDM Block> trace = N_e and Hermiticity
        unrel = [b for b in parsed["krdm_blocks"] if b["kind"] == "CI_UNRELAXED"]
        rel = [b for b in parsed["krdm_blocks"] if b["kind"] == "ZVEC_RELAXED"]
        self.assertGreaterEqual(len(unrel), 1)
        self.assertEqual(len(rel), len(unrel))
        for blk in parsed["krdm_blocks"]:
            rdm = blk["rdm"]
            self.assertLess(abs(np.real(np.trace(rdm)) - expected_n_elec), 1e-10)
            self.assertLess(np.max(np.abs(rdm - rdm.conj().T)), 1e-11)

        # Verify <KTDM Block> transition 1-RDMs are traceless (<Psi_I | N_hat | Psi_J> = 0 for I != J)
        for tblk in parsed["ktdm_blocks"]:
            self.assertNotEqual(tblk["bra"], tblk["ket"])
            self.assertLess(abs(np.trace(tblk["tdm"])), 1e-10)

        # Verify scalar core NO density matches spinor Large/2c density at probe points
        pts = np.array([[0.0, 0.0, 0.12], [0.08, -0.05, 0.95], [0.0, 0.0, 1.80]])
        fields = evaluate_wfx_relativistic_fields(parsed, pts)
        self.assertLess(np.max(np.abs(fields["rho_large"] - fields["rho_core_no"])), 1e-11)

        if expect_x2c_pc:
            self.assertIsNotNone(parsed["x2c_pc_block"])
            self.assertEqual(parsed["x2c_pc_block"]["mode"], "2C_X2C_PICTURE_CHANGE")
            int_bare, int_pc = parsed["x2c_pc_block"]["header_vals"][0], parsed["x2c_pc_block"]["header_vals"][1]
            self.assertLess(abs(int_bare - expected_n_elec), 1e-10)
            self.assertLess(abs(int_pc - expected_n_elec), 1e-10)
            tbl = parsed["x2c_pc_block"]["table"]
            # At nuclear cusp (row 0), picture-change 4c density differs measurably from bare 2c
            self.assertGreater(abs(tbl[0, 4] - tbl[0, 3]), 1e-5)
        elif expect_4c_small:
            self.assertIsNotNone(parsed["x2c_pc_block"])
            self.assertEqual(parsed["x2c_pc_block"]["mode"], "4C_DIRAC_COULOMB_REFERENCE")
            tbl = parsed["x2c_pc_block"]["table"]
            self.assertTrue(np.all(tbl[:, 4] >= tbl[:, 5] - 1e-15))
            self.assertGreater(np.max(tbl[:, 7]), 1e-5)

        return parsed

    def test_01_lih_levy_leblond_x2c_4cdc_and_zvector(self) -> None:
        mol_lih = """INTGRL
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
        # 1a. Levy-Leblond 5S+3T parity against spin-free PySCF reference
        t_w = 0.125 / 3.0
        w_5s3t = [
            0.125, t_w, t_w, t_w, 0.125,
            t_w, t_w, t_w, t_w, t_w, t_w,
            0.125, 0.125,
            0.0, 0.0, 0.0,
            0.125,
        ]
        w_str = " ".join(f"{w:.16f}" for w in w_5s3t)
        inp_ll = f"""**DIRAC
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
{w_str}
.MAX MACRO
30
.THRESH
1.0D-11
**PROPERTIES
.WAVE FUNCTION
2
 DHF
 KRMC
.DIPOLE
.WFX
*END OF
"""
        wdir_ll, h5_ll, wfx_ll, out_ll = self._run_job("lih_ll_5s3t", mol_lih, inp_ll)
        self._assert_spinor_wfx_invariants(wfx_ll, expected_n_elec=4, expected_n_gas=1)
        with h5py.File(h5_ll, "r") as f:
            sa_ll = float(f["/result/krmcscf_sagasscf/sa_energy"][0])
            gn_ll = float(f["/result/krmcscf_sagasscf/gnorm"][0])
            en_ll = np.asarray(f["/result/krmcscf_sagasscf/energies"][:], dtype=float)
            w_ll = np.asarray(f["/result/krmcscf_sagasscf/weights"][:], dtype=float)
            si_idx = np.asarray(f["/result/krmcscf_sagasscf/si_idx"][:], dtype=int).reshape(-1, 3)
            si_vals = np.asarray(f["/result/krmcscf_sagasscf/si_vals"][:], dtype=float).reshape(-1, 4)

        self.assertLess(gn_ll, 1e-11)
        self.assertLess(abs(sa_ll - (-7.6925515444181345)), 5e-9)
        self.assertLess(abs(en_ll[0] - (-7.881999622424454)), 5e-9)
        muz_ll = {int(b): float(v[2]) for (b, k, op), v in zip(si_idx, si_vals) if b == k and op == 1}
        self.assertLess(abs(muz_ll[1] - (-1.8192861057863206)), 2e-7)
        self.assertLess(abs(muz_ll[5] - (+1.715282071281658)), 2e-7)

        # MCDENS holds the state-averaged density: the KRMC property pass (MCDENS + NEWORB) gives
        # sum_I w_I mu_I of the unrelaxed state dipoles, and the converter writes that dipole
        mu_sa_z = sum(w_ll[b - 1] * v[2] for (b, k, op), v in zip(si_idx, si_vals) if b == k and op == 2)
        krmc_sec = out_ll.split("Properties for KRMC wave function")[1]
        m_dip = re.search(r"^z\s+\S+ a\.u\.\s+\S+ a\.u\.\s+([+\-]?\d+\.\d+) a\.u\.", krmc_sec, re.M)
        self.assertIsNotNone(m_dip)
        self.assertLess(abs(float(m_dip.group(1)) - mu_sa_z), 1e-7)
        dip_blk = wfx_ll.read_text(encoding="utf-8").split("<Dipole Moment AU>")[1].split("</Dipole Moment AU>")[0]
        self.assertLess(abs(float(dip_blk.split()[8]) - mu_sa_z), 1e-7)

        # The state-averaged density differs from the SCF one (same molecule, SCF only, .WFX)
        inp_ll_scf = inp_ll.replace(".KRMCSCF\n", "").split("*KRMCSCF")[0] + "**PROPERTIES\n.DIPOLE\n.WFX\n*END OF\n"
        wdir_scf, _, wfx_scf, _ = self._run_job("lih_ll_scf", mol_lih, inp_ll_scf)
        # KR-SA-GASSCF restarted on that SCF checkpoint: the labels written by the SCF run must not cut the
        # KR-SA-GASSCF text (a scalar string dataset keeps the length of its first write); checked in _run_job
        self._run_job("lih_ll_restart_on_scf", mol_lih, inp_ll, restart_h5=wdir_scf / "CHECKPOINT.h5")
        # The SCF wave function on the KR-SA-GASSCF checkpoint is exactly that of the SCF-only run
        # (orbitals, energy, eigenvalues, occupations, C1 data), and the DHF property pass after
        # KR-SA-GASSCF gives the SCF dipole (before: SA orbitals with SCF occupations, -1.91159)
        with h5py.File(h5_ll, "r") as f_sa, h5py.File(wdir_scf / "CHECKPOINT.h5", "r") as f_scf:
            g_scf = "result/wavefunctions/scf"
            self.assertEqual(float(f_sa[g_scf + "/energy"][0]), float(f_scf[g_scf + "/energy"][0]))
            for k in ("orbitals", "eigenvalues", "occupations", "shell_id", "orbitals_C1", "eigenvalues_C1",
                      "occupations_C1", "shell_id_C1"):
                a = np.asarray(f_sa[g_scf + "/mobasis/" + k][:], dtype=float)
                b = np.asarray(f_scf[g_scf + "/mobasis/" + k][:], dtype=float)
                self.assertEqual(a.shape, b.shape, k)
                self.assertLess(np.max(np.abs(a - b)), 1e-12, f"SCF group {k} changed by KR-SA-GASSCF")
            # the KR-SA-GASSCF orbitals are a complete mobasis group of their own
            mo_sa = f_sa["result/krmcscf_sagasscf/mobasis"]
            for k in ("n_basis", "n_mo", "nz", "n_fsym", "orbitals", "eigenvalues", "occupations", "shell_id"):
                self.assertIn(k, mo_sa)
            self.assertGreater(np.max(np.abs(np.asarray(mo_sa["orbitals"][:]) - np.asarray(f_scf[g_scf + "/mobasis/orbitals"][:]))), 1e-4)
        dhf_sec = out_ll.split("Properties for DHF wave function")[1].split("Properties for KRMC wave function")[0]
        m_dhf = re.search(r"^z\s+\S+ a\.u\.\s+\S+ a\.u\.\s+([+\-]?\d+\.\d+) a\.u\.", dhf_sec, re.M)
        out_scf = (wdir_scf / "job_mol.out").read_text(encoding="utf-8", errors="replace")
        m_scf = re.search(r"^z\s+\S+ a\.u\.\s+\S+ a\.u\.\s+([+\-]?\d+\.\d+) a\.u\.", out_scf, re.M)
        self.assertIsNotNone(m_dhf)
        self.assertIsNotNone(m_scf)
        self.assertLess(abs(float(m_dhf.group(1)) - float(m_scf.group(1))), 1e-8)
        p_scf = parse_expanded_wfx_relativistic(str(wfx_scf))
        p_sa = parse_expanded_wfx_relativistic(str(wdir_ll / "DIRAC.wfx"))
        np.testing.assert_allclose(p_scf["no_occs"], [2.0, 2.0], atol=1e-10)
        self.assertGreater(len(p_sa["no_occs"]), 2)
        pts = sa_probe_points(p_sa["nuc_coords"])
        rho_sa = evaluate_wfx_relativistic_fields(p_sa, pts)["rho_core_no"]
        rho_scf = evaluate_wfx_relativistic_fields(p_scf, pts)["rho_core_no"]
        self.assertGreater(np.max(np.abs(rho_sa - rho_scf) / np.abs(rho_scf)), 1e-2)

        # 1b. 2c-X2C and 4c-DC (16 equal-weight spinor roots = 4S+4T) + central finite-field Ez = +-0.0001 au
        mu_nuc_z = 3.015
        for ham_tag, ham_kw, is_x2c, is_4c in [
            ("x2c", ".X2C\n.NOAMFI", True, False),
            ("4cdc", ".LVCORR", False, True),
        ]:
            def make_inp(ez_val: float) -> str:
                op_blk = ""
                if abs(ez_val) > 0.0:
                    op_blk = f"\n.OPERATOR\n 'ZDIPLEN '\n COMFACTOR\n {ez_val:.12f}"
                return f"""**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
{ham_kw}{op_blk}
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
-1 16
.MAX MACRO
30
.THRESH
1.0D-11
**PROPERTIES
.DIPOLE
.WFX
*END OF
"""
            _, h5_0, wfx_0, _ = self._run_job(f"lih_{ham_tag}_0", mol_lih, make_inp(0.0))
            self._assert_spinor_wfx_invariants(
                wfx_0, expected_n_elec=4, expected_n_gas=1, expect_x2c_pc=is_x2c, expect_4c_small=is_4c
            )
            _, h5_p, _, _ = self._run_job(f"lih_{ham_tag}_p", mol_lih, make_inp(+1.0e-4))
            _, h5_m, _, _ = self._run_job(f"lih_{ham_tag}_m", mol_lih, make_inp(-1.0e-4))

            with h5py.File(h5_0, "r") as f0, h5py.File(h5_p, "r") as fp, h5py.File(h5_m, "r") as fm:
                si_i = np.asarray(f0["/result/krmcscf_sagasscf/si_idx"][:], dtype=int).reshape(-1, 3)
                si_v = np.asarray(f0["/result/krmcscf_sagasscf/si_vals"][:], dtype=float).reshape(-1, 4)
                ep = np.asarray(fp["/result/krmcscf_sagasscf/energies"][:], dtype=float) - 1.0e-4 * mu_nuc_z
                em = np.asarray(fm["/result/krmcscf_sagasscf/energies"][:], dtype=float) + 1.0e-4 * mu_nuc_z

            fd_muz = -(ep - em) / 2.0e-4
            muz_zvec = {int(b): float(v[2]) for (b, k, op), v in zip(si_i, si_v) if b == k and op == 1}
            for root_chk in [1, 2, 5, 6, 12, 14]:
                self.assertLess(
                    abs(muz_zvec[root_chk] - fd_muz[root_chk - 1]),
                    2e-6,
                    msg=f"{ham_tag} root {root_chk}: zvec={muz_zvec[root_chk]} vs FD={fd_muz[root_chk-1]}",
                )

    def test_02_odd_electron_oh_kramers_doublets_and_zeeman_ku(self) -> None:
        mol_oh_c2v = """INTGRL
OH R=1.8324 Bohr C2v (9e-)
Exact Bohr coordinates
C   2    2  X  Y
        8.    1
O       0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        1.    1
H       0.0000000000000000   0.0000000000000000   1.8324000000000000
LARGE BASIS STO-3G
FINISH
"""
        inp_oh = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
.LVCORR
**WAVE FUNCTIONS
.SCF
.KRMCSCF
*SCF
.CLOSED SHELL
8
.OPEN SHELL
1
1/2
.EVCCNV
1.0D-9  1.0D-8
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
1
.GAS SHELLS
1
7 7 / 5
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
        _, h5_kr, wfx_kr, _ = self._run_job("oh_4cdc_kr", mol_oh_c2v, inp_oh)
        self._assert_spinor_wfx_invariants(
            wfx_kr, expected_n_elec=9, expected_n_gas=1, expected_mode="KR", expect_4c_small=True
        )
        with h5py.File(h5_kr, "r") as f:
            en_kr = np.asarray(f["/result/krmcscf_sagasscf/energies"][:], dtype=float)
            gn_kr = float(f["/result/krmcscf_sagasscf/gnorm"][0])

        self.assertLess(gn_kr, 1e-10)
        # Exact Kramers two-fold degeneracy in both 2Pi_{3/2} and 2Pi_{1/2} doublets!
        self.assertLess(abs(en_kr[1] - en_kr[0]), 1e-12)
        self.assertLess(abs(en_kr[3] - en_kr[2]), 1e-12)
        so_split = en_kr[2] - en_kr[0]
        self.assertGreater(so_split, 4.0e-4)  # ~111 cm^-1 relativistic spin-orbit splitting

        # Also verify explicit multi-sector fermion double-group input (.CIROOTS 1 2 / .CIROOTS 2 2)
        inp_oh_multisec = inp_oh.replace(".CIROOTS\n-1 4", ".CIROOTS\n1 2\n.CIROOTS\n2 2")
        _, h5_ms, wfx_ms, _ = self._run_job("oh_4cdc_multisec", mol_oh_c2v, inp_oh_multisec)
        self._assert_spinor_wfx_invariants(
            wfx_ms, expected_n_elec=9, expected_n_gas=1, expected_mode="KR", expect_4c_small=True
        )
        with h5py.File(h5_ms, "r") as f:
            en_ms = np.asarray(f["/result/krmcscf_sagasscf/energies"][:], dtype=float)
        self.assertLess(abs(en_ms[0] - en_kr[0]), 1e-11)
        self.assertLess(abs(en_ms[2] - en_kr[0]), 1e-11)
        self.assertLess(abs(en_ms[1] - en_kr[2]), 1e-11)
        self.assertLess(abs(en_ms[3] - en_kr[2]), 1e-11)

        # Finite magnetic field B_z = 0.002 au in C2(z) symmetry -> KU Zeeman splitting!
        # (" XY" in the 3-column generator field; "C   2    1  XY" is read as generator X, i.e. Cs(yz),
        #  in which B_z breaks the symmetry and which the driver now refuses)
        mol_oh_c2 = mol_oh_c2v.replace("C   2    2  X  Y", "C   2    1 XY")
        _, h5_ku, wfx_ku, _ = self._run_job(
            "oh_4cdc_ku_bz", mol_oh_c2, inp_oh, extra_env={"PGA_DIRAC_BZ": "0.002"}
        )
        self._assert_spinor_wfx_invariants(
            wfx_ku, expected_n_elec=9, expected_n_gas=1, expected_mode="KU", expect_4c_small=True
        )
        with h5py.File(h5_ku, "r") as f:
            en_ku = np.asarray(f["/result/krmcscf_sagasscf/energies"][:], dtype=float)
        # Kramers doublets split cleanly under B_z = 0.002 au!
        self.assertGreater(abs(en_ku[1] - en_ku[0]), 1.0e-3)

    def test_03_multigas_ras3_and_core_hole_gas4_hcl(self) -> None:
        mol_hcl = """INTGRL
HCl R=2.4086 Bohr C2v
Exact Bohr coordinates
C   2    2  X  Y
       17.    1
Cl      0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        1.    1
H       0.0000000000000000   0.0000000000000000   2.4086000000000000
LARGE BASIS STO-3G
FINISH
"""
        # 3a. N_GAS = 3 KR-SA-RASSCF (5 core KPs, GAS1=1 KP [1,2], GAS2=3 KPs [6,8], GAS3=1 KP [8,8])
        inp_ras3 = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
.LVCORR
**WAVE FUNCTIONS
.SCF
.KRMCSCF
*SCF
.CLOSED SHELL
18
.EVCCNV
1.0D-10  1.0D-9
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
5
.GAS SHELLS
3
1 2 / 1
6 8 / 3
8 8 / 1
.CIROOTS
-1 7
.MAX MACRO
35
.THRESH
1.0D-10
**PROPERTIES
.DIPOLE
.WFX
*END OF
"""
        _, h5_ras3, wfx_ras3, _ = self._run_job("hcl_ras3_4cdc", mol_hcl, inp_ras3)
        self._assert_spinor_wfx_invariants(
            wfx_ras3, expected_n_elec=18, expected_n_gas=3, expect_4c_small=True
        )
        with h5py.File(h5_ras3, "r") as f:
            self.assertLess(float(f["/result/krmcscf_sagasscf/gnorm"][0]), 1e-9)

        # 3b. N_GAS = 4 Cl L_{2,3} (2p_{1/2,3/2}) core-excited CVS-KR-SA-GASSCF (.CVSROT 1)
        #     Cl+H STO-3G has 10 KPs total:
        #       Inactive = 2 (Cl 1s, 2s)
        #       GAS 1    = 3 (Cl 2p_{1/2,3/2}: 5 electrons = 1 core hole!)
        #       GAS 2    = 1 (Cl 3s: cum [7, 7])
        #       GAS 3    = 3 (Cl 3p: cum [13, 13])
        #       GAS 4    = 1 (sigma* virtual: cum [14, 14], 1 excited core electron!)
        inp_cvs4 = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
.LVCORR
**WAVE FUNCTIONS
.SCF
.KRMCSCF
*SCF
.CLOSED SHELL
18
.EVCCNV
1.0D-10  1.0D-9
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
2
.GAS SHELLS
4
5  5 / 3
7  7 / 1
13 13 / 3
14 14 / 1
.CVSROT
1
.CIROOTS
-1 12
.MAX MACRO
35
.THRESH
1.0D-10
**PROPERTIES
.DIPOLE
.WFX
*END OF
"""
        _, h5_cvs4, wfx_cvs4, _ = self._run_job("hcl_cvs4_4cdc", mol_hcl, inp_cvs4)
        self._assert_spinor_wfx_invariants(
            wfx_cvs4, expected_n_elec=18, expected_n_gas=4, expect_4c_small=True
        )
        with h5py.File(h5_cvs4, "r") as f:
            en_cvs = np.asarray(f["/result/krmcscf_sagasscf/energies"][:], dtype=float)
            gn_cvs = float(f["/result/krmcscf_sagasscf/gnorm"][0])
        self.assertLess(gn_cvs, 1e-9)
        # Cl 2p_{3/2}^{-1} sigma* (roots 1..8) vs Cl 2p_{1/2}^{-1} sigma* (roots 9..12) L_{2,3} SO splitting ~ 0.06 Ha!
        l23_split = en_cvs[8] - en_cvs[0]
        self.assertGreater(l23_split, 0.04)


    def test_04_complex_groups_convergence_status_and_ku_limit(self) -> None:
        """Regression tests of the second pass of fixes (2026-11-29):
        - complex point groups (Cs, C2) converge quadratically and stay converged; the Z-vector relaxed
          dipoles in Cs agree with finite field (imaginary orbital rotations, complex CI); the Krylov
          solver path gives the same energy and relaxed dipoles;
        - a deliberately unconverged run and a .MAX MACRO 0 run are reported and labelled NOT CONVERGED;
        - KU mode: B -> 0 reproduces the KR ensemble energy, .KUMODE without field is KR, and the
          Zeeman splittings of OH have the physical g factors (<J_z> half-integer);
        - C1 and a field that breaks the point-group symmetry are refused with a clear message."""
        # --- asymmetric H2O in Cs (mirror xy), X2C: complex CI vectors and imaginary rotations
        mol_h2o_cs = """INTGRL
H2O asymmetric, planar (Cs)
Exact Bohr coordinates
C   2    1  Z
        8.    1
O       0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        1.    2
H1      1.8000000000000000   0.0000000000000000   0.0000000000000000
H2     -0.5500000000000000   1.7200000000000000   0.0000000000000000
LARGE BASIS STO-3G
FINISH
"""

        def inp_h2o(ex_val: float, macro: int = 30, thresh: str = "1.0D-10") -> str:
            op_blk = "" if ex_val == 0.0 else f"\n.OPERATOR\n 'XDIPLEN '\n COMFACTOR\n {ex_val:.12f}"
            return f"""**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
.X2C
.NOAMFI{op_blk}
**WAVE FUNCTIONS
.SCF
.KRMCSCF
*SCF
.CLOSED SHELL
10
.EVCCNV
1.0D-10  1.0D-9
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
3
.GAS SHELLS
1
4 4 / 3
.CIROOTS
-1 4
.MAX MACRO
{macro}
.THRESH
{thresh}
**PROPERTIES
.DIPOLE
.WFX
*END OF
"""

        _, h5_0, _, out_0 = self._run_job("h2o_cs_0", mol_h2o_cs, inp_h2o(0.0))
        _, h5_p, _, _ = self._run_job("h2o_cs_p", mol_h2o_cs, inp_h2o(+1.0e-4))
        _, h5_m, _, _ = self._run_job("h2o_cs_m", mol_h2o_cs, inp_h2o(-1.0e-4))
        gnorms = [float(x) for x in re.findall(r"\[KR-SA-GASSCF\] Iter\s+\d+\s+E_SA =\s+\S+\s+\|\|g_orb\|\| =\s+(\S+)", out_0)]
        self.assertLessEqual(len(gnorms), 9)               # quadratic convergence (it stalled at 2.9e-2 before)
        self.assertLess(gnorms[-1], 1e-10)
        self.assertEqual(gnorms[-1], min(gnorms))          # stays converged (no drift after the minimum)
        with h5py.File(h5_0, "r") as f0, h5py.File(h5_p, "r") as fp, h5py.File(h5_m, "r") as fm:
            sa0 = float(f0["/result/krmcscf_sagasscf/sa_energy"][0])
            si_i = np.asarray(f0["/result/krmcscf_sagasscf/si_idx"][:], dtype=int).reshape(-1, 3)
            si_v = np.asarray(f0["/result/krmcscf_sagasscf/si_vals"][:], dtype=float).reshape(-1, 4)
            ep = np.asarray(fp["/result/krmcscf_sagasscf/energies"][:], dtype=float)
            em = np.asarray(fm["/result/krmcscf_sagasscf/energies"][:], dtype=float)
        self.assertLess(abs(sa0 - (-74.71703793821)), 1e-9)
        mu_nuc_x = 1.8 - 0.55
        fd_mux = -((ep - 1.0e-4 * mu_nuc_x) - (em + 1.0e-4 * mu_nuc_x)) / 2.0e-4
        mux_rel = {int(b): float(v[0]) for (b, k, op), v in zip(si_i, si_v) if b == k and op == 1}
        for root in range(1, 5):   # root 1 relaxation is -0.010 au; it was wrong by -0.092 au before
            self.assertLess(abs(mux_rel[root] - fd_mux[root - 1]), 2e-6, msg=f"Cs root {root}")

        # --- the same with the matrix-free Krylov solver (default above 200 rotation parameters); its
        #     macro convergence is linear (micro solver capped), hence the looser threshold
        _, h5_k, _, _ = self._run_job("h2o_cs_krylov", mol_h2o_cs, inp_h2o(0.0, macro=40, thresh="1.0D-7"),
                                      extra_env={"PGA_KRYLOV_THRESH": "0"})
        with h5py.File(h5_k, "r") as fk:
            self.assertEqual(int(fk["/result/krmcscf_sagasscf/converged"][0]), 1)
            self.assertLess(abs(float(fk["/result/krmcscf_sagasscf/sa_energy"][0]) - sa0), 1e-9)
            si_ik = np.asarray(fk["/result/krmcscf_sagasscf/si_idx"][:], dtype=int).reshape(-1, 3)
            si_vk = np.asarray(fk["/result/krmcscf_sagasscf/si_vals"][:], dtype=float).reshape(-1, 4)
        mux_k = {int(b): float(v[0]) for (b, k, op), v in zip(si_ik, si_vk) if b == k and op == 1}
        for root in range(1, 5):
            self.assertLess(abs(mux_k[root] - mux_rel[root]), 1e-5, msg=f"Krylov Z-vector, Cs root {root}")

        # --- OH: genuine C2(z) (" XY", the generator field has 3 columns) equals C2v
        mol_oh = """INTGRL
OH R=1.8324 Bohr (9e-)
Exact Bohr coordinates
C   2    {ngen} {gens}
        8.    1
O       0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        1.    1
H       0.0000000000000000   0.0000000000000000   1.8324000000000000
LARGE BASIS STO-3G
FINISH
"""
        inp_oh = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
.LVCORR
**WAVE FUNCTIONS
.SCF
.KRMCSCF
*SCF
.CLOSED SHELL
8
.OPEN SHELL
1
1/2
.EVCCNV
1.0D-9  1.0D-8
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
1
.GAS SHELLS
1
7 7 / 5{kumode}
.CIROOTS
-1 4
.MAX MACRO
30
.THRESH
1.0D-11
**PROPERTIES
.WFX
*END OF
"""
        mol_c2v = mol_oh.format(ngen=2, gens=" X  Y")
        mol_c2 = mol_oh.format(ngen=1, gens="XY")
        _, h5_c2v, _, _ = self._run_job("oh_c2v_kr", mol_c2v, inp_oh.format(kumode=""))
        _, h5_c2, _, out_c2 = self._run_job("oh_c2_kr", mol_c2, inp_oh.format(kumode=""))
        self.assertIn("Rotation about the z-axis", out_c2)
        _, h5_ku0, _, _ = self._run_job("oh_c2_ku_b0", mol_c2, inp_oh.format(kumode="\n.KUMODE"))
        _, h5_kub, _, _ = self._run_job("oh_c2_ku_b1e-6", mol_c2, inp_oh.format(kumode=""),
                                        extra_env={"PGA_DIRAC_BZ": "1.0e-6"})
        e_sa = {}
        for tag, h5p in (("c2v", h5_c2v), ("c2", h5_c2), ("ku0", h5_ku0), ("kub", h5_kub)):
            with h5py.File(h5p, "r") as f:
                e_sa[tag] = float(f["/result/krmcscf_sagasscf/sa_energy"][0])
                if tag in ("ku0", "kub"):
                    self.assertEqual(int(f["/result/krmcscf_sagasscf/ku_mode"][0]), 1)
                if tag == "kub":
                    en_kub = np.asarray(f["/result/krmcscf_sagasscf/energies"][:], dtype=float)
                    si_i = np.asarray(f["/result/krmcscf_sagasscf/si_idx"][:], dtype=int).reshape(-1, 3)
                    si_v = np.asarray(f["/result/krmcscf_sagasscf/si_vals"][:], dtype=float).reshape(-1, 4)
                    lz = {int(b): float(v[2]) for (b, k, op), v in zip(si_i, si_v) if b == k and op == 3}
                    sz = {int(b): float(v[2]) for (b, k, op), v in zip(si_i, si_v) if b == k and op == 4}
        self.assertLess(abs(e_sa["c2"] - e_sa["c2v"]), 1e-10)     # C2 drifted 1.1e-4 above C2v before
        self.assertLess(abs(e_sa["ku0"] - e_sa["c2"]), 1e-12)     # KU without field is KR
        self.assertLess(abs(e_sa["kub"] - e_sa["c2"]), 1e-10)     # B -> 0: complete doublets, O(B^2)
        # Zeeman operator 1/2 B (L + 2S): J_z = L_z + S_z is conserved (linear molecule), so <J_z> is a
        # half-integer for every state; the KR ground doublet of OH (pi^3, inverted) is 2Pi_3/2,
        # split by 2B (g = 2), and 2Pi_1/2 has g ~ 0. Before the sign fix of L the driver used
        # 1/2 B (-L + 2S): <L_z> + <S_z> was -0.50011 / -1.49989 and the g factors were swapped.
        for root, jz in ((1, 1.5), (2, 1.5), (3, 0.5), (4, 0.5)):
            self.assertLess(abs(abs(lz[root] + sz[root]) - jz), 1e-6, msg=f"<J_z> of root {root}")
        self.assertLess(abs((en_kub[1] - en_kub[0]) - 2.0e-6), 1e-9)
        self.assertLess(abs(en_kub[3] - en_kub[2]), 1e-9)

        # --- non-convergence is reported and labelled (LiH, Levy-Leblond)
        mol_lih = """INTGRL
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
        inp_lih = """**DIRAC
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
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
1
.GAS SHELLS
1
2 2 / 5
.CIROOTS
-1 4
.MAX MACRO
{macro}
.THRESH
1.0D-12
**PROPERTIES
.WFX
*END OF
"""
        _, h5_nc, _, out_nc = self._run_job("lih_unconverged", mol_lih, inp_lih.format(macro=1), expect_converged=False)
        with h5py.File(h5_nc, "r") as f:
            self.assertEqual(int(f["/result/krmcscf_sagasscf/convergence_status"][0]), 1)
        self.assertIn("maximum number of macro iterations", out_nc)
        _, h5_m0, _, out_m0 = self._run_job("lih_macro0", mol_lih, inp_lih.format(macro=0), expect_converged=False)
        with h5py.File(h5_m0, "r") as f:
            self.assertEqual(int(f["/result/krmcscf_sagasscf/convergence_status"][0]), 2)
        self.assertIn("orbitals not optimized", out_m0)

        # --- input limitations are refused cleanly
        _, _, _, out_c1 = self._run_job("oh_c1_refused", mol_oh.format(ngen=0, gens=""), inp_oh.format(kumode=""),
                                        expect_fail=True)
        self.assertIn("quaternion algebra (NZ = 4", out_c1)
        _, _, _, out_br = self._run_job("oh_cs_bz_refused", mol_oh.format(ngen=1, gens=" X"), inp_oh.format(kumode=""),
                                        extra_env={"PGA_DIRAC_BZ": "0.002"}, expect_fail=True)
        self.assertIn("is not totally symmetric in the point group", out_br)

    def test_05_dense_ci_sector_limit_and_lapack_solver(self) -> None:
        """Dense CI sectors: the memory/determinant limit (.SADENSE, DIRAC_SADENSE) refuses with a precise message,
        and the LAPACK diagonalization that replaces Jacobi/QDIAG above 1500 determinants (forced here on a
        45-determinant sector with DIRAC_SADENSE_SOLVER=LAPACK) gives the same energies, with real (C2v) and
        complex (Cs) CI vectors."""
        mol_lih = """INTGRL
LiH R=3.015 Bohr {sym}
Exact Bohr coordinates
C   2    {ngen}  {gens}
        3.    1
Li      0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        1.    1
H       0.0000000000000000   0.0000000000000000   3.0150000000000000
LARGE BASIS STO-3G
FINISH
"""
        inp_lih = """**DIRAC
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
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
1
.GAS SHELLS
1
2 2 / 5
.CIROOTS
-1 4
.MAX MACRO
30
.THRESH
1.0D-10{extra}
**PROPERTIES
.WFX
*END OF
"""
        mol_c2v = mol_lih.format(sym="C2v", ngen=2, gens="X  Y")
        mol_cs = mol_lih.format(sym="Cs", ngen=1, gens="X")
        energies = {}
        for tag, mol in (("c2v", mol_c2v), ("cs", mol_cs)):
            for solver, env in (("legacy", {"DIRAC_SADENSE_SOLVER": "AUTO"}), ("lapack", {"DIRAC_SADENSE_SOLVER": "LAPACK"})):
                _, h5, _, out = self._run_job(f"lih_dense_{tag}_{solver}", mol, inp_lih.format(extra=""), extra_env=env)
                self.assertIn("Dense CI sectors: every sector is diagonalized completely", out)
                self.assertRegex(out, r"limit : .* of memory \(automatic: 70% of the .* available")
                expect = "LAPACK" if solver == "lapack" else ("Jacobi" if tag == "c2v" else "QDIAG")
                self.assertRegex(out, r"\n\s+1\s+45\s+" + expect + r"\s")
                self.assertRegex(out, r"Dense CI: \d+ complete sector diagonalizations")
                with h5py.File(h5, "r") as f:
                    en = np.asarray(f["/result/krmcscf_sagasscf/energies"][:], dtype=float)
                    energies[(tag, solver)] = (float(f["/result/krmcscf_sagasscf/sa_energy"][0]), en)
        for tag in ("c2v", "cs"):
            e_leg, en_leg = energies[(tag, "legacy")]
            e_lap, en_lap = energies[(tag, "lapack")]
            self.assertLess(abs(e_lap - e_leg), 1e-10, f"{tag}: LAPACK vs Jacobi/QDIAG state-average energy")
            self.assertLess(np.max(np.abs(en_lap - en_leg)), 1e-10, f"{tag}: LAPACK vs Jacobi/QDIAG root energies")
        self.assertLess(abs(energies[("cs", "lapack")][0] - energies[("c2v", "lapack")][0]), 1e-9)

        # --- limits are refused with sector, size, bytes and the way to raise them
        _, _, _, out_det = self._run_job("lih_dense_limit_det", mol_c2v, inp_lih.format(extra="\n.SADENSE\n10"),
                                         expect_fail=True)
        self.assertIn("sector 1 has 45 determinants, more than the limit of 10 (keyword .SADENSE)", out_det)
        self.assertIn("Raise the limit with .SADENSE under *KRMCSCF", out_det)
        _, _, _, out_mem = self._run_job("lih_dense_limit_mem", mol_c2v, inp_lih.format(extra="\n.SADENSE\n1 KB"),
                                         expect_fail=True)
        self.assertIn("the dense CI sectors need more memory than allowed", out_mem)
        self.assertIn("Largest sector 1: NDET = 45", out_mem)
        self.assertRegex(out_mem, r"Budget: 1\.0 KiB = 1024 bytes \(keyword \.SADENSE\)")
        self.assertIn("DIRAC_SADENSE=", out_mem)
        _, _, _, out_env = self._run_job("lih_dense_limit_env", mol_c2v, inp_lih.format(extra=""),
                                         extra_env={"DIRAC_SADENSE": "10 DET"}, expect_fail=True)
        self.assertIn("(environment DIRAC_SADENSE)", out_env)
        # the keyword has priority over the environment variable
        _, _, _, out_kw = self._run_job("lih_dense_limit_kw_over_env", mol_c2v,
                                        inp_lih.format(extra="\n.SADENSE\n100 DET"),
                                        extra_env={"DIRAC_SADENSE": "10 DET"})
        self.assertIn("limit : 100 determinants per sector (keyword .SADENSE)", out_kw)
        # an explicit budget is used as given (here 2 GB), and 1500 reproduces the former limit
        _, _, _, out_gb = self._run_job("lih_dense_limit_gb", mol_c2v, inp_lih.format(extra="\n.SADENSE\n2 GB"))
        self.assertIn("limit : 2.00 GiB of memory (keyword .SADENSE)", out_gb)
        # unreadable values stop the input reader
        _, _, _, out_bad = self._run_job("lih_dense_limit_bad", mol_c2v, inp_lih.format(extra="\n.SADENSE\n3 XB"),
                                         expect_fail=True)
        self.assertIn("Cannot read .SADENSE", out_bad)


    def test_06_two_sectors_with_three_mk_blocks(self) -> None:
        """Every CI sector needs its own determinant-block tables (IMK2/NMK2 of /DCI_GASCIP/, left there by the sector
        that GASCIP_GENDET generated last). OH (6-31G), 7 electrons in 6 Kramers pairs, sectors 1 and 2 of 396
        determinants with three MK blocks each, in mirrored order: with the tables of the last sector the density
        matrices of the first one were wrong, E_CI - E_DM was 9.8E-6 hartree and the run stopped at the first
        iteration (CI and Z-vector only, no orbital step)."""
        mol_oh = """INTGRL
OH R=1.8324 Bohr C2v (9e-), 6-31G
Exact Bohr coordinates
C   2    2  X  Y
        8.    1
O       0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS 6-31G
        1.    1
H       0.0000000000000000   0.0000000000000000   1.8324000000000000
LARGE BASIS 6-31G
FINISH
"""
        inp_oh = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
1
**HAMILTONIAN
.LVCORR
**WAVE FUNCTIONS
.SCF
.KRMCSCF
*SCF
.CLOSED SHELL
8
.OPEN SHELL
1
1/2
.EVCCNV
1.0D-9  1.0D-8
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
1
.GAS SHELLS
1
7 7 / 6
.CIROOTS
1 2
.CIROOTS
2 2
.MAX MACRO
0
**PROPERTIES
.WFX
*END OF
"""
        _, h5, _, out = self._run_job("oh_two_sectors_3mk", mol_oh, inp_oh, expect_converged=False)
        self.assertRegex(out, r"Sector\s+1 \(sym=\s+1\): NDET =\s+396")
        self.assertRegex(out, r"Sector\s+2 \(sym=\s+2\): NDET =\s+396")
        with h5py.File(h5, "r") as f:
            g = f["/result/krmcscf_sagasscf"]
            self.assertEqual(int(g["convergence_status"][0]), 2)     # orbitals not optimized, not "densities inconsistent"
            self.assertLess(abs(float(g["e_ci_minus_e_dm"][0])), 1e-11)
            self.assertEqual(int(g["has_zvec"][0]), 1)


if __name__ == "__main__":
    import argparse
    _p = argparse.ArgumentParser(add_help=False)
    _p.add_argument("--pam", dest="pam_path", default=None)
    _ns, _rest = _p.parse_known_args(sys.argv[1:])
    if _ns.pam_path:
        os.environ["DIRAC_PAM"] = _ns.pam_path
    sys.argv = [sys.argv[0], *_rest]
    unittest.main(verbosity=2)

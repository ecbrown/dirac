#!/usr/bin/env python3
"""End-to-end verification suite for DIRAC KR-SA-GASSCF (N_GAS = 1..8),
coupled-perturbed quaternion Z-vector relaxed properties, odd-electron Kramers
doublets + Zeeman KU splitting, core-hole CVS-GASSCF, and spinor PGA-WFX-2.0 export.
"""

import os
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
    compute_raw_primitive_overlap,
    evaluate_wfx_relativistic_fields,
    parse_expanded_wfx_relativistic,
)


def find_pam_binary() -> Path:
    env_pam = os.environ.get("DIRAC_PAM")
    if env_pam and Path(env_pam).is_file():
        return Path(env_pam)
    cand = REPO_ROOT / "build_ecbrown" / "pam"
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
    ) -> Tuple[Path, Path, Path, str]:
        wdir = self.tmpdir / name
        wdir.mkdir(parents=True, exist_ok=True)
        mol_path = wdir / "mol.mol"
        inp_path = wdir / "job.inp"
        mol_path.write_text(mol_text, encoding="utf-8")
        inp_path.write_text(inp_text, encoding="utf-8")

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
            "--get=CHECKPOINT.h5 DIRAC.wfx",
        ]
        res = subprocess.run(cmd, cwd=wdir, env=env, capture_output=True, text=True)
        out_path = wdir / "job_mol.out"
        out_txt = out_path.read_text(encoding="utf-8", errors="replace") if out_path.is_file() else ""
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
        return wdir, h5_path, wfx_path, out_txt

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
.DIPOLE
.WFX
*END OF
"""
        _, h5_ll, wfx_ll, _ = self._run_job("lih_ll_5s3t", mol_lih, inp_ll)
        self._assert_spinor_wfx_invariants(wfx_ll, expected_n_elec=4, expected_n_gas=1)
        with h5py.File(h5_ll, "r") as f:
            sa_ll = float(f["/result/krmcscf_sagasscf/sa_energy"][0])
            gn_ll = float(f["/result/krmcscf_sagasscf/gnorm"][0])
            en_ll = np.asarray(f["/result/krmcscf_sagasscf/energies"][:], dtype=float)
            si_idx = np.asarray(f["/result/krmcscf_sagasscf/si_idx"][:], dtype=int).reshape(-1, 3)
            si_vals = np.asarray(f["/result/krmcscf_sagasscf/si_vals"][:], dtype=float).reshape(-1, 4)

        self.assertLess(gn_ll, 1e-11)
        self.assertLess(abs(sa_ll - (-7.6925515444181345)), 5e-9)
        self.assertLess(abs(en_ll[0] - (-7.881999622424454)), 5e-9)
        muz_ll = {int(b): float(v[2]) for (b, k, op), v in zip(si_idx, si_vals) if b == k and op == 1}
        self.assertLess(abs(muz_ll[1] - (-1.8192861057863206)), 2e-7)
        self.assertLess(abs(muz_ll[5] - (+1.715282071281658)), 2e-7)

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
        mol_oh_c2 = mol_oh_c2v.replace("C   2    2  X  Y", "C   2    1  XY")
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


if __name__ == "__main__":
    unittest.main(verbosity=2)

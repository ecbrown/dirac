#!/usr/bin/env python3
"""
Automated Verification Suite for DIRAC Native PGA-WFX-2.0 Expanded .wfx Export.

Tests both:
  (a) Native Fortran **PROPERTIES .WFX export (`src/prp/pga_wfx_export.F90`) and
      automatic C1 checkpoint synchronization (`PGA_SYNC_C1_CHECKPOINT`), and
  (b) `pam --wfx` / `utils/dirac_to_expanded_wfx.py` post-processing across
      Levy-Leblond, 2c-X2C, 4c-DHF (including finite electric fields, PAMPRPRSP
      excitations/polarizabilities/NMR shieldings, and C2v symmetry), and
      4c-KRMCSCF natural orbitals.

Usage:
    python3 utils/test_dirac_wfx.py [--pam /path/to/build/pam]
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent
sys.path.insert(0, str(THIS_DIR))

from dirac_to_expanded_wfx import (
    evaluate_wfx_relativistic_fields,
    fmt_floats_5,
    mp2_c1_column_to_native_map,
    parse_expanded_wfx_relativistic,
    unfold_c1_basis_group,
    verify_aimh5_against_wfx,
    verify_mp2_energy_components,
)


def find_pam_executable() -> Path:
    env_pam = os.environ.get("DIRAC_PAM")
    if env_pam and Path(env_pam).is_file():
        return Path(env_pam).resolve()
    candidates = [
        REPO_ROOT / "build_ecbrown" / "pam",
        REPO_ROOT / "build" / "pam",
        THIS_DIR.parent / "pam",
    ]
    for c in candidates:
        if c.is_file():
            return c.resolve()
    raise FileNotFoundError("Could not locate compiled 'pam' script; set DIRAC_PAM=/path/to/pam")


class TestDiracExpandedWFX(unittest.TestCase):
    pam_bin: Path
    tmpdir: Path

    @classmethod
    def setUpClass(cls) -> None:
        cls.pam_bin = find_pam_executable()
        cls.tmpdir = Path(tempfile.mkdtemp(prefix="test_dirac_pga_wfx_"))

    @classmethod
    def tearDownClass(cls) -> None:
        if cls.tmpdir.exists():
            shutil.rmtree(cls.tmpdir, ignore_errors=True)

    def _run_pam(self, sub: str, mol_txt: str, inp_txt: str, get_spec: str = "") -> Path:
        wdir = self.tmpdir / sub
        wdir.mkdir(parents=True, exist_ok=True)
        (wdir / "mol.mol").write_text(mol_txt, encoding="utf-8")
        (wdir / "job.inp").write_text(inp_txt, encoding="utf-8")
        cmd = [str(self.pam_bin), "--noarch", "--nobackup", "--wfx", "--mol=mol.mol", "--inp=job.inp"]
        if get_spec and "DIRAC.wfx=fortran.wfx" in get_spec and "DIRAC.aim.h5" not in get_spec:
            get_spec = f"{get_spec} DIRAC.aim.h5=fortran.aim.h5"
        if get_spec:
            cmd.append(f"--get={get_spec}")
        proc = subprocess.run(cmd, cwd=str(wdir), capture_output=True, text=True)
        self.assertEqual(
            proc.returncode,
            0,
            msg=f"pam failed in {sub}:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
        )
        wfx = wdir / "job_mol.wfx"
        self.assertTrue(wfx.is_file(), f"Expected {wfx} to be generated")
        aim_h5 = wdir / "job_mol.aim.h5"
        self.assertTrue(aim_h5.is_file(), f"Expected {aim_h5} to be generated")
        verify_aimh5_against_wfx(wfx, aim_h5)
        if get_spec and "DIRAC.wfx=fortran.wfx" in get_spec:
            self.assertTrue((wdir / "fortran.wfx").is_file(), f"Expected {wdir / 'fortran.wfx'} to be fetched")
            self.assertTrue((wdir / "fortran.aim.h5").is_file(), f"Expected {wdir / 'fortran.aim.h5'} to be fetched")
            verify_aimh5_against_wfx(wdir / "fortran.wfx", wdir / "fortran.aim.h5")
        return wdir

    def _assert_required_tags(self, wfx_text: str, require_small: bool, require_si: bool = False) -> None:
        required = [
            "<Title>",
            "<Keywords>",
            "<Number of Nuclei>",
            "<Number of Primitives>",
            "<Number of Occupied Molecular Orbitals>",
            "<Model>",
            "<Nuclear Cartesian Coordinates>",
            "<Primitive Centers>",
            "<Primitive Types>",
            "<Primitive Exponents>",
            "<Molecular Orbital Occupation Numbers>",
            "<Molecular Orbital Primitive Coefficients>",
            "<Energy = T + Vne + Vee + Vnn>",
            "<PGA Extended WFX Version>",
            "PGA-WFX-2.0  DIRAC",
            "<Extended MO Count>",
            "<Extended MO Primitive Coefficients>",
            "<External Electromagnetic Fields>",
            "<State Ensemble Metadata>",
            "<State Specific 1-RDMs>",
            "<Relativistic 4c and X2C Spinor Blocks>",
            "<Relativistic Hamiltonian>",
            "<Small Component Primitive Count>",
            "<Kramers Pair Spinor Count>",
            "<Kramers Spinor Quaternion Coefficients>",
            "<Relativistic Response Properties>",
            "<End of WFX File>",
        ]
        for tag in required:
            self.assertIn(tag, wfx_text, f"Missing required tag {tag}")
        if require_small:
            self.assertIn("<Small Component Primitive Types>", wfx_text)
            self.assertIn("<Small Quaternion Q0 Q1 Q2 Q3>", wfx_text)
        if require_si:
            self.assertIn("<State Interaction Matrix Elements>", wfx_text)

    def test_adjacent_primitive_exponents_remain_distinct(self) -> None:
        adjacent = np.nextafter(1.0, 2.0)
        with h5py.File(self.tmpdir / "nearby-exponents.h5", "w") as checkpoint:
            basis = checkpoint.create_group("basis")
            for name in ("n_ao", "n_shells", "orbmom", "n_cont"):
                basis[name] = [1]
            basis["n_prim"] = [3]
            basis["center"] = [0.0, 0.0, 0.0]
            basis["exponents"] = [1.0, adjacent, 1.0]
            basis["contractions"] = [1.0, 2.0, 3.0]
            expanded = unfold_c1_basis_group(basis, np.zeros((1, 3)))

        np.testing.assert_array_equal(expanded["exponents"], [1.0, adjacent])
        np.testing.assert_array_equal(expanded["prim_to_ao"], [[4.0], [2.0]])
        exponent_text = fmt_floats_5(expanded["exponents"], decimals=16)
        np.testing.assert_array_equal(np.fromstring(exponent_text, sep=" "), [1.0, adjacent])

    def test_high_shell_types_follow_keith_order_in_cartesian_basis(self) -> None:
        with h5py.File(self.tmpdir / "high-shell-types.h5", "w") as checkpoint:
            basis = checkpoint.create_group("basis")
            basis["n_ao"] = [49]
            basis["n_shells"] = [2]
            basis["orbmom"] = [6, 7]
            basis["n_cont"] = [1, 1]
            basis["n_prim"] = [1, 1]
            basis["center"] = np.zeros((2, 3))
            basis["exponents"] = [0.7, 1.1]
            basis["contractions"] = [2.0, 3.0]
            expanded = unfold_c1_basis_group(basis, np.zeros((1, 3)))

        # HERMIT starts with pure x, while the WFX table starts with pure z.
        np.testing.assert_array_equal(expanded["types"], [*range(56, 35, -1), *range(84, 56, -1)])
        np.testing.assert_array_equal(expanded["lmn"][[0, 20, 21, 48]], [
            [5, 0, 0], [0, 0, 5], [6, 0, 0], [0, 0, 6],
        ])
        np.testing.assert_array_equal(expanded["prim_to_ao"], np.diag([2.0] * 21 + [3.0] * 28))

    def test_mp2_orbital_mapping_handles_legacy_and_explicit_order(self) -> None:
        energies = np.array([-1.0, -1.0, 1.0])
        occupations = np.array([1.0, 1.0, 0.0])
        legacy, _, _, _ = mp2_c1_column_to_native_map(
            None, energies, None, occupations, single_irrep_order=True,
        )
        np.testing.assert_array_equal(legacy, [0, 1, 2])
        with self.assertRaisesRegex(ValueError, "unique exact"):
            mp2_c1_column_to_native_map(energies, energies, occupations, occupations)
        explicit, _, _, _ = mp2_c1_column_to_native_map(
            energies, energies, occupations, occupations, np.array([2, 1, 3]),
        )
        np.testing.assert_array_equal(explicit, [1, 0, 2])

    def test_mp2_paired_output_checks_energy_components_without_changing_checkpoint(self) -> None:
        paired = {"mp2_scf_component": -1.0, "mp2_correlation_component": -0.25,
                  "mp2_total_component": -1.25}
        checked = verify_mp2_energy_components(-1.25, -0.25, -1.0 - 9e-8, paired)
        self.assertEqual(checked["paired_output_component_residual_hartree"], 0.0)
        self.assertAlmostEqual(checked["energy_component_residual_hartree"], 9e-8)
        with self.assertRaisesRegex(ValueError, "matching DIRAC MP2-results"):
            verify_mp2_energy_components(-1.25, -0.25, -1.0 - 9e-8)

    def test_01_lih_4cdhf_fortran_and_python_visual_agreement(self) -> None:
        mol = """INTGRL
LiH R=3.015 Bohr
C1 test
C   2    0
        3.    1
Li      0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        1.    1
H       0.0000000000000000   0.0000000000000000   3.0150000000000000
LARGE BASIS STO-3G
FINISH
"""
        inp = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
 1
*READIN
.UNCONTRACT
**HAMILTONIAN
.LVCORR
.OPERATOR
 ZDIPLEN
 COMFACTOR
 +0.005
**WAVE FUNCTION
.SCF
*SCF
.CLOSED SHELL
 4
.EVCCNV
 1.0D-10 1.0D-9
**PROPERTIES
.DIPOLE
.POLARIZABILITY
.WFX
*EXCITATION
.EXCITA
 1 3
.THRESH
 1.0D-8
*LINEAR RESPONSE
.THRESH
 1.0D-8
.B FREQ
 2
 0.00
 0.05
**VISUAL
.GRIDS
1
id=1 input=list
.LIST
5
0.0, 0.0, 0.08
0.0, 0.0, 1.50
0.0, 0.0, 2.95
0.25, -0.15, 0.45
0.35, 0.25, 2.10
.GRIDFUNCTIONS
1
name=ed id_grid=1 purpose=visualization outpri=yes export=hdf5 file_out=ed.h5
*END OF
"""
        wdir = self._run_pam("lih_4c", mol, inp, get_spec="ed.h5=ed.h5 DIRAC.wfx=fortran.wfx")
        py_wfx = wdir / "job_mol.wfx"
        ft_wfx = wdir / "fortran.wfx"
        self.assertTrue(ft_wfx.is_file())
        with h5py.File(wdir / "fortran.aim.h5") as data:
            system = data["system"]
            self.assertEqual(system["model"][()].decode(), "4C-DHF")
            self.assertEqual(system["is_four_component"][()], 1)
            self.assertFalse("pair_density_unavailable" in system and system["pair_density_unavailable"][()])

        txt = py_wfx.read_text(encoding="utf-8")
        self._assert_required_tags(txt, require_small=True, require_si=True)
        self.assertIn("5.000000000000000E-03", txt)
        self.assertIn("<Relativistic Excitations>", txt)
        self.assertIn("<Dynamic Polarizability Tensors>", txt)

        with h5py.File(wdir / "ed.h5", "r") as vf:
            pts = np.column_stack([
                vf["result/grid/points/coor_1"][:],
                vf["result/grid/points/coor_2"][:],
                vf["result/grid/points/coor_3"][:],
            ])
            ed_ref = vf["result/grid_function/ed/visualization/values/t0_icomp_1"][:]

        for wpath in (py_wfx, ft_wfx):
            parsed = parse_expanded_wfx_relativistic(str(wpath))
            self.assertGreater(parsed["n_prim_s"], 0)
            fields = evaluate_wfx_relativistic_fields(parsed, pts)
            self.assertLess(np.max(np.abs(fields["psi_dag_psi"] - ed_ref)), 1e-12)
            self.assertLess(np.max(np.abs(fields["rho_core_no"] - fields["rho_large"])), 1e-12)
            self.assertTrue(np.all(fields["psi_dag_psi"] > fields["psi_bar_psi"]))

    def test_helium_kohn_sham_functional_and_pair_availability(self) -> None:
        inputs = REPO_ROOT / "test" / "dft_betasigma"
        mol = (inputs / "he.mol").read_text()
        for functional in ("LDA", "BLYP"):
            with self.subTest(functional=functional):
                inp = (inputs / (functional.lower() + "_sigma.inp")).read_text()
                inp = inp.replace("**PROPERTIES\n", "**PROPERTIES\n.WFX\n")
                work = self._run_pam(functional, mol, inp, "DIRAC.wfx=fortran.wfx")
                for stem in ("fortran", "job_mol"):
                    wfx = (work / (stem + ".wfx")).read_text()
                    self.assertRegex(wfx, r"<Model>\s*4C-DKS-" + functional + r"\s*</Model>")
                    self.assertIn("<AIM Pair Density Unavailable>", wfx)
                    with h5py.File(work / (stem + ".aim.h5")) as data:
                        system = data["system"]
                        self.assertEqual(system["model"][()].decode(), "4C-DKS-" + functional)
                        self.assertEqual(system["xc_functional"][()].decode(), functional)
                        self.assertEqual(system["pair_density_unavailable"][()], 1)
                        self.assertEqual(system["c_au"][()], 10.0)

    def test_be_krmc_active_density_rotation_preserves_irrep_blocks(self) -> None:
        source = REPO_ROOT / "test" / "mcscf_energy"
        mol = (source / "Be.gascip.mol").read_text(encoding="utf-8")
        inp = (source / "Be.gascip.bss+mfsso.krmc.inp").read_text(encoding="utf-8")
        title_line = "Testing KRMC for Be in Pierloot basis\n"
        self.assertIn(title_line, inp)
        inp = inp.replace(title_line, title_line + ".PROPERTIES\n", 1)
        self.assertIn("*END OF", inp)
        inp = inp.replace("*END OF", "**PROPERTIES\n.WFX\n*END OF", 1)

        work = self._run_pam(
            "be_krmc_active_density_irrep_blocks",
            mol,
            inp,
            get_spec="DIRAC.wfx=fortran.wfx",
        )
        native_wfx = (work / "fortran.wfx").read_text(encoding="utf-8")
        electron_match = re.search(r"<Number of Electrons>\s*([+\-0-9.Ee]+)", native_wfx)
        self.assertIsNotNone(electron_match)
        self.assertAlmostEqual(float(electron_match.group(1)), 4.0, places=8)

        invariants = re.search(
            r"<Relativistic Density Invariants Summary>\s*(.*?)\s*</Relativistic Density Invariants Summary>",
            native_wfx,
            re.DOTALL,
        )
        self.assertIsNotNone(invariants, "Native Be KR-MCSCF WFX is missing density invariants")
        values = {
            name: float(value)
            for name, value in re.findall(
                r"^\s*(Integrated_PsiDag_Psi|Max_Spinor_Orthonormality_Error)\s+([+\-0-9.Ee]+)\s*$",
                invariants.group(1),
                re.MULTILINE,
            )
        }
        self.assertIn("Integrated_PsiDag_Psi", values)
        self.assertIn("Max_Spinor_Orthonormality_Error", values)
        self.assertAlmostEqual(values["Integrated_PsiDag_Psi"], 4.0, places=6)
        self.assertLess(values["Max_Spinor_Orthonormality_Error"], 1.0e-6)

    def test_02_lih_x2c_and_levy_leblond(self) -> None:
        mol = """INTGRL
LiH R=3.015 Bohr
C1 test
C   2    0
        3.    1
Li      0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        1.    1
H       0.0000000000000000   0.0000000000000000   3.0150000000000000
LARGE BASIS STO-3G
FINISH
"""
        inp_ll = """**DIRAC
.WAVE FUNCTION
**INTEGRALS
.NUCMOD
 1
**HAMILTONIAN
.LEVY-LEBLOND
**WAVE FUNCTION
.SCF
*SCF
.CLOSED SHELL
 4
.EVCCNV
 1.0D-10 1.0D-9
*END OF
"""
        wdir_ll = self._run_pam("lih_ll", mol, inp_ll)
        p_ll = parse_expanded_wfx_relativistic(str(wdir_ll / "job_mol.wfx"))
        self.assertEqual(p_ll["n_prim_s"], 0)
        self.assertEqual(p_ll["hamiltonian"], "LEVY-LEBLOND")
        with h5py.File(wdir_ll / "job_mol.aim.h5") as data:
            self.assertEqual(data["system/is_four_component"][()], 0)
            self.assertEqual(data["system/is_spin_free"][()], 1)

        inp_x2c = """**DIRAC
.WAVE FUNCTION
**INTEGRALS
.NUCMOD
 1
*READIN
.UNCONTRACT
**HAMILTONIAN
.X2C
**WAVE FUNCTION
.SCF
*SCF
.CLOSED SHELL
 4
.EVCCNV
 1.0D-10 1.0D-9
**VISUAL
.GRIDS
1
id=1 input=list
.LIST
3
0.0, 0.0, 0.12
0.1, -0.1, 1.40
0.0, 0.2, 2.85
.GRIDFUNCTIONS
1
name=ed id_grid=1 purpose=visualization outpri=yes export=hdf5 file_out=ed_x2c.h5
*END OF
"""
        wdir_x2c = self._run_pam("lih_x2c", mol, inp_x2c, get_spec="ed_x2c.h5=ed_x2c.h5")
        p_x2c = parse_expanded_wfx_relativistic(str(wdir_x2c / "job_mol.wfx"))
        self.assertEqual(p_x2c["n_prim_s"], 0)
        self.assertIn(p_x2c["hamiltonian"], ("X2C", "2C-X2C"))
        with h5py.File(wdir_x2c / "job_mol.aim.h5") as data:
            self.assertEqual(data["system/is_four_component"][()], 0)
            self.assertEqual(data["system/is_spinor"][()], 1)
        with h5py.File(wdir_x2c / "ed_x2c.h5", "r") as vf:
            pts = np.column_stack([
                vf["result/grid/points/coor_1"][:],
                vf["result/grid/points/coor_2"][:],
                vf["result/grid/points/coor_3"][:],
            ])
            ed_ref = vf["result/grid_function/ed/visualization/values/t0_icomp_1"][:]
        f_x2c = evaluate_wfx_relativistic_fields(p_x2c, pts)
        self.assertLess(np.max(np.abs(f_x2c["psi_dag_psi"] - ed_ref)), 1e-12)

    def test_03_h2o_c2v_symmetry_and_nmr_shielding_and_krmcscf(self) -> None:
        mol_h2o = """INTGRL
H2O C2v
Exact Bohr coordinates
C   2    2  X  Y
        8.    1
O       0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        1.    1
H       0.0000000000000000   1.4304280000000000   1.1071570000000000
LARGE BASIS STO-3G
FINISH
"""
        inp_h2o_scf = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
 1
**HAMILTONIAN
.LVCORR
**WAVE FUNCTION
.SCF
*SCF
.CLOSED SHELL
 10
.EVCCNV
 1.0D-9 1.0D-8
**PROPERTIES
.SHIELDING
.WFX
*NMR
.LONDON
**VISUAL
.GRIDS
1
id=1 input=list
.LIST
4
0.0, 0.0, 0.10
0.0, 0.72, 0.55
0.0, -0.72, 0.55
0.20, 1.30, 1.05
.GRIDFUNCTIONS
1
name=ed id_grid=1 purpose=visualization outpri=yes export=hdf5 file_out=ed_h2o.h5
*END OF
"""
        wdir_scf = self._run_pam("h2o_c2v_scf", mol_h2o, inp_h2o_scf, get_spec="ed_h2o.h5=ed_h2o.h5")
        wfx_scf = wdir_scf / "job_mol.wfx"
        txt_scf = wfx_scf.read_text(encoding="utf-8")
        self._assert_required_tags(txt_scf, require_small=True)
        self.assertIn("<NMR Shielding Tensors PPM>", txt_scf)

        parsed_scf = parse_expanded_wfx_relativistic(str(wfx_scf))
        self.assertEqual(len(parsed_scf["nuc_coords"]), 3)
        with h5py.File(wdir_scf / "ed_h2o.h5", "r") as vf:
            pts = np.column_stack([
                vf["result/grid/points/coor_1"][:],
                vf["result/grid/points/coor_2"][:],
                vf["result/grid/points/coor_3"][:],
            ])
            ed_ref = vf["result/grid_function/ed/visualization/values/t0_icomp_1"][:]
        fields_scf = evaluate_wfx_relativistic_fields(parsed_scf, pts)
        self.assertLess(np.max(np.abs(fields_scf["psi_dag_psi"] - ed_ref)), 1e-12)
        self.assertLess(abs(fields_scf["psi_dag_psi"][1] - fields_scf["psi_dag_psi"][2]), 1e-13)

        # Also test 4c-KRMCSCF natural spinor export
        inp_h2o_krmc = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
 1
**HAMILTONIAN
.LVCORR
**WAVE FUNCTION
.SCF
.KRMCSCF
*SCF
.CLOSED SHELL
 10
.EVCCNV
 1.0D-9 1.0D-8
*KRMCSCF
.CI PROGRAM
GASCIP
.INACTIVE
 3
.GAS SHELLS
 1
 4 4 / 3
.SYMMETRY
 1
.THRESH
 1.0D-7
*OPTIMI
.ANALYZ
**PROPERTIES
.WFX
*END OF
"""
        wdir_mc = self._run_pam("h2o_c2v_krmc", mol_h2o, inp_h2o_krmc)
        wfx_mc = wdir_mc / "job_mol.wfx"
        txt_mc = wfx_mc.read_text(encoding="utf-8")
        self.assertIn("4C-KRMCSCF", txt_mc)
        parsed_mc = parse_expanded_wfx_relativistic(str(wfx_mc))
        frac = [occ for occ in parsed_mc["kp_occs"] if 1e-5 < occ < 2.0 - 1e-5]
        self.assertGreater(len(frac), 0, "Expected fractional natural spinor occupations in 4C-KRMCSCF")

    def test_04_dc_nmr_london_gauge_origin(self) -> None:
        mol_hf = """INTGRL
HF NMR London + Gauge Origin C1
STO-3G
C   2    0
        1.    1
H       0.0000000000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
        9.    1
F       1.7328795000000000   0.0000000000000000   0.0000000000000000
LARGE BASIS STO-3G
FINISH
"""
        inp_nmr = """**DIRAC
.WAVE FUNCTION
.PROPERTIES
**INTEGRALS
.NUCMOD
 2
*READIN
.UNCONTRACT
**HAMILTONIAN
.GAUGEO
 10.3  -4.5  9.1
**WAVE FUNCTION
.SCF
*SCF
.CLOSED SHELL
 10
.EVCCNV
 1.0D-9  1.0D-8
**PROPERTIES
.SHIELDING
.WFX
*NMR
.LONDON
*LINEAR RESPONSE
.THRESH
 1.0D-8
**VISUAL
.GRIDS
 1
id=1 input=list
.LIST
 3
 0.15, 0.0, 0.0
 0.85, 0.05, -0.05
 1.65, -0.04, 0.04
.GRIDFUNCTIONS
 1
name=ed id_grid=1 purpose=visualization outpri=yes export=hdf5 file_out=ed.h5
*END OF
"""
        wdir = self._run_pam("hf_dc_nmr", mol_hf, inp_nmr, get_spec="ed.h5=ed.h5 DIRAC.wfx=fortran.wfx")
        py_wfx = wdir / "job_mol.wfx"
        ft_wfx = wdir / "fortran.wfx"
        self.assertTrue(ft_wfx.is_file())

        py_txt = py_wfx.read_text(encoding="utf-8")
        self._assert_required_tags(py_txt, require_small=True, require_si=False)
        self.assertIn("<NMR Shielding Tensors PPM>", py_txt)

        for label, path in (("python", py_wfx), ("fortran", ft_wfx)):
            txt = path.read_text(encoding="utf-8")
            self.assertIn("<Magnetic Gauge Metadata>", txt, msg=label)
            self.assertIn("LONDON_GIAO 1", txt, msg=label)
            mg_lines = [ln.strip() for ln in txt.splitlines() if ln.strip().startswith("GAGORG ")]
            self.assertEqual(len(mg_lines), 1, msg=f"{label}: expected GAGORG metadata line")
            parts = mg_lines[0].split()
            self.assertEqual(int(parts[1]), 1, msg=label)
            self.assertAlmostEqual(float(parts[2]), 10.3, places=10, msg=label)
            self.assertAlmostEqual(float(parts[3]), -4.5, places=10, msg=label)
            self.assertAlmostEqual(float(parts[4]), 9.1, places=10, msg=label)

        with h5py.File(wdir / "ed.h5", "r") as vf:
            pts = np.column_stack([
                vf["result/grid/points/coor_1"][:],
                vf["result/grid/points/coor_2"][:],
                vf["result/grid/points/coor_3"][:],
            ])
            ed_ref = vf["result/grid_function/ed/visualization/values/t0_icomp_1"][:]

        for wpath in (py_wfx, ft_wfx):
            parsed = parse_expanded_wfx_relativistic(str(wpath))
            fields = evaluate_wfx_relativistic_fields(parsed, pts)
            self.assertLess(np.max(np.abs(fields["psi_dag_psi"] - ed_ref)), 1e-12)

    def test_05_aimh5_cli_multi_molecule_and_wfx_roundtrip(self) -> None:
        wfx_in = self.tmpdir / "lih_4c" / "job_mol.wfx"
        if not wfx_in.is_file():
            self.skipTest("Run test_01_lih_4cdhf_fortran_and_python_visual_agreement first or run full suite")
        converter = REPO_ROOT / "utils" / "dirac_to_expanded_wfx.py"
        multi_h5 = self.tmpdir / "multi_proj.h5"
        rt_wfx = self.tmpdir / "multi_rt.wfx"
        subprocess.run(
            [sys.executable, str(converter), "--to-aimh5", str(wfx_in), "--aimh5", str(multi_h5),
             "--molecule", "lih_4c_mol", "--quiet"],
            check=True,
        )
        verify_aimh5_against_wfx(wfx_in, multi_h5, mol_id="lih_4c_mol")
        subprocess.run(
            [sys.executable, str(converter), "--to-wfx", str(multi_h5), "--molecule", "lih_4c_mol",
             "--wfx", str(rt_wfx), "--quiet"],
            check=True,
        )
        verify_aimh5_against_wfx(rt_wfx, multi_h5, mol_id="lih_4c_mol")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pam", default=None, help="Path to DIRAC pam script")
    args, unittest_args = parser.parse_known_args()
    if args.pam:
        os.environ["DIRAC_PAM"] = str(Path(args.pam).resolve())
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(TestDiracExpandedWFX)
    runner = unittest.TextTestRunner(verbosity=2)
    result = runner.run(suite)
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    sys.exit(main())

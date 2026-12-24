#!/usr/bin/env python3
"""
DIRAC -> Unified Backward-Compatible Expanded .wfx Converter (PGA-WFX-2.0)

Converts DIRAC HDF5 checkpoint files (CHECKPOINT.h5 / *.h5) + DIRAC output
(*.out) + optional PGA_WFX_META.txt into a 100% compliant PGA-WFX-2.0 Expanded
.wfx file covering:
  - Standard AIMAll / Multiwfn / critic2 core tags with exact real orthonormal
    Large-component / X2C scalar natural orbitals on unnormalized Cartesian
    primitives (types 1..35, S..G);
  - <PGA Extended WFX Version> (PGA-WFX-2.0  DIRAC), <Extended MO Count>,
    <Extended MO Primitive Coefficients>, <External Electromagnetic Fields>,
    <State Ensemble Metadata>, <State Specific 1-RDMs>, and
    <State Interaction Matrix Elements>;
  - <Relativistic 4c and X2C Spinor Blocks>:
      * <Relativistic Hamiltonian> (4C-DC | 4C-DCG | X2C | LEVY-LEBLOND | ZORA | SF-DYALL + c_au)
      * <Small Component Primitive Count> + Small-component RKB primitives (when 4c)
      * <Kramers Pair Spinor Count> + <Kramers Spinor Quaternion Coefficients>
        storing (q0, q1, q2, q3) on unnormalized Cartesian primitives
      * <Relativistic Density Invariants Summary> (psi^+ psi vs bar(psi) psi)
      * <Relativistic Response Properties> (PAMPRPRSP excitations, oscillator
        strengths, transition dipoles, static/dynamic polarizability tensors
        alpha(omega), relativistic NMR shielding tensors sigma, and E_PV).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import h5py
import numpy as np

from periodic_table import element_symbols


# ---------------------------------------------------------------------------
# Standard WFX primitive types through the AIM density engine's I-shell limit.
# ---------------------------------------------------------------------------
WFX_MAX_ANGULAR_MOMENTUM = 6
WFX_TYPE_TO_LMN: Dict[int, Tuple[int, int, int]] = {
    1: (0, 0, 0),
    # P
    2: (1, 0, 0), 3: (0, 1, 0), 4: (0, 0, 1),
    # D
    5: (2, 0, 0), 6: (0, 2, 0), 7: (0, 0, 2),
    8: (1, 1, 0), 9: (1, 0, 1), 10: (0, 1, 1),
    # F
    11: (3, 0, 0), 12: (0, 3, 0), 13: (0, 0, 3),
    14: (2, 1, 0), 15: (2, 0, 1), 16: (0, 2, 1),
    17: (1, 2, 0), 18: (1, 0, 2), 19: (0, 1, 2),
    20: (1, 1, 1),
    # G
    21: (4, 0, 0), 22: (0, 4, 0), 23: (0, 0, 4),
    24: (3, 1, 0), 25: (3, 0, 1), 26: (1, 3, 0),
    27: (0, 3, 1), 28: (1, 0, 3), 29: (0, 1, 3),
    30: (2, 2, 0), 31: (2, 0, 2), 32: (0, 2, 2),
    33: (2, 1, 1), 34: (1, 2, 1), 35: (1, 1, 2),
}

# Keith's H-shell and higher ordering uses ascending x and then ascending y.
WFX_TYPE_TO_LMN.update(enumerate((
    (lx, ly, degree - lx - ly)
    for degree in range(5, WFX_MAX_ANGULAR_MOMENTUM + 1)
    for lx in range(degree + 1)
    for ly in range(degree - lx + 1)
), start=36))

LMN_TO_WFX_TYPE: Dict[Tuple[int, int, int], int] = {
    lmn: idx for idx, lmn in WFX_TYPE_TO_LMN.items()
}

ATOMIC_SYMBOLS = {z: symbol.strip() for z, symbol in enumerate(element_symbols) if z}
ATOMIC_NUMBERS = {symbol.casefold(): z for z, symbol in ATOMIC_SYMBOLS.items()}



def _h5_string(dset) -> str:
    """Scalar HDF5 string dataset of a DIRAC checkpoint (blank-padded) as a stripped str."""
    v = dset[()]
    if isinstance(v, np.ndarray):
        v = v.reshape(-1)[0] if v.size else b""
    if isinstance(v, (bytes, np.bytes_)):
        v = v.decode("utf-8", errors="replace")
    return str(v).strip()

def hermit_cartesian_lmn_order(l_val: int) -> List[Tuple[int, int, int]]:
    """Canonical HERMIT / DIRAC Cartesian AO ordering for shell angular momentum L."""
    out: List[Tuple[int, int, int]] = []
    for lx in range(l_val, -1, -1):
        for ly in range(l_val - lx, -1, -1):
            lz = l_val - lx - ly
            out.append((lx, ly, lz))
    return out


def double_fact_odd(n_odd: int) -> float:
    """Computes n_odd!! for odd integer (with (-1)!! = 1)."""
    if n_odd <= 0:
        return 1.0
    res = 1.0
    for k in range(n_odd, 1, -2):
        res *= float(k)
    return res


def setup_hermit_c2s_matrix(l_val: int) -> np.ndarray:
    """
    Exact Cartesian-to-Spherical transformation matrix tmat of shape (n_cart, 2*l+1)
    matching DIRAC's src/xcint/interface_ao.F90 setup_c2s_mat().
    """
    nc = (l_val + 1) * (l_val + 2) // 2
    if l_val <= 1:
        return np.eye(nc, dtype=np.float64)
    ns = 2 * l_val + 1
    legendre = np.zeros(l_val + 1, dtype=np.float64)
    for k in range(l_val // 2 + 1):
        legendre[l_val - 2 * k] = (
            ((-1.0) ** k) / (2.0 ** l_val)
            * math.comb(l_val, k)
            * math.comb(2 * (l_val - k), l_val)
        )
    cossin = np.zeros((l_val + 1, l_val + 1), dtype=np.float64)
    for m in range(l_val + 1):
        cossin[m, 0] = 1.0
        for k in range(1, m + 1):
            cossin[m, k] = cossin[m - 1, k - 1] * ((-1.0) ** (k - 1))
            if m > k:
                cossin[m, k] += cossin[m - 1, k]

    tmat = np.zeros((nc, ns), dtype=np.float64)
    for m in range(l_val + 1):
        if m == 0:
            cm = 1.0
        else:
            cm = math.sqrt(2.0 * math.factorial(l_val - m) / math.factorial(l_val + m))
        cm /= math.sqrt(double_fact_odd(2 * l_val - 1))
        for k in range((l_val - m) % 2, l_val - m + 1, 2):
            if m > 0:
                legendre[k] = float(k + 1) * legendre[k + 1]
            cmk = cm * legendre[k]
            half_lkm = (l_val - k - m) // 2
            for i in range(half_lkm + 1):
                cmki = cmk * math.comb(half_lkm, i)
                for j in range(i + 1):
                    cmkij = cmki * math.comb(i, j)
                    for n in range(m + 1):
                        ix = l_val - 2 * j - m + n
                        ix_1based = ix * (ix + 1) // 2 + l_val + 1 - m - 2 * i
                        if n % 2 == 1:
                            ilm_1based = 1 + l_val - m
                        else:
                            ilm_1based = 1 + l_val + m
                        tmat[ix_1based - 1, ilm_1based - 1] += cmkij * cossin[m, n]
    return tmat


def overlap_1d_unnormalized(
    la: int, lb: int, xa: float, xb: float, alpha: float, beta: float
) -> float:
    """Exact 1D overlap integral of unnormalized monomial Gaussians."""
    p = alpha + beta
    mu = (alpha * beta) / p
    px = (alpha * xa + beta * xb) / p
    dpa = px - xa
    dpb = px - xb
    ssum = 0.0
    for i in range(la + 1):
        ca = math.comb(la, i) * (dpa ** (la - i) if la > i else 1.0)
        for j in range(lb + 1):
            s = i + j
            if s % 2 == 0:
                cb = math.comb(lb, j) * (dpb ** (lb - j) if lb > j else 1.0)
                ssum += ca * cb * double_fact_odd(s - 1) / ((2.0 * p) ** (s // 2))
    return math.sqrt(math.pi / p) * math.exp(-mu * (xa - xb) ** 2) * ssum


def compute_raw_primitive_overlap(
    coords: np.ndarray, lmn: np.ndarray, exponents: np.ndarray
) -> np.ndarray:
    """Computes exact analytical overlap matrix S_prim (N_prim x N_prim)."""
    n_prim = len(exponents)
    smat = np.zeros((n_prim, n_prim), dtype=np.float64)
    for j in range(n_prim):
        xj, yj, zj = coords[j]
        lxj, lyj, lzj = int(lmn[j, 0]), int(lmn[j, 1]), int(lmn[j, 2])
        aj = float(exponents[j])
        for i in range(j + 1):
            xi, yi, zi = coords[i]
            lxi, lyi, lzi = int(lmn[i, 0]), int(lmn[i, 1]), int(lmn[i, 2])
            ai = float(exponents[i])
            val = (
                overlap_1d_unnormalized(lxi, lxj, xi, xj, ai, aj)
                * overlap_1d_unnormalized(lyi, lyj, yi, yj, ai, aj)
                * overlap_1d_unnormalized(lzi, lzj, zi, zj, ai, aj)
            )
            smat[i, j] = val
            smat[j, i] = val
    return smat


# ---------------------------------------------------------------------------
# Metadata & DIRAC.OUT Parser (Energies, Fields, Excitations, Alpha(w), NMR, PV)
# ---------------------------------------------------------------------------
def parse_pga_meta(meta_path: Optional[str]) -> Dict[str, Any]:
    meta: Dict[str, Any] = {}
    if not meta_path or not os.path.isfile(meta_path):
        return meta
    atoms = []
    with open(meta_path, "r", encoding="utf-8", errors="replace") as f:
        for raw in f:
            parts = raw.strip().split()
            if not parts:
                continue
            key = parts[0]
            if key in ("MODEL", "XC_FUNCTIONAL") and len(parts) >= 2:
                meta[key] = raw.strip().split(maxsplit=1)[1]
            elif key in ("HAMILTONIAN", "AIM_DENSITY", "QTAIM_DENSITY") and len(parts) >= 2:
                meta[key] = parts[1]
            elif key in ("C_AU", "XTANG", "TOTERG", "POTNUC") and len(parts) >= 2:
                meta[key] = float(parts[1].replace("D", "E"))
            elif key in ("MC", "NZC1", "DOCART", "NOSMLV", "KRMCSCF_NATORB", "NOPEN", "NUCDEP",
                         "GAGORG_SET", "LONDON", "XLR_NFREQ", "XLR_IMFREQ", "SCF_CONVERGED") and len(parts) >= 2:
                meta[key] = int(parts[1])
            elif key == "PGROUP" and len(parts) >= 2:
                meta["PGROUP"] = parts[1]
            elif key in ("BOSON_REPS", "FERMION_REPS") and len(parts) >= 2:
                meta[key] = parts[1:]
            elif key == "XLR_DMPFRLR" and len(parts) >= 2:
                meta[key] = float(parts[1].replace("D", "E"))
            elif key == "XLR_FREQ" and len(parts) >= 3:
                meta.setdefault("XLR_FREQS", []).append(float(parts[2].replace("D", "E")))
            elif key in ("EFIELD", "BFIELD", "VECPOT", "GAGORG") and len(parts) >= 4:
                meta[key] = [float(x.replace("D", "E")) for x in parts[1:4]]
            elif key == "ATOM" and len(parts) >= 7:
                atoms.append({
                    "index": int(parts[1]),
                    "name": parts[2],
                    "charge": float(parts[3].replace("D", "E")),
                    "xyz_bohr": [float(x.replace("D", "E")) for x in parts[4:7]],
                })
    if atoms:
        meta["ATOMS"] = atoms
    return meta


def parse_dirac_output(out_path: Optional[str]) -> Dict[str, Any]:
    info: Dict[str, Any] = {
        "energies": {},
        "dipole_au": None,
        "excitations": [],
        "polarizabilities": [],
        "nmr_shieldings": [],
        "epv_au": None,
        "efield": [0.0, 0.0, 0.0],
        "bfield": [0.0, 0.0, 0.0],
        "coords_bohr": [],
    }
    if not out_path or not os.path.isfile(out_path):
        return info

    with open(out_path, "r", encoding="utf-8", errors="replace") as f:
        text = f.read()
    lines = text.splitlines()
    n_lines = len(lines)

    # 1. Speed of light & xtang
    m_c = re.search(r"The speed of light\s*:\s*([0-9.+\-EeDd]+)", text)
    if m_c:
        info["c_au"] = float(m_c.group(1).replace("D", "E"))
    m_cs = re.search(r"The speed of light scaled by\s+[0-9.+\-EeDd]+\s+to\s*:\s*([0-9.+\-EeDd]+)", text)
    if m_cs:
        info["c_au"] = float(m_cs.group(1).replace("D", "E"))
    m_xt = re.search(r"1 bohr\s*=\s*([0-9.+\-EeDd]+)\s*A", text)
    if m_xt:
        info["xtang"] = float(m_xt.group(1).replace("D", "E"))

    # 2. Energies (SCF, MP2, MCSCF, KR-CI, CCSD)
    for m in re.finditer(r"Total energy\s*:\s*([+\-]?[0-9]+\.[0-9]+(?:[EeDd][+\-]?[0-9]+)?)", text):
        info["energies"]["scf"] = float(m.group(1).replace("D", "E"))
    for m in re.finditer(r"Total MP2 energy\s*:\s*([+\-]?[0-9]+\.[0-9]+)", text):
        info["energies"]["mp2"] = float(m.group(1))
    mp2_component_pattern = re.compile(
        r"MP2 results\s+SCF energy\s*:\s*([+\-]?[0-9]+\.[0-9]+)"
        r"\s+MP2 correlation energy\s*:\s*([+\-]?[0-9]+\.[0-9]+)"
        r"\s+Total MP2 energy\s*:\s*([+\-]?[0-9]+\.[0-9]+)",
        re.MULTILINE,
    )
    mp2_components = list(mp2_component_pattern.finditer(text))
    if mp2_components:
        component = mp2_components[-1]
        info["energies"]["mp2_scf_component"] = float(component.group(1))
        info["energies"]["mp2_correlation_component"] = float(component.group(2))
        info["energies"]["mp2_total_component"] = float(component.group(3))
    for m in re.finditer(r"(?:Total|Final)\s+(?:KR-)?MCSCF energy\s*:\s*([+\-]?[0-9]+\.[0-9]+)", text):
        info["energies"]["krmcscf"] = float(m.group(1))
    for m in re.finditer(r"Total CCSD energy\s*:\s*([+\-]?[0-9]+\.[0-9]+)", text):
        info["energies"]["ccsd"] = float(m.group(1))
    for m in re.finditer(r"Nuclear repulsion energy\s*:\s*([+\-]?[0-9]+\.[0-9]+)", text):
        info["energies"]["vnn"] = float(m.group(1))
    krci_roots = []
    for m in re.finditer(r"Eigenvalue no\.\s*(\d+)\s+is\s+([+\-]?[0-9]+\.[0-9]+)", text):
        krci_roots.append((int(m.group(1)), float(m.group(2))))
    if krci_roots:
        info["krci_roots"] = krci_roots

    # 3. Cartesian Coordinates (bohr) printed by HERMIT
    for i, ln in enumerate(lines):
        if "Cartesian Coordinates (bohr)" in ln:
            coords_tmp: List[float] = []
            for k in range(i + 1, min(n_lines, i + 120)):
                if "Cartesian coordinates in XYZ" in lines[k] or "Interatomic" in lines[k]:
                    break
                mc = re.match(
                    r"^\s*\d+\s+(?:([A-Za-z0-9]+)\s+)?([xyz])\s+([+\-]?[0-9]+\.[0-9]+)",
                    lines[k],
                )
                if mc:
                    coords_tmp.append(float(mc.group(3)))
            if len(coords_tmp) >= 3 and len(coords_tmp) % 3 == 0:
                info["coords_bohr"] = [
                    coords_tmp[3 * a : 3 * a + 3] for a in range(len(coords_tmp) // 3)
                ]
            break

    # Optimized geometry, in the same atom order as the checkpoint molecule.
    for i, line in enumerate(lines):
        if line.strip() != "Final geometry (bohr)":
            continue
        final_coords = []
        final_names = []
        for row in lines[i + 1:]:
            fields = row.split()
            if not final_coords and (not fields or row.strip().startswith("---")):
                continue
            if len(fields) == 5 and fields[1].isdigit():
                del fields[1]
            if len(fields) != 4:
                break
            try:
                xyz = [float(value.replace("D", "E")) for value in fields[1:]]
            except ValueError:
                break
            final_names.append(fields[0])
            final_coords.append(xyz)
        if final_coords:
            info["final_coords_bohr"] = final_coords
            info["final_atom_names"] = final_names

    # 4. Dipole moment (a.u.); also by property wave function ("Properties for KRMC wave function", ...)
    info["dipole_au_by_wf"] = {}
    cur_prp_wf = None
    for i, ln in enumerate(lines):
        m_wf = re.search(r"Properties for (\S+) wave function", ln)
        if m_wf:
            cur_prp_wf = m_wf.group(1)
        if "* Dipole moment:" in ln:
            dip: Dict[str, List[float]] = {"elec": [0.0, 0.0, 0.0], "nuc": [0.0, 0.0, 0.0], "tot": [0.0, 0.0, 0.0]}
            found_au = False
            for k in range(i + 1, min(n_lines, i + 25)):
                md = re.match(
                    r"^\s*([xyz])\s+([+\-]?[0-9]+\.[0-9]+)\s+a\.u\.\s+([+\-]?[0-9]+\.[0-9]+)\s+a\.u\.\s+([+\-]?[0-9]+\.[0-9]+)\s+a\.u\.",
                    lines[k],
                )
                if md:
                    ax = {"x": 0, "y": 1, "z": 2}[md.group(1)]
                    dip["elec"][ax] = float(md.group(2))
                    dip["nuc"][ax] = float(md.group(3))
                    dip["tot"][ax] = float(md.group(4))
                    found_au = True
            if found_au:
                info["dipole_au"] = dip
                info["dipole_au_by_wf"][cur_prp_wf] = dip

    # 5. PAMPRPRSP Linear Response Excitations (*EXCITATION)
    exc_list: List[Dict[str, Any]] = []
    cur_sym = "A"
    i = 0
    while i < n_lines:
        ln = lines[i]
        msym = re.search(r"\*\*\*\s+Excitations of boson symmetry\s+\d+\s*:\s*(\S+)", ln)
        if msym:
            cur_sym = msym.group(1)
        mexc = re.match(
            r"^\s*Excitation no\.\s*(\d+)\s+excitation energy\s+([+\-]?[0-9]+\.[0-9]+(?:[EeDd][+\-]?[0-9]+)?)\s*a\.u\.",
            ln,
        )
        if mexc:
            idx_local = int(mexc.group(1))
            omega_au = float(mexc.group(2).replace("D", "E"))
            omega_ev = omega_au * 27.211386245988
            tdm = {"x": 0.0, "y": 0.0, "z": 0.0}
            k = i + 1
            while k < min(n_lines, i + 25) and not lines[k].strip().startswith("----") and not lines[k].strip().startswith("===="):
                mev = re.search(r"([+\-]?[0-9]+\.[0-9]+)\s*eV", lines[k])
                if mev:
                    omega_ev = float(mev.group(1))
                mtdm = re.match(
                    r"^\s*A\s*-\s*(\S.*?)\s{2,}\S+\s+T[+\-]\s+([+\-]?[0-9]+\.[0-9]+(?:[EeDd][+\-]?[0-9]+)?)\s*a\.u\.",
                    lines[k],
                )
                if mtdm:
                    op_name = mtdm.group(1).strip().upper()
                    val = float(mtdm.group(2).replace("D", "E"))
                    if "EPOLL01X01Y00Z00" in op_name or "XDIPLEN" in op_name or "X-DIPOLE" in op_name:
                        tdm["x"] = val
                    elif "EPOLL01X00Y01Z00" in op_name or "YDIPLEN" in op_name or "Y-DIPOLE" in op_name:
                        tdm["y"] = val
                    elif "EPOLL01X00Y00Z01" in op_name or "ZDIPLEN" in op_name or "Z-DIPOLE" in op_name:
                        tdm["z"] = val
                k += 1
            mu2 = tdm["x"] ** 2 + tdm["y"] ** 2 + tdm["z"] ** 2
            f_len = (2.0 / 3.0) * omega_au * mu2
            exc_list.append({
                "sym": cur_sym,
                "sym_idx": idx_local,
                "omega_au": omega_au,
                "omega_ev": omega_ev,
                "f_length": f_len,
                "f_velocity": 0.0,
                "tdm_x": tdm["x"],
                "tdm_y": tdm["y"],
                "tdm_z": tdm["z"],
            })
            i = k
            continue
        i += 1

    # Also enrich f_length / f_velocity from Isotropic oscillator strengths summary tables if printed
    if exc_list:
        exc_list.sort(key=lambda d: d["omega_au"])
        for idx_g, ex in enumerate(exc_list, start=1):
            ex["level"] = idx_g

        for gauge_key, header_pat in [
            ("f_velocity", "Isotropic oscillator strengths (generalized velocity gauge)"),
            ("f_length", "Isotropic oscillator strengths (generalized length gauge)"),
        ]:
            pos = text.find(header_pat)
            if pos >= 0:
                sub_lines = text[pos:].splitlines()
                for sl in sub_lines[1:60]:
                    if "Sum of oscillator strengths" in sl:
                        break
                    mf = re.match(
                        r"^\s*(\d+)\s+([0-9.+\-]+)\s+(\S+)(?:\s+\S+)?\s+([0-9.+\-EeDd]+)\s+([0-9.+\-EeDd]+)",
                        sl,
                    )
                    if mf:
                        lvl = int(mf.group(1))
                        f0 = float(mf.group(5).replace("D", "E"))
                        if 1 <= lvl <= len(exc_list):
                            exc_list[lvl - 1][gauge_key] = f0
        info["excitations"] = exc_list

    # 6. Static & Dynamic Polarizabilities (.POLARIZABILITY / <<A,B>> linear response)
    pol_by_freq: Dict[float, Dict[str, float]] = {}
    # First parse full-precision <<A,B>> linear response tables (note: alpha_ab(w) = -<<mu_a; mu_b>>_w)
    axis_map = {"X-DIPOLE LENGTH": "x", "Y-DIPOLE LENGTH": "y", "Z-DIPOLE LENGTH": "z",
                "XDIPLEN": "x", "YDIPLEN": "y", "ZDIPLEN": "z"}
    i = 0
    while i < n_lines:
        if "linear response function (real):" in lines[i]:
            op_a, op_b = None, None
            for k in range(i + 1, min(n_lines, i + 8)):
                ma = re.match(r"^\s*A\s*-\s*(.+?)\s{2,}", lines[k])
                mb = re.match(r"^\s*B\s*-\s*(.+?)\s{2,}", lines[k])
                if ma:
                    op_a = axis_map.get(ma.group(1).strip().upper())
                if mb:
                    op_b = axis_map.get(mb.group(1).strip().upper())
            if op_a and op_b:
                comp = "".join(sorted([op_a, op_b])) if op_a <= op_b else op_b + op_a
                comp_key = op_a + op_b
                for k in range(i + 5, min(n_lines, i + 40)):
                    if lines[k].strip().startswith("<<") or "Electric dipole polarizability" in lines[k]:
                        break
                    mfr = re.match(
                        r"^\s*([0-9]+\.[0-9]+)\s*a\.u\.\s+([+\-]?[0-9]+\.[0-9]+(?:[EeDd][+\-]?[0-9]+)?)\s*a\.u\.",
                        lines[k],
                    )
                    if mfr:
                        w = round(float(mfr.group(1)), 10)
                        alpha_val = -float(mfr.group(2).replace("D", "E"))
                        d = pol_by_freq.setdefault(
                            w, {"xx": 0.0, "xy": 0.0, "xz": 0.0, "yy": 0.0, "yz": 0.0, "zz": 0.0}
                        )
                        if comp_key in d:
                            d[comp_key] = alpha_val
                        elif comp in d:
                            d[comp] = alpha_val
        i += 1

    # Also fallback/supplement with @ frequency summary block
    cur_w: Optional[float] = None
    for ln in lines:
        mw = re.match(r"^@\s+frequency\s+([0-9.+\-EeDd]+)\s*a\.u\.", ln)
        if mw:
            cur_w = round(float(mw.group(1).replace("D", "E")), 10)
            pol_by_freq.setdefault(
                cur_w, {"xx": 0.0, "xy": 0.0, "xz": 0.0, "yy": 0.0, "yz": 0.0, "zz": 0.0}
            )
            continue
        if cur_w is not None:
            mcmp = re.match(r"^@\s+(xx|xy|xz|yy|yz|zz)\s+([+\-]?[0-9]+\.[0-9]+)\s*a\.u\.", ln)
            if mcmp:
                ckey = mcmp.group(1)
                if abs(pol_by_freq[cur_w][ckey]) == 0.0:
                    pol_by_freq[cur_w][ckey] = float(mcmp.group(2))

    for w in sorted(pol_by_freq.keys()):
        d = pol_by_freq[w]
        iso = (d["xx"] + d["yy"] + d["zz"]) / 3.0
        aniso_sq = 0.5 * (
            (d["xx"] - d["yy"]) ** 2
            + (d["yy"] - d["zz"]) ** 2
            + (d["zz"] - d["xx"]) ** 2
            + 6.0 * (d["xy"] ** 2 + d["xz"] ** 2 + d["yz"] ** 2)
        )
        d_entry = dict(d)
        d_entry["omega_au"] = w
        d_entry["iso"] = iso
        d_entry["aniso"] = math.sqrt(max(0.0, aniso_sq))
        info["polarizabilities"].append(d_entry)

    # 7. Relativistic NMR Chemical Shieldings (.SHIELDING) — keep static (first frequency) block
    shieldings: List[Dict[str, Any]] = []
    i = 0
    while i < n_lines:
        if shieldings and (
            "Summary of chemical shieldings" in lines[i]
            or "e-p response part of shielding" in lines[i]
            or "DIRAC  - NMR SHIELDINGS" in lines[i]
        ):
            break
        msh = re.match(r"^\s*Chemical shielding for\s+(\S.*?)\s*:\s*$", lines[i])
        if msh:
            label = msh.group(1).strip().replace(" ", "_")
            sigma_iso = 0.0
            sigma_dia = 0.0
            sigma_para = 0.0
            tensor = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
            k = i + 1
            while k < min(n_lines, i + 75):
                if k > i + 3 and ("Chemical shielding for" in lines[k] or "Summary of chemical shieldings" in lines[k]):
                    break
                miso = re.search(r"Shielding constant:\s*([+\-]?[0-9]+\.[0-9]+)\s*ppm", lines[k])
                if miso:
                    sigma_iso = float(miso.group(1))
                mdia = re.search(
                    r'(?:Diamagnetic|e-p\s+"diamagnetic")\s+contribution:\s*([+\-]?[0-9]+\.[0-9]+)\s+(?:Paramagnetic|e-e\s+"paramagnetic"):\s*([+\-]?[0-9]+\.[0-9]+)',
                    lines[k],
                )
                if mdia:
                    sigma_dia = float(mdia.group(1))
                    sigma_para = float(mdia.group(2))
                if "Total shielding tensor (ppm):" in lines[k]:
                    for r in range(k + 1, min(n_lines, k + 12)):
                        mt = re.match(
                            r"^\s*\S+(?:\s+\S+)?\s+([xyz])\s+([+\-]?[0-9]+\.[0-9]+)\s+([+\-]?[0-9]+\.[0-9]+)\s+([+\-]?[0-9]+\.[0-9]+)",
                            lines[r],
                        )
                        if mt:
                            row_idx = {"x": 0, "y": 1, "z": 2}[mt.group(1)]
                            tensor[row_idx] = [float(mt.group(2)), float(mt.group(3)), float(mt.group(4))]
                k += 1
            if sigma_iso == 0.0:
                sigma_iso = (tensor[0][0] + tensor[1][1] + tensor[2][2]) / 3.0
            shieldings.append({
                "atom_index": len(shieldings) + 1,
                "label": label,
                "sigma_iso": sigma_iso,
                "sigma_dia": sigma_dia,
                "sigma_para": sigma_para,
                "tensor": tensor,
            })
            i = k
            continue
        i += 1

    # Fallback to '@ Summary of chemical shieldings' table when .PRINT < 2
    if not shieldings:
        in_sum = False
        for ln in lines:
            if "Summary of chemical shieldings" in ln:
                in_sum = True
                continue
            if in_sum:
                if "E N D   of   D I R A C" in ln or "**" in ln:
                    break
                ms = re.match(
                    r"^@([A-Za-z0-9]+(?:\s+\d+)?)\s+([+\-]?[0-9]+\.[0-9]+)\s+([+\-]?[0-9]+\.[0-9]+)\s+([+\-]?[0-9]+\.[0-9]+)",
                    ln.strip(),
                )
                if ms:
                    lbl = re.sub(r"\s+", "_", ms.group(1).strip())
                    s_iso = float(ms.group(2))
                    s_dia = float(ms.group(3))
                    s_par = float(ms.group(4))
                    shieldings.append({
                        "atom_index": len(shieldings) + 1,
                        "label": lbl,
                        "sigma_iso": s_iso,
                        "sigma_dia": s_dia,
                        "sigma_para": s_par,
                        "tensor": [[s_iso, 0.0, 0.0], [0.0, s_iso, 0.0], [0.0, 0.0, s_iso]],
                    })
    info["nmr_shieldings"] = shieldings

    # 8. Parity violation E_PV (.PVC)
    mpv = re.search(r"Total EPV\s*=\s*([+\-]?[0-9]+\.[0-9]+(?:[EeDd][+\-]?[0-9]+)?)", text)
    if mpv:
        info["epv_au"] = float(mpv.group(1).replace("D", "E"))

    # 9. Point group, irrep tables, and SCF convergence status (fallback when no PGA_WFX_META.txt)
    pg_matches = re.findall(r"^\s*Point group:\s*(\S+)", text, flags=re.MULTILINE)
    info["point_group"] = pg_matches[-1].strip() if pg_matches else None

    boson_reps: List[str] = []
    ct_idx = -1
    for idx_l, ln in enumerate(lines):
        if "* Character table" in ln:
            ct_idx = idx_l
    if ct_idx >= 0:
        for k in range(ct_idx + 1, min(n_lines, ct_idx + 32)):
            s_ln = lines[k].strip()
            if not s_ln:
                if boson_reps:
                    break
                continue
            if s_ln.startswith("|") or s_ln.startswith("-"):
                continue
            mrow = re.match(r"^\s*(\S+)\s*\|", lines[k])
            if mrow:
                boson_reps.append(mrow.group(1).strip())
            elif boson_reps:
                break
    info["boson_reps"] = boson_reps

    fermion_reps: List[str] = []
    m_f2 = re.findall(r"\*\s*Two fermion irreps:\s*(\S+)\s+(\S+)", text)
    if m_f2:
        fermion_reps = [m_f2[-1][0].strip(), m_f2[-1][1].strip()]
    else:
        m_f1 = re.findall(r"\*\s*One fermion irrep:\s*(\S+)", text)
        if m_f1:
            fermion_reps = [m_f1[-1].strip()]
    info["fermion_reps"] = fermion_reps

    scf_conv: Optional[bool] = None
    for ln in lines:
        if "* Convergence after" in ln:
            scf_conv = True
        elif "* No convergence" in ln or "Convergence not reached" in ln:
            scf_conv = False
    info["scf_converged"] = scf_conv

    return info


def _format_dirac_state_symmetry(
    is_fermion: bool,
    irrep_1based: int,
    pgroup: Optional[str],
    boson_reps: Sequence[str],
    fermion_reps: Sequence[str],
) -> str:
    grp = (pgroup or "C1").strip() or "C1"
    irr = max(1, int(irrep_1based))
    if is_fermion and len(fermion_reps) > 1:
        if 1 <= irr <= len(fermion_reps) and fermion_reps[irr - 1].strip():
            rep = fermion_reps[irr - 1].strip()
        else:
            rep = f"F{irr}"
        return f"{grp}:{rep} (DIRAC fermion irrep {irr})"
    if 1 <= irr <= len(boson_reps) and boson_reps[irr - 1].strip():
        rep = boson_reps[irr - 1].strip()
    elif irr == 1:
        rep = "A"
    else:
        rep = f"IR{irr}"
    return f"{grp}:{rep} (DIRAC irrep {irr})"


def scf_xc_functional(inp_lines: List[str]) -> Optional[str]:
    """Read the functional specification for the electronic Hamiltonian."""
    in_hamiltonian = False
    read_functional = False
    for raw in inp_lines:
        line = raw.split("!", 1)[0].split("#", 1)[0].strip()
        if not line:
            continue
        if read_functional and not line.startswith((".", "*")):
            return line
        keyword = line.upper()
        if keyword.startswith("*"):
            in_hamiltonian = keyword.startswith("**HAMIL")
        read_functional = in_hamiltonian and keyword in (".DFT", ".DFTAUT", ".DFTAUTO")
    return None


def parse_inp_lines_for_ham_and_fields(inp_lines: List[str]) -> Tuple[str, str, List[float], List[float]]:
    """Fallback parser for /input/dirac_inp stored inside CHECKPOINT.h5."""
    ham = "4C-DC"
    model = "4C-DHF"
    efield = [0.0, 0.0, 0.0]
    bfield = [0.0, 0.0, 0.0]
    clean = [ln.split("!", 1)[0].split("#", 1)[0].strip() for ln in inp_lines]
    clean = [ln for ln in clean if ln]
    joined = "\n".join(clean).upper()
    if ".LEVY-L" in joined or ".NONREL" in joined:
        ham = "LEVY-LEBLOND"
        model = "LEVY-LEBLOND-KRMCSCF" if ".KRMCSC" in joined else "LEVY-LEBLOND-RHF"
    elif ".X2C" in joined or ".BSS" in joined:
        ham = "SF-X2C" if ".SPINFR" in joined else "2C-X2C"
        model = "X2C-KRMCSCF" if ".KRMCSC" in joined else "X2C-SCF"
    elif re.search(r"(?m)^\.ECP(?:[^\S\n]*[!#].*)?$", joined):
        ham = "2C-ECP"
        model = "ECP-KRMCSCF" if ".KRMCSC" in joined else "ECP-SCF"
    elif ".ZORA" in joined:
        ham = "ZORA"
        model = "ZORA-SCF"
    elif ".SPINFR" in joined:
        ham = "SF-DYALL"
        model = "SF-4C-DHF"
    elif ".GAUNT" in joined:
        ham = "4C-DCG"
        model = "4C-DCG-KRMCSCF" if ".KRMCSC" in joined else "4C-DCG-DHF"
    else:
        ham = "4C-DC"
        model = "4C-KRMCSCF" if ".KRMCSC" in joined else "4C-DHF"

    i = 0
    while i < len(clean):
        if clean[i].upper().startswith(".OPERAT"):
            op_name = ""
            fac = 0.0
            for k in range(i + 1, min(len(clean), i + 6)):
                tok = clean[k].strip("'\"").upper()
                if tok.startswith(".") or tok.startswith("*"):
                    break
                if tok in ("XDIPLEN", "YDIPLEN", "ZDIPLEN", "XANGMOM", "YANGMOM", "ZANGMOM"):
                    op_name = tok
                elif tok.startswith("COMFAC") and k + 1 < len(clean):
                    try:
                        fac = float(clean[k + 1].replace("D", "E").replace("d", "e"))
                    except ValueError:
                        pass
            if op_name == "XDIPLEN":
                efield[0] += fac
            elif op_name == "YDIPLEN":
                efield[1] += fac
            elif op_name == "ZDIPLEN":
                efield[2] += fac
            elif op_name == "XANGMOM":
                bfield[0] += 2.0 * fac
            elif op_name == "YANGMOM":
                bfield[1] += 2.0 * fac
            elif op_name == "ZANGMOM":
                bfield[2] += 2.0 * fac
        i += 1
    return ham, model, efield, bfield


def parse_inp_lines_for_em_meta(inp_lines: List[str], c_au: float) -> Dict[str, Any]:
    """Extract fallback GAGORG, LONDON, VECPOT, and XLR frequency metadata from /input/dirac_inp."""
    clean = [ln.split("!")[0].split("#")[0].strip() for ln in inp_lines if ln.split("!")[0].split("#")[0].strip()]
    out: Dict[str, Any] = {
        "vec_pot": [0.0, 0.0, 0.0],
        "gauge_origin": [0.0, 0.0, 0.0],
        "has_gauge_origin": False,
        "london": False,
        "xlr_freqs": [],
        "xlr_imfreq": False,
        "xlr_dmpfrlr": 0.0,
    }
    in_xlr = False
    i = 0
    while i < len(clean):
        up = clean[i].upper()
        if up.startswith("**"):
            in_xlr = (up.startswith("**PROPERTIES") or up.startswith("**LINEAR"))
        elif up.startswith("*LINEAR"):
            in_xlr = True
        elif up == ".LONDON":
            out["london"] = True
        elif up.startswith(".GAGORG") or up.startswith(".GAUGEO"):
            vals = clean[i].split()[1:]
            if len(vals) < 3 and i + 1 < len(clean):
                vals = clean[i + 1].split()
            if len(vals) >= 3:
                try:
                    out["gauge_origin"] = [float(v.replace("D", "E").replace("d", "e")) for v in vals[:3]]
                    out["has_gauge_origin"] = True
                except ValueError:
                    pass
        elif up.startswith(".OPERAT"):
            op_name = ""
            fac = 0.0
            for k in range(i + 1, min(len(clean), i + 6)):
                tok = clean[k].strip("'\"").upper()
                if tok.startswith(".") or tok.startswith("*"):
                    break
                if tok in ("XALPHA", "YALPHA", "ZALPHA"):
                    op_name = tok
                elif tok.startswith("COMFAC") and k + 1 < len(clean):
                    try:
                        fac = float(clean[k + 1].replace("D", "E").replace("d", "e"))
                    except ValueError:
                        pass
            if op_name == "XALPHA":
                out["vec_pot"][0] += fac / max(c_au, 1.0)
            elif op_name == "YALPHA":
                out["vec_pot"][1] += fac / max(c_au, 1.0)
            elif op_name == "ZALPHA":
                out["vec_pot"][2] += fac / max(c_au, 1.0)
        elif in_xlr and (up.startswith(".B FREQ") or up.startswith(".FREQUE")) and i + 2 < len(clean):
            try:
                nf = int(clean[i + 1].split()[0])
                raw_fs: List[float] = []
                k = i + 2
                while k < len(clean) and len(raw_fs) < nf and not clean[k].startswith((".", "*")):
                    for tok in clean[k].split():
                        if len(raw_fs) < nf:
                            raw_fs.append(float(tok.replace("D", "E").replace("d", "e")))
                    k += 1
                if len(raw_fs) == nf:
                    out["xlr_freqs"] = raw_fs
            except ValueError:
                pass
        elif in_xlr and up.startswith(".DAMPIN") and i + 1 < len(clean):
            try:
                out["xlr_dmpfrlr"] = float(clean[i + 1].split()[0].replace("D", "E").replace("d", "e"))
                out["xlr_imfreq"] = abs(out["xlr_dmpfrlr"]) > 0.0
            except ValueError:
                pass
        i += 1
    return out


def parse_inp_cvalue(inp_lines: List[str]) -> Optional[float]:
    """Extract .CVALUE speed of light from /input/dirac_inp when present."""
    clean = [ln.split("!")[0].split("#")[0].strip() for ln in inp_lines]
    clean = [ln for ln in clean if ln]
    for i, ln in enumerate(clean):
        up = ln.upper()
        if up.startswith(".CVALUE"):
            parts = ln.split()
            cand = parts[1] if len(parts) >= 2 else (clean[i + 1].split()[0] if i + 1 < len(clean) else "")
            if cand and not cand.startswith((".", "*")):
                try:
                    return float(cand.replace("D", "E").replace("d", "e"))
                except ValueError:
                    pass
    return None


# ---------------------------------------------------------------------------
# Basis Unfolding (C1 Shells -> Unnormalized Cartesian Primitives)
# ---------------------------------------------------------------------------
def align_geometry_to_basis(coords: np.ndarray, shell_centers: np.ndarray) -> Optional[np.ndarray]:
    """Use exact checkpoint centres when the labelled geometry identifies each centre."""
    aligned = coords.copy()
    assigned = set()
    for center in np.unique(shell_centers, axis=0):
        distances = np.linalg.norm(coords - center, axis=1)
        atom = int(np.argmin(distances))
        # The old snap radius allows for the printed geometry and Angstrom conversion.
        if not distances[atom] < 1.0e-4 or atom in assigned:
            return None
        assigned.add(atom)
        aligned[atom] = center
    return aligned


def unfold_c1_basis_group(
    h5_group: h5py.Group, atom_coords_bohr: np.ndarray
) -> Dict[str, Any]:
    """
    Unfolds a C1 AO basis HDF5 group (/input/aobasis/1 or 3 for Large, 2 or 4 for Small)
    into unique unnormalized Cartesian primitives and builds P (N_prim x N_ao).
    """
    n_ao = int(h5_group["n_ao"][0])
    n_shells = int(h5_group["n_shells"][0])
    orbmom = np.asarray(h5_group["orbmom"][:], dtype=int)
    n_prim_sh = np.asarray(h5_group["n_prim"][:], dtype=int)
    n_cont_sh = np.asarray(h5_group["n_cont"][:], dtype=int)
    centers = np.asarray(h5_group["center"][:], dtype=np.float64).reshape(n_shells, 3)
    exponents = np.asarray(h5_group["exponents"][:], dtype=np.float64)
    contractions = np.asarray(h5_group["contractions"][:], dtype=np.float64)

    l_vals = orbmom - 1
    sum_cart = int(sum(((l + 1) * (l + 2) // 2) * nc for l, nc in zip(l_vals, n_cont_sh)))
    sum_sph = int(sum((2 * l + 1) * nc for l, nc in zip(l_vals, n_cont_sh)))
    is_spherical = (n_ao != sum_cart and n_ao == sum_sph)

    # Map each shell center to 1-based atom index
    shell_atom_idx = np.zeros(n_shells, dtype=int)
    for ish in range(n_shells):
        dists = np.linalg.norm(atom_coords_bohr - centers[ish], axis=1)
        best = int(np.argmin(dists))
        if not np.array_equal(atom_coords_bohr[best], centers[ish]):
            raise ValueError(f"Checkpoint shell {ish + 1} in {h5_group.name} has no exact WFX centre.")
        shell_atom_idx[ish] = best + 1

    prim_list: List[Tuple[int, int, int, int, int, float, np.ndarray]] = []
    prim_key_map: Dict[Tuple[int, int, float], int] = {}

    exp_off = 0
    coef_off = 0
    shell_records = []
    for ish in range(n_shells):
        np_i = int(n_prim_sh[ish])
        nc_i = int(n_cont_sh[ish])
        l_i = int(l_vals[ish])
        if not 0 <= l_i <= WFX_MAX_ANGULAR_MOMENTUM:
            raise ValueError(
                f"Shell angular momentum l={l_i} is outside the supported WFX range "
                f"0..{WFX_MAX_ANGULAR_MOMENTUM}."
            )
        exps = exponents[exp_off : exp_off + np_i]
        coefs = contractions[coef_off : coef_off + np_i * nc_i].reshape(nc_i, np_i)
        exp_off += np_i
        coef_off += np_i * nc_i
        atom_id = int(shell_atom_idx[ish])
        xyz = centers[ish].copy()
        lmn_order = hermit_cartesian_lmn_order(l_i)
        for lx, ly, lz in lmn_order:
            wtype = LMN_TO_WFX_TYPE[(lx, ly, lz)]
            for ip in range(np_i):
                if np.all(np.abs(coefs[:, ip]) <= 1e-300):
                    continue
                alpha = float(exps[ip])
                if not math.isfinite(alpha) or alpha <= 0.0:
                    raise ValueError(f"Checkpoint shell {ish + 1} in {h5_group.name} has an invalid exponent.")
                key = (atom_id, wtype, alpha)
                if key not in prim_key_map:
                    prim_key_map[key] = len(prim_list)
                    prim_list.append((atom_id, wtype, lx, ly, lz, alpha, xyz))
        shell_records.append((ish, atom_id, l_i, np_i, nc_i, exps, coefs, lmn_order))

    n_prim = len(prim_list)
    p_centers = np.array([p[0] for p in prim_list], dtype=int)
    p_types = np.array([p[1] for p in prim_list], dtype=int)
    p_lmn = np.array([[p[2], p[3], p[4]] for p in prim_list], dtype=int)
    p_exps = np.array([p[5] for p in prim_list], dtype=np.float64)
    p_coords = np.array([p[6] for p in prim_list], dtype=np.float64) if n_prim > 0 else np.zeros((0, 3))
    prim_to_ao = np.zeros((n_prim, n_ao), dtype=np.float64)

    iao = 0
    for ish, atom_id, l_i, np_i, nc_i, exps, coefs, lmn_order in shell_records:
        nc_deg = len(lmn_order)
        na_deg = (2 * l_i + 1) if (is_spherical and l_i >= 2) else nc_deg
        c2s = setup_hermit_c2s_matrix(l_i) if (is_spherical and l_i >= 2) else None
        for ic in range(nc_i):
            for kc, (lx, ly, lz) in enumerate(lmn_order):
                wtype = LMN_TO_WFX_TYPE[(lx, ly, lz)]
                for ip in range(np_i):
                    c_val = float(coefs[ic, ip])
                    if abs(c_val) <= 1e-300:
                        continue
                    alpha = float(exps[ip])
                    pidx = prim_key_map[(atom_id, wtype, alpha)]
                    if c2s is None:
                        prim_to_ao[pidx, iao + kc] += c_val
                    else:
                        for ks in range(na_deg):
                            prim_to_ao[pidx, iao + ks] += c_val * c2s[kc, ks]
            iao += na_deg

    if iao != n_ao:
        raise RuntimeError(f"Generated AO count {iao} != checkpoint n_ao {n_ao}")

    return {
        "n_prim": n_prim,
        "n_ao": n_ao,
        "is_spherical": is_spherical,
        "centers": p_centers,
        "types": p_types,
        "lmn": p_lmn,
        "exponents": p_exps,
        "coords": p_coords,
        "prim_to_ao": prim_to_ao,
    }


# ---------------------------------------------------------------------------
# Formatting helpers
# ---------------------------------------------------------------------------
def fmt_ints_5(vals: np.ndarray) -> str:
    lines = []
    for i in range(0, len(vals), 5):
        chunk = vals[i : i + 5]
        lines.append(" " + " ".join(f"{int(v):10d}" for v in chunk))
    return "\n".join(lines)


def fmt_floats_5(vals: np.ndarray, *, decimals: int = 15) -> str:
    lines = []
    flat = np.asarray(vals, dtype=np.float64).ravel()
    for i in range(0, len(flat), 5):
        chunk = flat[i : i + 5]
        lines.append(" " + " ".join(f"{float(v):22.{decimals}E}" for v in chunk))
    return "\n".join(lines)


def build_canonical_probe_points(nuc_coords: np.ndarray) -> np.ndarray:
    """
    Deterministic probe points (Bohr) sampling nuclear cusps/balls, near-core
    relativistic shells (0.05 & 0.20 Bohr), and interatomic bond midpoints.
    """
    pts: List[np.ndarray] = []
    for a in range(len(nuc_coords)):
        ra = nuc_coords[a]
        pts.append(ra.copy())
        pts.append(ra + np.array([0.0, 0.0, 0.05]))
        pts.append(ra + np.array([0.0, 0.0, 0.20]))
        pts.append(ra + np.array([0.10, 0.0, 0.0]))
    if len(nuc_coords) >= 2:
        r0, r1 = nuc_coords[0], nuc_coords[1]
        pts.append(0.25 * r0 + 0.75 * r1)
        pts.append(0.50 * r0 + 0.50 * r1)
        pts.append(0.75 * r0 + 0.25 * r1)
    return np.asarray(pts, dtype=np.float64)


def quat_prim_to_explicit_spinors(q_prim: np.ndarray) -> np.ndarray:
    """
    Expands Kramers-pair quaternion primitive array q_prim of shape (n_kp, n_prim, 4)
    into explicit complex 2-spinor array of shape (2*n_kp, n_prim, 2) [alpha, beta]:
      - Unbarred spinor 2*p   (1-based 2*p-1): alpha = q0 + i q1, beta = -q2 + i q3
      - Barred   spinor 2*p+1 (1-based 2*p)  : alpha = q2 + i q3, beta =  q0 - i q1
    """
    n_kp, n_prim, _ = q_prim.shape
    sp = np.zeros((2 * n_kp, n_prim, 2), dtype=np.complex128)
    if n_prim == 0 or n_kp == 0:
        return sp
    q0 = q_prim[:, :, 0]
    q1 = q_prim[:, :, 1]
    q2 = q_prim[:, :, 2]
    q3 = q_prim[:, :, 3]
    sp[0::2, :, 0] = q0 + 1j * q1
    sp[0::2, :, 1] = -q2 + 1j * q3
    sp[1::2, :, 0] = q2 + 1j * q3
    sp[1::2, :, 1] = q0 - 1j * q1
    return sp


def eval_spinor_rdm_densities_at_points(
    nuc_coords: np.ndarray,
    prim_l: Dict[str, Any],
    prim_s: Dict[str, Any],
    sp_l: np.ndarray,
    sp_s: np.ndarray,
    rdm_sp: np.ndarray,
    points_bohr: np.ndarray,
) -> Dict[str, np.ndarray]:
    """
    Evaluates rho_L(r) = sum_{rs} D_{rs} psi_{r,L}^+(r) psi_{s,L}(r) and
    rho_S(r) = sum_{rs} D_{rs} psi_{r,S}^+(r) psi_{s,S}(r) for complex spinor 1-RDM D.
    """
    pts = np.atleast_2d(np.asarray(points_bohr, dtype=np.float64))
    m_pts = pts.shape[0]
    chi_l = eval_raw_primitives_at_points(
        nuc_coords, prim_l["centers"], prim_l["types"], prim_l["exponents"], pts
    )
    # psi_l_pts: (m_pts, n_sp, 2)
    psi_l_pts = np.einsum("mk,skc->msc", chi_l, sp_l, optimize=True)
    rho_l = np.real(np.einsum("rs,mrc,msc->m", rdm_sp, np.conj(psi_l_pts), psi_l_pts, optimize=True))

    if prim_s["n_prim"] > 0 and sp_s.shape[1] > 0:
        chi_s = eval_raw_primitives_at_points(
            nuc_coords, prim_s["centers"], prim_s["types"], prim_s["exponents"], pts
        )
        psi_s_pts = np.einsum("mk,skc->msc", chi_s, sp_s, optimize=True)
        rho_s = np.real(np.einsum("rs,mrc,msc->m", rdm_sp, np.conj(psi_s_pts), psi_s_pts, optimize=True))
    else:
        rho_s = np.zeros(m_pts, dtype=np.float64)

    return {
        "rho_large": rho_l,
        "rho_small": rho_s,
        "psi_dag_psi": rho_l + rho_s,
        "psi_bar_psi": rho_l - rho_s,
    }


# ---------------------------------------------------------------------------
# Main Converter: CHECKPOINT.h5 + DIRAC.OUT -> PGA-WFX-2.0 Expanded .wfx
# ---------------------------------------------------------------------------
def read_single_krmc_state(out_path: Optional[str]) -> Dict[str, Any]:
    if not out_path:
        raise ValueError("The selected KR-MCSCF export requires the matching DIRAC output.")
    with open(out_path, encoding="utf-8", errors="replace") as stream:
        text = stream.read()
    final = list(re.finditer(
        r"^\s*State number\s*:\s*(\d+)\s+Symmetry\s*:\s*(\d+)"
        r"\s+Final KR-MCSCF energy\s*:\s*([-+0-9.EeDd]+)", text, re.MULTILINE,
    ))
    if len(final) != 1 or int(final[0][1]) != 1:
        raise ValueError("Selected KR-MCSCF export requires one final state with root 1.")
    state = final[0]
    gradient = re.search(r"^\s*Final gradient norm\s*:\s*([-+0-9.EeDd]+)",
                         text[state.end():state.end() + 1200], re.MULTILINE)
    thresholds = re.findall(r"^\s*Gradient convergence threshold\s+([-+0-9.EeDd]+)",
                            text[:state.start()], re.MULTILINE)
    if gradient is None or not thresholds:
        raise ValueError("Could not verify convergence of the selected KR-MCSCF state.")
    residual = float(gradient[1].replace("D", "E"))
    threshold = float(thresholds[-1].replace("D", "E"))
    if not 0.0 <= residual <= threshold or not 0.0 < threshold < math.inf:
        raise ValueError("Selected KR-MCSCF state exceeds its printed gradient tolerance.")
    return {"state_root": 1, "state_irrep": int(state[2]), "energy_hartree": float(state[3].replace("D", "E")),
            "gradient_norm": residual, "gradient_tolerance": threshold}


KRCI_GASCIP_BASIS_ORDER = (
    "WFX spinor index order: canonical Kramers pair order; pair k uses cmo_c1 column "
    "kp_to_iorb[k] (1-based original DIRAC MO column), with unbarred then barred member. "
    "cmo_c1 is reshaped in Fortran order as (n_ao_c1,n_mo_c1,nzc1), so AO is fastest, "
    "original DIRAC MO is next, and C1 quaternion component is outermost."
)
KRCI_GASCIP_RDM_CONVENTION = (
    "D[p,q] = <Psi|a_p^+ a_q|Psi>; rho_L/S(r) = Re sum_pq "
    "D[p,q] psi_p,L/S(r)^+ psi_q,L/S(r)"
)
KRCI_GASCIP_ENERGY_CONVENTION = (
    "total CI energy in hartree: inactive core including nuclear repulsion and LVCORR when enabled, "
    "plus active-sector GASCIP eigenvalue"
)
MP2_UNRELAXED_BASIS_ORDER = (
    "WFX spinor index order: canonical Kramers pair k uses original DIRAC C1 MO column k (1-based) "
    "from the native linked mobasis; each pair expands to unbarred then barred member. orbitals_C1 "
    "is reshaped in Fortran order as (n_ao,n_mo,4), so AO is fastest, original DIRAC MO is next, "
    "and C1 quaternion component is outermost. The full spinor matrix embeds D_pair as "
    "D[2p,2q]=D_pair[p,q]/2 and D[2p+1,2q+1]=D_pair[p,q]/2, with cross-Kramers blocks zero."
)
MP2_UNRELAXED_RDM_CONVENTION = (
    "D[p,q] = <Psi|a_p^+ a_q|Psi>; rho_L/S(r) = Re sum_pq "
    "D[p,q] psi_p,L/S(r)^+ psi_q,L/S(r)"
)
MP2_UNRELAXED_ENERGY_CONVENTION = (
    "Total MP2 energy from /result/wavefunctions/mbpt/energy in hartree "
    "(SCF total energy plus MP2 correlation energy; includes nuclear repulsion)"
)
CCSDG_UNRELAXED_BASIS_ORDER = (
    "WFX spinor index order: C1 orbital pair p maps through mo_index_C1[p] to the original "
    "irrep-major DIRAC MO order; each pair expands to unbarred then barred spinor. "
    "Positronic pairs are excluded after applying the same C1-to-native map."
)
CCSDG_UNRELAXED_RDM_CONVENTION = (
    "D[p,q] = <Psi|a_p^+ a_q|Psi>; rho_L/S(r) = Re sum_pq "
    "D[p,q] psi_p,L/S(r)^+ psi_q,L/S(r)"
)


def _krci_gascip_scalar(group: h5py.Group, key: str) -> Any:
    if key not in group:
        raise ValueError(f"KRCI GASCIP checkpoint lacks required dataset {group.name}/{key}.")
    value = group[key][()]
    if isinstance(value, np.ndarray):
        if value.size != 1:
            raise ValueError(f"KRCI GASCIP dataset {group.name}/{key} must be scalar.")
        value = value.reshape(-1)[0]
    return value


def _krci_gascip_int(group: h5py.Group, key: str) -> int:
    value = _krci_gascip_scalar(group, key)
    if isinstance(value, (bytes, np.bytes_)):
        value = value.decode("ascii", errors="replace")
    try:
        return int(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"KRCI GASCIP dataset {group.name}/{key} is not an integer.") from exc


def _krci_gascip_vector(group: h5py.Group, key: str, dtype: Any) -> np.ndarray:
    if key not in group:
        raise ValueError(f"KRCI GASCIP checkpoint lacks required dataset {group.name}/{key}.")
    return np.asarray(group[key][...], dtype=dtype).reshape(-1)


def read_krci_gascip_state(
    f: h5py.File, state_root: int, state_symmetry: int
) -> Dict[str, Any]:
    """Load and validate one full-space KRCI GASCIP spinor 1-RDM and its C1 MO basis."""
    path = "result/krci_gascip"
    if path not in f:
        raise ValueError("Selected KRCI GASCIP export requires /result/krci_gascip in the checkpoint.")
    root = f[path]
    if _krci_gascip_int(root, "active") != 1:
        raise ValueError("KRCI GASCIP checkpoint group is not marked active.")
    status = _h5_string(root["status"]) if "status" in root else ""
    if status != "complete":
        raise ValueError(f"KRCI GASCIP checkpoint status is {status!r}; expected 'complete'.")
    if _h5_string(root["program"]) != "GASCIP":
        raise ValueError("KRCI GASCIP checkpoint program is not GASCIP.")

    density_type = _h5_string(root["density_type"]) if "density_type" in root else ""
    density_convention = _h5_string(root["density_convention"]) if "density_convention" in root else ""
    energy_convention = _h5_string(root["energy_convention"]) if "energy_convention" in root else ""
    basis_order_source = _h5_string(root["basis_order"]) if "basis_order" in root else ""
    orbital_map_semantics = _h5_string(root["orbital_map_semantics"]) if "orbital_map_semantics" in root else ""
    c1_mo_index_order = _h5_string(root["c1_mo_index_order"]) if "c1_mo_index_order" in root else ""
    if not density_type.startswith("CI_UNRELAXED;") or "state-specific GASCIP" not in density_type:
        raise ValueError(f"Unsupported KRCI GASCIP density type: {density_type!r}.")
    if density_convention != "D(p,q)=<a_p^+ a_q>; row-major per root; q is fastest":
        raise ValueError(f"Unsupported KRCI GASCIP density convention: {density_convention!r}.")
    if energy_convention != KRCI_GASCIP_ENERGY_CONVENTION:
        raise ValueError(f"Unsupported KRCI GASCIP energy convention: {energy_convention!r}.")
    if ("inactive by symmetry" not in basis_order_source or "GAS 1..N by symmetry" not in basis_order_source
            or "secondary by symmetry" not in basis_order_source
            or "2k-1 unbarred, 2k barred" not in basis_order_source):
        raise ValueError(f"Unsupported KRCI GASCIP spinor basis order: {basis_order_source!r}.")
    if ("kp_to_iorb maps canonical Kramers pairs" not in orbital_map_semantics
            or "molfdir_to_spinor maps active GASCIP spinors" not in orbital_map_semantics
            or "exact C1COEF-expanded CI input CMO" not in orbital_map_semantics):
        raise ValueError(f"Unsupported KRCI GASCIP orbital map semantics: {orbital_map_semantics!r}.")
    if ("C1 AO index fastest" not in c1_mo_index_order
            or "original DIRAC MO index next" not in c1_mo_index_order
            or "C1 quaternion component outermost" not in c1_mo_index_order):
        raise ValueError(f"Unsupported KRCI GASCIP C1 coefficient order: {c1_mo_index_order!r}.")

    n_symmetry = _krci_gascip_int(root, "n_symmetry")
    n_states = _krci_gascip_int(root, "n_states")
    if n_symmetry <= 0 or n_states <= 0:
        raise ValueError("KRCI GASCIP checkpoint has an invalid symmetry or exported-state count.")
    if state_symmetry < 1 or state_symmetry > n_symmetry or state_root < 1:
        raise ValueError(
            f"Requested KRCI state symmetry/root ({state_symmetry}, {state_root}) "
            f"is outside n_symmetry={n_symmetry} or root numbering."
        )
    state_roots = _krci_gascip_vector(root, "state_root", np.int64)
    state_syms = _krci_gascip_vector(root, "state_symmetry", np.int64)
    if len(state_roots) != n_states or len(state_syms) != n_states:
        raise ValueError("KRCI GASCIP state_root/state_symmetry vectors do not match n_states.")
    if np.count_nonzero((state_roots == state_root) & (state_syms == state_symmetry)) != 1:
        raise ValueError(
            f"Requested KRCI state symmetry {state_symmetry}, root {state_root} "
            "is not present in the checkpoint's exported-state vectors."
        )
    root_counts = _krci_gascip_vector(root, "root_count_by_symmetry", np.int64)
    requested_counts = _krci_gascip_vector(root, "requested_roots_by_symmetry", np.int64)
    if len(root_counts) != n_symmetry or len(requested_counts) != n_symmetry:
        raise ValueError("KRCI GASCIP root-count vectors do not match n_symmetry.")
    if root_counts[state_symmetry - 1] < state_root or requested_counts[state_symmetry - 1] < state_root:
        raise ValueError("Requested KRCI root exceeds the saved/requested root count for its symmetry.")

    sym_root = root.get(f"symmetry_results/{state_symmetry}")
    if not isinstance(sym_root, h5py.Group):
        raise ValueError(f"KRCI GASCIP checkpoint lacks symmetry_results/{state_symmetry}.")
    if _krci_gascip_int(sym_root, "symmetry_index") != state_symmetry:
        raise ValueError("KRCI GASCIP symmetry group index does not match the requested symmetry.")
    n_roots = _krci_gascip_int(sym_root, "n_roots")
    root_ids = _krci_gascip_vector(sym_root, "state_root", np.int64)
    energies = _krci_gascip_vector(sym_root, "state_energy", np.float64)
    converged = _krci_gascip_vector(sym_root, "state_converged", np.int64)
    n_spinors = _krci_gascip_int(root, "n_spinors")
    expected_array_size = n_roots * n_spinors * n_spinors
    dm1_re_flat = _krci_gascip_vector(sym_root, "dm1_re", np.float64)
    dm1_im_flat = _krci_gascip_vector(sym_root, "dm1_im", np.float64)
    if (n_roots <= 0 or len(root_ids) != n_roots or len(energies) != n_roots
            or len(converged) != n_roots or len(dm1_re_flat) != expected_array_size
            or len(dm1_im_flat) != expected_array_size):
        raise ValueError("KRCI GASCIP symmetry-root arrays have inconsistent dimensions.")
    if (n_roots != root_counts[state_symmetry - 1]
            or not np.all((converged == 0) | (converged == 1))
            or not np.all(np.isfinite(energies))):
        raise ValueError("KRCI GASCIP root counts, convergence flags, or energies are inconsistent.")
    matches = np.flatnonzero(root_ids == state_root)
    if len(matches) != 1:
        raise ValueError(f"KRCI GASCIP root {state_root} does not occur exactly once in symmetry {state_symmetry}.")
    idx = int(matches[0])
    dm1_re = dm1_re_flat.reshape((n_roots, n_spinors, n_spinors), order="C")
    dm1_im = dm1_im_flat.reshape((n_roots, n_spinors, n_spinors), order="C")
    rdm = dm1_re[idx] + 1j * dm1_im[idx]
    if not np.all(np.isfinite(rdm.real)) or not np.all(np.isfinite(rdm.imag)):
        raise ValueError("Selected KRCI GASCIP 1-RDM contains a non-finite value.")
    hermiticity_error = float(np.max(np.abs(rdm - rdm.conj().T)))
    if hermiticity_error > 1.0e-9:
        raise ValueError(f"Selected KRCI GASCIP 1-RDM is not Hermitian (max error {hermiticity_error:.3e}).")

    n_active_spinors = _krci_gascip_int(root, "n_active_spinors")
    n_inactive_kp = _krci_gascip_int(root, "n_inactive_kramers_pairs")
    n_ao_c1 = _krci_gascip_int(root, "n_ao_c1")
    n_mo_c1 = _krci_gascip_int(root, "n_mo_c1")
    nzc1 = _krci_gascip_int(root, "nzc1")
    kp_to_iorb = _krci_gascip_vector(root, "kp_to_iorb", np.int64)
    kp_ifsym = _krci_gascip_vector(root, "kp_ifsym", np.int64)
    kp_class = _krci_gascip_vector(root, "kp_class", np.int64)
    kp_igas = _krci_gascip_vector(root, "kp_igas", np.int64)
    molfdir_to_spinor = _krci_gascip_vector(root, "molfdir_to_spinor", np.int64)
    n_kp = len(kp_to_iorb)
    if n_spinors != 2 * n_kp or any(len(v) != n_kp for v in (kp_ifsym, kp_class, kp_igas)):
        raise ValueError("KRCI GASCIP Kramers-pair and full-spinor dimensions are inconsistent.")
    if (nzc1 not in (1, 2, 4) or n_ao_c1 <= 0 or n_mo_c1 <= 0
            or np.any(kp_to_iorb < 1) or np.any(kp_to_iorb > n_mo_c1)
            or len(np.unique(kp_to_iorb)) != n_kp):
        raise ValueError("KRCI GASCIP C1 coefficient dimensions or kp_to_iorb map are invalid.")
    if int(np.count_nonzero(kp_class > 0)) * 2 != n_active_spinors:
        raise ValueError("KRCI GASCIP n_active_spinors does not match the positive GAS class map.")
    if int(np.count_nonzero(kp_class == -1)) != n_inactive_kp:
        raise ValueError("KRCI GASCIP inactive Kramers-pair count does not match kp_class.")
    if np.any((kp_class > 0) & (kp_igas != kp_class)) or np.any((kp_class <= 0) & (kp_igas != 0)):
        raise ValueError("KRCI GASCIP kp_igas and kp_class maps disagree.")
    if np.any(kp_class < -1) or np.any(kp_ifsym < 1) or np.any(kp_ifsym > n_symmetry):
        raise ValueError("KRCI GASCIP class or symmetry map contains an unsupported value.")
    active_spinor_ids = molfdir_to_spinor
    expected_active_ids = np.concatenate([
        np.array([2 * k + 1, 2 * k + 2], dtype=np.int64)
        for k in np.flatnonzero(kp_class > 0)
    ]) if np.any(kp_class > 0) else np.zeros(0, dtype=np.int64)
    if (len(active_spinor_ids) != n_active_spinors or np.any(active_spinor_ids < 1)
            or np.any(active_spinor_ids > n_spinors)
            or not np.array_equal(np.sort(active_spinor_ids), np.sort(expected_active_ids))):
        raise ValueError("KRCI GASCIP molfdir_to_spinor map does not cover the active canonical spinors.")
    cmo_c1 = _krci_gascip_vector(root, "cmo_c1", np.float64)
    if len(cmo_c1) != n_ao_c1 * n_mo_c1 * nzc1:
        raise ValueError("KRCI GASCIP cmo_c1 size does not match its AO/MO/quaternion dimensions.")
    expected_electrons = None
    active_electrons = None
    if "electron_count" in root:
        expected_electrons = _krci_gascip_int(root, "electron_count")
    if "n_active_electrons" in root:
        active_electrons = _krci_gascip_int(root, "n_active_electrons")
        count_from_active_space = 2 * n_inactive_kp + active_electrons
        if expected_electrons is not None and expected_electrons != count_from_active_space:
            raise ValueError("KRCI GASCIP electron_count disagrees with inactive pairs plus active electrons.")
        if expected_electrons is None:
            expected_electrons = count_from_active_space
    if expected_electrons is None or expected_electrons <= 0:
        raise ValueError("KRCI GASCIP checkpoint lacks an independent electron-count check.")
    trace = float(np.real(np.trace(rdm)))
    if abs(trace - expected_electrons) > 1.0e-8:
        raise ValueError(
            f"Selected KRCI GASCIP 1-RDM trace {trace:.12f} does not match "
            f"the checkpoint electron count {expected_electrons}."
        )

    return {
        "state_root": int(state_root),
        "state_symmetry": int(state_symmetry),
        "state_energy_hartree": float(energies[idx]),
        "state_converged": bool(converged[idx]),
        "electron_count": int(expected_electrons),
        "n_spinors": int(n_spinors),
        "n_active_spinors": int(n_active_spinors),
        "n_active_electrons": active_electrons,
        "n_inactive_kramers_pairs": int(n_inactive_kp),
        "n_ao_c1": int(n_ao_c1),
        "n_mo_c1": int(n_mo_c1),
        "nzc1": int(nzc1),
        "cmo_c1": cmo_c1,
        "kp_to_iorb": kp_to_iorb,
        "kp_ifsym": kp_ifsym,
        "kp_class": kp_class,
        "kp_igas": kp_igas,
        "molfdir_to_spinor": molfdir_to_spinor,
        "rdm": rdm,
        "hermiticity_error": hermiticity_error,
        "basis_order_source": basis_order_source,
        "c1_mo_index_order": c1_mo_index_order,
        "density_type": density_type,
        "density_convention_source": density_convention,
        "energy_convention": energy_convention,
        "status": status,
        "source_state_root": state_roots,
        "source_state_symmetry": state_syms,
        "state_roots_in_symmetry": root_ids,
        "state_energies_in_symmetry": energies,
        "state_converged_in_symmetry": converged,
        "root_counts_by_symmetry": root_counts,
        "requested_roots_by_symmetry": requested_counts,
    }


def mp2_c1_column_to_native_map(
    native_eigenvalues: Optional[np.ndarray],
    c1_eigenvalues: np.ndarray,
    native_occupations: Optional[np.ndarray],
    c1_occupations: np.ndarray,
    native_map_c1_to_native: Optional[np.ndarray] = None,
    *,
    single_irrep_order: bool = False,
) -> Tuple[np.ndarray, str, Optional[float], Optional[float]]:
    """Return C1-column -> native-MO indices, validating metadata or exact order.

    DIRAC's pga_sync_c1_checkpoint_impl loads coefficients with reacmo_new and
    applies merge_fermion_class only when n_fsym == 2.  The single-irrep path
    therefore keeps each native MO column in place through C1COEF.  This lets
    legacy one-irrep checkpoints use an identity map even when exact energy /
    occupation keys are degenerate or native metadata was not retained.
    """
    c1_eigenvalues = np.asarray(c1_eigenvalues, dtype=np.float64).reshape(-1)
    c1_occupations = np.asarray(c1_occupations, dtype=np.float64).reshape(-1)
    n_mo = c1_eigenvalues.size
    if (n_mo <= 0 or c1_occupations.shape != (n_mo,)
            or not np.all(np.isfinite(c1_eigenvalues)) or not np.all(np.isfinite(c1_occupations))):
        raise ValueError("MP2 C1 orbital energies/occupations must be finite vectors of equal length.")

    native_eigenvalues_array = None
    native_occupations_array = None
    if native_eigenvalues is not None:
        native_eigenvalues_array = np.asarray(native_eigenvalues, dtype=np.float64).reshape(-1)
        if (native_eigenvalues_array.shape != (n_mo,)
                or not np.all(np.isfinite(native_eigenvalues_array))):
            raise ValueError("MP2 native orbital energies must be a finite vector matching the C1 MO count.")
    if native_occupations is not None:
        native_occupations_array = np.asarray(native_occupations, dtype=np.float64).reshape(-1)
        if (native_occupations_array.shape != (n_mo,)
                or not np.all(np.isfinite(native_occupations_array))):
            raise ValueError("MP2 native occupations must be a finite vector matching the C1 MO count.")

    if native_map_c1_to_native is not None:
        if native_eigenvalues_array is None or native_occupations_array is None:
            raise ValueError("Native mo_index_C1 requires native energies and occupations for validation.")
        raw_map = np.asarray(native_map_c1_to_native)
        if raw_map.shape != (n_mo,) or raw_map.dtype.kind not in "iu":
            raise ValueError("Native mo_index_C1 must be an integer vector, one entry per C1 MO column.")
        map_values = raw_map.astype(np.int64, copy=False)
        if (np.any(map_values < 1) or np.any(map_values > n_mo)
                or np.unique(map_values).size != n_mo):
            raise ValueError("Native mo_index_C1 must be a 1-based permutation of the native MO columns.")
        c1_to_native = map_values - 1
        map_source = "native mo_index_C1 (1-based C1 column -> native irrep-major MO index)"
    elif single_irrep_order:
        c1_to_native = np.arange(n_mo, dtype=np.int64)
        map_source = "DIRAC single-irrep MO order (identity C1-to-native mapping)"
        if (native_eigenvalues_array is not None
                and not np.array_equal(c1_eigenvalues, native_eigenvalues_array)):
            raise ValueError("DIRAC single-irrep C1 order does not match native orbital energies.")
        if (native_occupations_array is not None
                and not np.array_equal(c1_occupations, native_occupations_array)):
            raise ValueError("DIRAC single-irrep C1 order does not match native occupations.")
    else:
        if native_eigenvalues_array is None or native_occupations_array is None:
            raise ValueError("MP2 multi-irrep mapping requires native energies and occupations.")
        # Match both fields exactly. If either vector leaves the mapping ambiguous,
        # require the exporter to provide mo_index_C1 instead of guessing.
        matches = (
            (c1_eigenvalues[:, None] == native_eigenvalues_array[None, :])
            & (c1_occupations[:, None] == native_occupations_array[None, :])
        )
        if (not np.all(np.sum(matches, axis=1) == 1)
                or not np.all(np.sum(matches, axis=0) == 1)):
            raise ValueError(
                "MP2 C1 order has no unique exact energy-and-occupation bijection; "
                "a validated native mo_index_C1 map is required."
            )
        c1_to_native = np.argmax(matches, axis=1).astype(np.int64)
        map_source = "unique exact eigenvalue-and-occupation bijection"

    energy_residual = None
    occupation_residual = None
    if native_eigenvalues_array is not None:
        mapped_energies = native_eigenvalues_array[c1_to_native]
        if not np.array_equal(c1_eigenvalues, mapped_energies):
            raise ValueError("MP2 mo_index_C1 does not match the linked native and C1 orbital energies.")
        energy_residual = float(np.max(np.abs(c1_eigenvalues - mapped_energies)))
    if native_occupations_array is not None:
        mapped_occupations = native_occupations_array[c1_to_native]
        if not np.array_equal(c1_occupations, mapped_occupations):
            raise ValueError("MP2 mo_index_C1 does not match the linked native and C1 occupations.")
        occupation_residual = float(np.max(np.abs(c1_occupations - mapped_occupations)))
    return c1_to_native, map_source, energy_residual, occupation_residual

def verify_mp2_energy_components(
    total_energy: float,
    correlation_energy: float,
    checkpoint_scf_energy: float,
    paired_output_energies: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Validate MP2 total/correlation and the separately reported RELCCSD energy components."""
    tolerance = 1.0e-8
    checkpoint_residual = total_energy - checkpoint_scf_energy - correlation_energy
    result: Dict[str, Any] = {
        "energy_component_residual_hartree": checkpoint_residual,
        "energy_component_source": "linked SCF checkpoint energy plus MP2 correlation energy",
        "paired_output_scf_energy_hartree": None,
        "paired_output_correlation_energy_hartree": None,
        "paired_output_total_energy_hartree": None,
        "paired_output_component_residual_hartree": None,
    }
    paired = paired_output_energies or {}
    required = ("mp2_scf_component", "mp2_correlation_component", "mp2_total_component")
    if all(key in paired for key in required):
        output_scf = float(paired["mp2_scf_component"])
        output_correlation = float(paired["mp2_correlation_component"])
        output_total = float(paired["mp2_total_component"])
        if not all(math.isfinite(value) for value in (output_scf, output_correlation, output_total)):
            raise ValueError("Paired DIRAC MP2 energy components must be finite.")
        output_residual = output_total - output_scf - output_correlation
        if abs(output_total - total_energy) > tolerance:
            raise ValueError("Paired DIRAC total MP2 energy does not match the saved MP2 total.")
        if abs(output_correlation - correlation_energy) > tolerance:
            raise ValueError("Paired DIRAC MP2 correlation energy does not match the saved correlation energy.")
        if abs(output_residual) > tolerance:
            raise ValueError(
                f"Paired DIRAC MP2 energy block does not close at printed precision "
                f"(residual {output_residual:.3e} hartree)."
            )
        result.update({
            "energy_component_source": (
                "paired DIRAC MP2 results block; linked SCF checkpoint energy is preserved separately"
            ),
            "paired_output_scf_energy_hartree": output_scf,
            "paired_output_correlation_energy_hartree": output_correlation,
            "paired_output_total_energy_hartree": output_total,
            "paired_output_component_residual_hartree": output_residual,
        })
        return result
    if abs(checkpoint_residual) > tolerance:
        raise ValueError(
            "MP2 total energy does not equal the linked SCF total plus correlation energy, "
            "and the matching DIRAC MP2-results component block is unavailable."
        )
    return result


def read_mp2_unrelaxed_density(
    f: h5py.File, expected_large_ao_count: int, bfield: Sequence[float],
    paired_output_energies: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Load a total unrelaxed scalar MP2 density and its linked C1 MO basis."""
    path = "result/wavefunctions/mbpt/mp2_density"
    if path not in f:
        raise ValueError("Selected MP2 export requires /result/wavefunctions/mbpt/mp2_density.")
    density_group = f[path]

    def scalar(group: h5py.Group, key: str) -> Any:
        if key not in group:
            raise ValueError(f"MP2 density checkpoint lacks required dataset {group.name}/{key}.")
        value = group[key][()]
        if isinstance(value, np.ndarray):
            if value.size != 1:
                raise ValueError(f"MP2 density dataset {group.name}/{key} must be scalar.")
            value = value.reshape(-1)[0]
        return value

    def integer(group: h5py.Group, key: str) -> int:
        value = scalar(group, key)
        try:
            return int(value)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(f"MP2 density dataset {group.name}/{key} is not an integer.") from exc

    def vector(group: h5py.Group, key: str, dtype: Any) -> np.ndarray:
        if key not in group:
            raise ValueError(f"MP2 density checkpoint lacks required dataset {group.name}/{key}.")
        return np.asarray(group[key][...], dtype=dtype).reshape(-1)

    mbpt_path = "result/wavefunctions/mbpt"
    if mbpt_path not in f or _h5_string(f[f"{mbpt_path}/method"]) != "MP2":
        raise ValueError("Selected MP2 checkpoint does not identify its method as MP2.")
    energy_values = vector(f[mbpt_path], "energy", np.float64)
    correlation_values = vector(f[mbpt_path], "e_corr", np.float64)
    if (len(energy_values) != 1 or len(correlation_values) != 1
            or not np.isfinite(energy_values[0]) or not np.isfinite(correlation_values[0])):
        raise ValueError("MP2 checkpoint must contain one finite total and correlation energy.")
    total_energy = float(energy_values[0])
    correlation_energy = float(correlation_values[0])
    if "result/wavefunctions/scf/energy" not in f:
        raise ValueError("MP2 checkpoint lacks the SCF total energy needed to verify its energy convention.")
    scf_energy = float(np.asarray(f["result/wavefunctions/scf/energy"][...], dtype=np.float64).reshape(-1)[0])
    if not math.isfinite(scf_energy):
        raise ValueError("MP2 linked SCF checkpoint energy is not finite.")
    energy_components = verify_mp2_energy_components(
        total_energy, correlation_energy, scf_energy, paired_output_energies
    )
    energy_component_residual = energy_components["energy_component_residual_hartree"]

    density_kind = _h5_string(density_group["density_kind"]) if "density_kind" in density_group else ""
    convergence = _h5_string(density_group["convergence_status"]) if "convergence_status" in density_group else ""
    matrix_layout = _h5_string(density_group["matrix_layout"]) if "matrix_layout" in density_group else ""
    density_scope = _h5_string(density_group["density_scope"]) if "density_scope" in density_group else ""
    basis_path_source = _h5_string(density_group["basis_group"]) if "basis_group" in density_group else ""
    selector_source = (
        _h5_string(density_group["correlated_selector_source"])
        if "correlated_selector_source" in density_group else ""
    )
    if density_kind != "MP2 unrelaxed total spinor 1-RDM":
        raise ValueError(f"Unsupported MP2 density kind: {density_kind!r}.")
    if integer(density_group, "zvector_requested") != 0 or "unrelaxed perturbative" not in convergence:
        raise ValueError("Selected MP2 density is not explicitly identified as an unrelaxed density.")
    if matrix_layout != "Fortran DMO(i,j,k); scalar k=IPQTOQ(1,0); full size":
        raise ValueError(f"Unsupported MP2 density matrix layout: {matrix_layout!r}.")
    if not density_scope.startswith("Full NMO layout;"):
        raise ValueError(f"Unsupported MP2 density scope: {density_scope!r}.")
    if integer(density_group, "reference_density_added") != 1:
        raise ValueError("MP2 density does not record ADD_TWO_FOCK reference density as added.")
    if integer(density_group, "basis_dimensions_verified") != 1:
        raise ValueError("MP2 density was not verified against its linked MO basis dimensions.")
    if integer(density_group, "trace_reference_available") != 1:
        raise ValueError("MP2 checkpoint lacks a native electron-count reference for its density trace.")
    mp2_energy_status = integer(density_group, "mp2_energy_status")
    if mp2_energy_status not in (3, 4):
        raise ValueError(f"MP2 energy calculation is not marked complete (native status {mp2_energy_status}).")

    n_mo = integer(density_group, "n_mo")
    n_fsym = integer(density_group, "n_fsym")
    nz_density = integer(density_group, "nz")
    if n_mo <= 0 or n_fsym <= 0 or nz_density != 1:
        raise ValueError(
            "MP2 unrelaxed export requires one real scalar DMO channel (nz=1) "
            "in the native MO basis."
        )
    if not basis_path_source.startswith("/result/wavefunctions/") or not basis_path_source.endswith("/mobasis"):
        raise ValueError(f"Unsupported MP2 linked basis path: {basis_path_source!r}.")
    basis_path = basis_path_source.lstrip("/")
    if basis_path not in f or not isinstance(f[basis_path], h5py.Group):
        raise ValueError(f"MP2 linked MO basis {basis_path_source!r} is absent from the checkpoint.")
    mo_group = f[basis_path]
    basis_id = integer(density_group, "basis_mobasis_id")
    if "mobasis_id" not in mo_group:
        raise ValueError("MP2 linked MO basis does not carry mobasis_id for identity verification.")
    if integer(mo_group, "mobasis_id") != basis_id or basis_id <= 0:
        raise ValueError("MP2 linked basis mobasis_id does not match its checkpoint reference.")

    n_basis_by_symmetry = vector(mo_group, "n_basis", np.int64)
    n_mo_by_symmetry = vector(mo_group, "n_mo", np.int64)
    basis_n_fsym = integer(mo_group, "n_fsym")
    basis_nz = integer(mo_group, "nz")
    if (basis_n_fsym != n_fsym or basis_nz != nz_density or len(n_mo_by_symmetry) < n_fsym
            or len(n_basis_by_symmetry) < n_fsym
            or int(np.sum(n_mo_by_symmetry[:n_fsym])) != n_mo):
        raise ValueError("MP2 density dimensions do not match the exact linked mobasis dimensions.")
    n_ao_c1 = int(np.sum(n_basis_by_symmetry[:n_fsym]))
    if n_ao_c1 != expected_large_ao_count:
        raise ValueError("MP2 linked C1 mobasis AO dimension does not match the selected large-component basis.")
    if "orbitals_C1" not in mo_group or "eigenvalues_C1" not in mo_group:
        raise ValueError("MP2 linked mobasis lacks the C1 orbital coefficients or C1 energies.")
    if "occupations_C1" not in mo_group:
        raise ValueError("MP2 linked C1 mobasis lacks reference occupations for the scalar Kramers embedding.")
    raw_c1 = vector(mo_group, "orbitals_C1", np.float64)
    c1_components = 4
    if len(raw_c1) != n_ao_c1 * n_mo * c1_components:
        raise ValueError(
            "MP2 linked C1 orbital storage does not match the original MO-column layout "
            "(n_ao_c1,n_mo,4)."
        )
    native_eigenvalues = (vector(mo_group, "eigenvalues", np.float64)
                          if "eigenvalues" in mo_group else None)
    native_occupations = (vector(mo_group, "occupations", np.float64)
                          if "occupations" in mo_group else None)
    c1_eigenvalues = vector(mo_group, "eigenvalues_C1", np.float64)
    c1_occupations = vector(mo_group, "occupations_C1", np.float64)
    if (len(c1_eigenvalues) != n_mo or len(c1_occupations) != n_mo
            or (native_eigenvalues is not None and len(native_eigenvalues) != n_mo)
            or (native_occupations is not None and len(native_occupations) != n_mo)):
        raise ValueError("MP2 linked native/C1 MO metadata do not match the original MO column count.")
    native_map = None
    if "mo_index_C1" in mo_group:
        native_map = np.asarray(mo_group["mo_index_C1"][...]).reshape(-1)
    c1_to_native, c1_map_source, c1_map_energy_error, c1_map_occupation_error = (
        mp2_c1_column_to_native_map(
            native_eigenvalues, c1_eigenvalues, native_occupations, c1_occupations, native_map,
            single_irrep_order=(n_fsym == 1),
        )
    )

    reference_electrons = float(scalar(density_group, "reference_electrons"))
    reported_trace = float(scalar(density_group, "density_trace"))
    reported_trace_error = float(scalar(density_group, "trace_error"))
    if (not math.isfinite(reference_electrons) or reference_electrons <= 0.0
            or abs(reference_electrons - round(reference_electrons)) > 1.0e-10
            or abs(reported_trace - reference_electrons) > 1.0e-8
            or abs(reported_trace_error) > 1.0e-8
            or abs(reported_trace_error - (reported_trace - reference_electrons)) > 1.0e-8):
        raise ValueError("MP2 native density trace metadata do not match the independent electron count.")

    # The scalar closed-shell density maps equally to both time-reversed spinors.
    # Reject inputs where that spin-free embedding is not justified by the source.
    if max(abs(float(value)) for value in bfield) > 1.0e-14:
        raise ValueError("MP2 scalar-density embedding requires zero external magnetic field.")
    if (reference_electrons % 2 != 0.0 or np.any(c1_occupations < -1.0e-10)
            or np.any(c1_occupations > 1.0 + 1.0e-10)
            or np.any(np.minimum(np.abs(c1_occupations), np.abs(c1_occupations - 1.0)) > 1.0e-10)
            or abs(2.0 * float(np.sum(c1_occupations)) - reference_electrons) > 1.0e-8):
        raise ValueError("MP2 scalar-density embedding requires a closed-shell Kramers-restricted reference.")

    density_flat = vector(density_group, "density_mo", np.float64)
    if len(density_flat) != n_mo * n_mo * nz_density or not np.all(np.isfinite(density_flat)):
        raise ValueError("MP2 native density storage has inconsistent dimensions or non-finite values.")
    density_channels = density_flat.reshape((n_mo, n_mo, nz_density), order="F")
    d_pair_native = density_channels[:, :, 0].copy()

    # The native scalar DMO is stored in irrep-major MO order. Verify the
    # symmetry blocks before permuting its two indices into C1 coefficient order.
    offsets = np.concatenate(([0], np.cumsum(n_mo_by_symmetry[:n_fsym], dtype=np.int64)))
    scale_native = max(1.0, float(np.max(np.abs(d_pair_native))))
    inter_irrep_max = 0.0
    for left in range(n_fsym):
        for right in range(left + 1, n_fsym):
            block = d_pair_native[offsets[left]:offsets[left + 1],
                                  offsets[right]:offsets[right + 1]]
            if block.size:
                inter_irrep_max = max(inter_irrep_max, float(np.max(np.abs(block))))
    if inter_irrep_max > 1.0e-10 * scale_native:
        raise ValueError(
            f"MP2 scalar MO density couples different native irreps "
            f"(max residual {inter_irrep_max:.3e})."
        )
    d_pair = d_pair_native[np.ix_(c1_to_native, c1_to_native)]
    matrix_hermiticity_error = float(np.max(np.abs(d_pair - d_pair.T)))
    if matrix_hermiticity_error > 1.0e-9:
        raise ValueError(
            f"MP2 scalar MO density is not real symmetric (max error {matrix_hermiticity_error:.3e})."
        )
    pair_eigenvalues = np.linalg.eigvalsh(d_pair)
    if np.min(pair_eigenvalues) < -1.0e-8 or np.max(pair_eigenvalues) > 2.0 + 1.0e-8:
        raise ValueError("MP2 scalar MO density has natural occupations outside [0,2].")
    density_trace = float(np.trace(d_pair))
    trace_error = density_trace - reference_electrons
    if abs(density_trace - reported_trace) > 1.0e-8 or abs(trace_error) > 1.0e-8:
        raise ValueError(
            f"MP2 native density trace {density_trace:.12f} does not match the reference electron count "
            f"{reference_electrons:.12f}."
        )

    n_spinors = 2 * n_mo
    spinor_rdm = np.zeros((n_spinors, n_spinors), dtype=np.complex128)
    spinor_rdm[0::2, 0::2] = 0.5 * d_pair
    spinor_rdm[1::2, 1::2] = 0.5 * d_pair
    if abs(float(np.real(np.trace(spinor_rdm))) - reference_electrons) > 1.0e-8:
        raise ValueError("MP2 Kramers-pair embedding changed the native electron trace.")

    selectors = []
    if "active_selectors" in density_group:
        for value in density_group["active_selectors"][:].reshape(-1):
            selectors.append(value.decode("utf-8", errors="replace").strip()
                             if isinstance(value, (bytes, np.bytes_)) else str(value).strip())
    frozen = vector(density_group, "frozen_orbitals", np.int64) if "frozen_orbitals" in density_group else np.zeros(0, dtype=np.int64)
    return {
        "method": "MP2",
        "total_energy_hartree": total_energy,
        "scf_energy_hartree": scf_energy,
        "correlation_energy_hartree": correlation_energy,
        "energy_component_residual_hartree": energy_component_residual,
        "energy_component_source": energy_components["energy_component_source"],
        "paired_output_scf_energy_hartree": energy_components["paired_output_scf_energy_hartree"],
        "paired_output_correlation_energy_hartree": energy_components["paired_output_correlation_energy_hartree"],
        "paired_output_total_energy_hartree": energy_components["paired_output_total_energy_hartree"],
        "paired_output_component_residual_hartree": energy_components["paired_output_component_residual_hartree"],
        "reference_density_added": True,
        "reference_electrons": int(round(reference_electrons)),
        "density_trace": density_trace,
        "trace_error": trace_error,
        "reported_density_trace": reported_trace,
        "reported_trace_error": reported_trace_error,
        "basis_group": basis_path_source,
        "basis_mobasis_id": basis_id,
        "basis_dimensions_verified": True,
        "basis_n_ao_c1": n_ao_c1,
        "n_mo": n_mo,
        "n_fsym": n_fsym,
        "c1_column_to_native_mo": (c1_to_native + 1).tolist(),
        "c1_mo_map_direction": "1-based C1 orbital column -> original native irrep-major MO index",
        "c1_mo_map_source": c1_map_source,
        "c1_mo_map_energy_max_error_hartree": c1_map_energy_error,
        "c1_mo_map_occupation_max_error": c1_map_occupation_error,
        "inter_irrep_density_max_abs": inter_irrep_max,
        "n_spinors": n_spinors,
        "nzc1": c1_components,
        "c1_orbitals": raw_c1,
        "c1_eigenvalues": c1_eigenvalues,
        "c1_occupations": c1_occupations,
        "density_pair": d_pair,
        "spinor_rdm": spinor_rdm,
        "matrix_hermiticity_error": matrix_hermiticity_error,
        "pair_density_eigenvalues": pair_eigenvalues,
        "matrix_layout": matrix_layout,
        "density_kind": density_kind,
        "density_scope": density_scope,
        "convergence_status": convergence,
        "selector_source": selector_source,
        "active_selectors": selectors,
        "active_selectors_resolved": vector(density_group, "active_selectors_resolved", np.int64).tolist(),
        "mp2no_active_selector": integer(density_group, "mp2no_active_selector"),
        "frozen_orbitals": frozen.tolist(),
        "relcc_freeze_input_mask": integer(density_group, "relcc_freeze_input_mask"),
        "mp2_energy_status": mp2_energy_status,
    }


def read_ccsdg_spinor_density(
    f: h5py.File,
    mo_grp: h5py.Group,
    n_mo_total: int,
    n_fsym: int,
    n_mo_per_irrep: np.ndarray,
    n_positronic_orbitals: int,
    electron_mask: np.ndarray,
) -> Dict[str, Any]:
    """Read the explicit CCSDG Lambda 1-RDM and map it into stored C1 MO order."""
    path = "result/wavefunctions/ccsdg"
    if path not in f:
        raise ValueError("Selected CCSDG export requires /result/wavefunctions/ccsdg in the checkpoint.")
    group = f[path]

    def read_int(label: str) -> int:
        if label not in group:
            raise ValueError(f"CCSDG checkpoint is missing {label}.")
        return int(np.asarray(group[label][:]).reshape(-1)[0])

    def read_real(label: str) -> float:
        if label not in group:
            raise ValueError(f"CCSDG checkpoint is missing {label}.")
        return float(np.asarray(group[label][:], dtype=np.float64).reshape(-1)[0])

    if read_int("active") != 1:
        raise ValueError("Checkpoint CCSDG density handoff is not active for this run.")
    if _h5_string(group["density_kind"]) != "CCSDG_LAMBDA_UNRELAXED":
        raise ValueError("CCSDG checkpoint density kind is not CCSDG_LAMBDA_UNRELAXED.")
    if _h5_string(group["density_basis"]) not in (
        "DIRAC Kramers-spinor MO basis (quaternion-expanded)",
        "DIRAC Kramers-spinor MO basis  (quaternion-expanded)",
    ):
        raise ValueError("CCSDG checkpoint basis is not the supported Kramers-spinor MO basis.")
    if _h5_string(group["orbital_order"]) != (
        "DIRAC MO order: irrep-major Kramers pairs; unbarred then barred spinors per pair"
    ):
        raise ValueError("CCSDG checkpoint orbital order is unknown.")

    n_mo = read_int("n_mo")
    n_spinors = read_int("n_spinors")
    nz = read_int("nz")
    n_fsym_density = read_int("n_fsym")
    n_po_density = read_int("n_positronic")
    n_electrons = read_int("n_electrons_reference")
    n_open_shells = read_int("n_open_shells")
    if n_mo != n_mo_total or n_spinors != 2 * n_mo or nz not in (1, 2, 4):
        raise ValueError("CCSDG density dimensions do not match the quaternion MO basis.")
    if n_fsym_density != n_fsym or n_po_density != n_positronic_orbitals:
        raise ValueError("CCSDG density symmetry or positronic dimensions do not match the MO basis.")
    if n_open_shells != 0:
        raise ValueError("CCSDG WFX export currently supports closed-shell references only.")
    if "n_mo_per_irrep" not in group:
        raise ValueError("CCSDG checkpoint is missing its per-irrep orbital dimensions.")
    n_mo_saved = np.asarray(group["n_mo_per_irrep"][:], dtype=int)
    if not np.array_equal(n_mo_saved, np.asarray(n_mo_per_irrep[:n_fsym], dtype=int)):
        raise ValueError("CCSDG density and orbital basis use different irrep dimensions.")

    amp_converged = read_int("amplitude_converged")
    lambda_converged = read_int("lambda_converged")
    amp_rms = read_real("amplitude_rms")
    amp_tol = read_real("amplitude_tolerance")
    lambda_rms = read_real("lambda_rms")
    lambda_tol = read_real("lambda_tolerance")
    amp_iterations = read_int("amplitude_iterations")
    lambda_iterations = read_int("lambda_iterations")
    if amp_converged != 1 or lambda_converged != 1:
        raise ValueError("CCSD amplitudes or Lambda equations did not converge.")
    if amp_iterations < 0 or lambda_iterations < 0:
        raise ValueError("CCSD amplitude or Lambda iteration metadata is invalid.")
    residuals = np.asarray([amp_rms, amp_tol, lambda_rms, lambda_tol], dtype=np.float64)
    if (not np.all(np.isfinite(residuals)) or amp_tol <= 0.0 or lambda_tol <= 0.0
            or amp_rms < 0.0 or lambda_rms < 0.0 or amp_rms > amp_tol or lambda_rms > lambda_tol):
        raise ValueError("CCSD amplitude or Lambda residual exceeds its recorded tolerance.")

    if "mo_index_C1" not in mo_grp:
        raise ValueError("C1 orbitals lack the explicit mo_index_C1 map needed for CCSDG density placement.")
    mo_map = np.asarray(mo_grp["mo_index_C1"][:], dtype=np.int64)
    if (mo_map.shape != (n_mo_total,) or np.any(mo_map < 1) or np.any(mo_map > n_mo_total)
            or np.unique(mo_map).size != n_mo_total):
        raise ValueError("C1 mo_index_C1 is not a 1-based permutation of the DIRAC MO basis.")

    for name in ("rdm_re", "rdm_im"):
        if name not in group:
            raise ValueError(f"CCSDG checkpoint is missing the {name} spinor 1-RDM.")
    rdm_re = np.asarray(group["rdm_re"][:], dtype=np.float64)
    rdm_im = np.asarray(group["rdm_im"][:], dtype=np.float64)
    expected_size = n_spinors * n_spinors
    if rdm_re.size != expected_size or rdm_im.size != expected_size:
        raise ValueError("CCSDG spinor 1-RDM array dimensions are inconsistent.")
    rdm = (rdm_re + 1j * rdm_im).reshape((n_spinors, n_spinors), order="C")
    if not np.all(np.isfinite(rdm)):
        raise ValueError("CCSDG spinor 1-RDM contains a non-finite value.")
    hermiticity_error = float(np.max(np.abs(rdm - rdm.conj().T)))
    saved_hermiticity_error = read_real("hermiticity_residual")
    if (not math.isfinite(saved_hermiticity_error) or saved_hermiticity_error < 0.0
            or saved_hermiticity_error > 1.0e-12 or hermiticity_error > 1.0e-12):
        raise ValueError("CCSDG spinor 1-RDM fails its recorded Hermiticity check.")

    trace_value = float(np.trace(rdm).real)
    trace_saved = read_real("electron_count")
    trace_error_saved = read_real("electron_count_error")
    if abs(trace_value - trace_saved) > 1.0e-9:
        raise ValueError("CCSDG spinor 1-RDM trace disagrees with its recorded electron count.")
    if abs(trace_error_saved - (trace_value - n_electrons)) > 1.0e-9:
        raise ValueError("CCSDG electron-count error disagrees with the checkpoint provenance.")
    if abs(trace_value - n_electrons) > 1.0e-6:
        raise ValueError("CCSDG spinor 1-RDM trace differs from the reference electron count.")

    if (electron_mask.shape != (n_mo_total,)
            or np.count_nonzero(~electron_mask) != n_positronic_orbitals):
        raise ValueError("C1 positronic orbital selection disagrees with the CCSDG handoff.")
    source_pairs = mo_map[electron_mask] - 1
    spinor_indices = np.column_stack((2 * source_pairs, 2 * source_pairs + 1)).reshape(-1)
    electron_rdm = rdm[np.ix_(spinor_indices, spinor_indices)]
    positronic_pairs = mo_map[~electron_mask] - 1
    positronic_indices = np.column_stack((2 * positronic_pairs, 2 * positronic_pairs + 1)).reshape(-1)
    if len(positronic_indices):
        electron_positronic = rdm[np.ix_(spinor_indices, positronic_indices)]
        positronic_block = rdm[np.ix_(positronic_indices, positronic_indices)]
        if (np.max(np.abs(electron_positronic)) > 1.0e-12
                or np.max(np.abs(positronic_block)) > 1.0e-12):
            raise ValueError("CCSDG 1-RDM contains unsupported positronic density or electron-positron coupling.")
    if abs(float(np.trace(electron_rdm).real) - n_electrons) > 1.0e-6:
        raise ValueError("CCSDG electron-space 1-RDM trace is inconsistent after C1 orbital mapping.")
    natural_spinor_occupations = np.linalg.eigvalsh(electron_rdm)
    if (not np.all(np.isfinite(natural_spinor_occupations))
            or natural_spinor_occupations[0] < -1.0e-8
            or natural_spinor_occupations[-1] > 1.0 + 1.0e-8):
        raise ValueError("CCSDG spinor 1-RDM has unsupported signed or out-of-range natural occupations.")

    return {
        "rdm": electron_rdm,
        "n_electrons_reference": n_electrons,
        "n_open_shells": n_open_shells,
        "electron_count": trace_value,
        "amplitude_rms": amp_rms,
        "amplitude_tolerance": amp_tol,
        "lambda_rms": lambda_rms,
        "lambda_tolerance": lambda_tol,
        "amplitude_iterations": amp_iterations,
        "lambda_iterations": lambda_iterations,
        "hermiticity_error": hermiticity_error,
        "natural_spinor_occupation_min": float(natural_spinor_occupations[0]),
        "natural_spinor_occupation_max": float(natural_spinor_occupations[-1]),
        "n_mo": n_mo,
        "n_fsym": n_fsym_density,
        "n_positronic": n_po_density,
        "c1_column_to_native_mo": mo_map.tolist(),
        "nz": nz,
    }


def _read_neo_basis_shell_archive(f: h5py.File) -> Optional[Dict[str, np.ndarray]]:
    """Return validated native NEO shell records in the AIM archive convention."""
    path = "result/wavefunctions/neo"
    if path not in f:
        return None
    neo = f[path]
    if "active" not in neo:
        return None
    active = np.asarray(neo["active"][()]).reshape(-1)
    if active.size != 1 or int(active[0]) != 1:
        return None
    required = (
        "dimensions", "centers", "mass", "charge", "shell_species", "shell_centers",
        "shell_angular", "shell_group", "shell_cartesian",
        "shell_coefficients_are_normalized", "shell_nprim", "exponents", "contractions",
    )
    if any(name not in neo for name in required):
        return None

    dimensions = np.asarray(neo["dimensions"][:], dtype=np.int32)
    centers_native = np.asarray(neo["centers"][:], dtype=np.int32)
    masses = np.asarray(neo["mass"][:], dtype=np.float64)
    charges = np.asarray(neo["charge"][:], dtype=np.float64)
    species_one = np.asarray(neo["shell_species"][:], dtype=np.int32)
    shell_centers_one = np.asarray(neo["shell_centers"][:], dtype=np.int32)
    angular = np.asarray(neo["shell_angular"][:], dtype=np.int32)
    group = np.asarray(neo["shell_group"][:], dtype=np.int32)
    cart = np.asarray(neo["shell_cartesian"][:], dtype=np.int32)
    normalized = np.asarray(neo["shell_coefficients_are_normalized"][:], dtype=np.int32)
    nprim = np.asarray(neo["shell_nprim"][:], dtype=np.int32)
    exponents = np.asarray(neo["exponents"][:], dtype=np.float64)
    coefficients = np.asarray(neo["contractions"][:], dtype=np.float64)

    n_species = int(dimensions.size)
    n_shells = int(species_one.size)
    if (n_species <= 1 or centers_native.shape != (n_species,) or masses.shape != (n_species,) or
            charges.shape != (n_species,) or n_shells <= 0 or
            any(arr.shape != (n_shells,) for arr in
                (shell_centers_one, angular, group, cart, normalized, nprim))):
        raise ValueError("invalid active NEO shell archive dimensions")
    if (np.any(dimensions <= 0) or centers_native[0] != 0 or masses[0] != 1.0 or charges[0] >= 0.0 or
            np.any(centers_native[1:] <= 0) or np.any(masses[1:] <= 0.0) or
            np.any(charges[1:] <= 0.0)):
        raise ValueError("invalid active NEO species metadata")
    if (np.any(species_one < 1) or np.any(species_one > n_species) or
            np.any(shell_centers_one < 1) or np.any(angular < 0) or
            np.any(group < 0) or np.any((cart != 0) & (cart != 1)) or
            np.any((normalized != 0) & (normalized != 1)) or np.any(nprim <= 0)):
        raise ValueError("invalid active NEO shell record")
    expected_primitives = int(np.sum(nprim, dtype=np.int64))
    if (exponents.shape != (expected_primitives,) or coefficients.shape != (expected_primitives,) or
            not np.all(np.isfinite(exponents)) or np.any(exponents <= 0.0) or
            not np.all(np.isfinite(coefficients))):
        raise ValueError("invalid active NEO shell primitive arrays")
    for idx, species in enumerate(species_one):
        s = int(species) - 1
        if s > 0 and shell_centers_one[idx] != centers_native[s]:
            raise ValueError("NEO quantum shell center does not match its species center")

    offsets = np.empty(n_shells + 1, dtype=np.int32)
    offsets[0] = 0
    offsets[1:] = np.cumsum(nprim, dtype=np.int64).astype(np.int32)
    return {
        "n_species": np.asarray([n_species], dtype=np.int32),
        "species_center_index": np.where(centers_native == 0, -1, centers_native - 1).astype(np.int32),
        "species_mass_me": masses,
        "species_charge": charges,
        "species_index": species_one - 1,
        "center_index": shell_centers_one - 1,
        "angular_momentum": angular,
        "is_cartesian": cart,
        "group_index": group,
        "coefficients_are_normalized": normalized,
        "primitive_offsets": offsets,
        "exponents": exponents,
        "contraction_coefficients": coefficients,
        "n_shell_records": np.asarray([n_shells], dtype=np.int32),
        "n_primitives": np.asarray([expected_primitives], dtype=np.int32),
    }


def _append_neo_basis_shell_archive(out_lines: List[str], archive: Dict[str, np.ndarray]) -> None:
    w = out_lines.append
    n_species = int(archive["n_species"][0])
    n_shells = int(archive["n_shell_records"][0])
    n_primitives = int(archive["n_primitives"][0])
    species_center = np.asarray(archive["species_center_index"], dtype=np.int32)
    w("<AIM NEO Species Basis Shell Archive>")
    w("<Species Count>")
    w(f" {n_species}")
    w("</Species Count>")
    w("<Species Records>")
    for s in range(n_species):
        center_one = 0 if species_center[s] < 0 else int(species_center[s]) + 1
        w(f" {s} {center_one} {archive['species_mass_me'][s]:.16E} {archive['species_charge'][s]:.16E}")
    w("</Species Records>")
    w("<Shell Record Count>")
    w(f" {n_shells}")
    w("</Shell Record Count>")
    w("<Primitive Count>")
    w(f" {n_primitives}")
    w("</Primitive Count>")
    w("<Shell Records>")
    for i in range(n_shells):
        nprim = int(archive["primitive_offsets"][i + 1] - archive["primitive_offsets"][i])
        w(f" {int(archive['species_index'][i])} {int(archive['center_index'][i]) + 1} "
          f"{int(archive['angular_momentum'][i])} {int(archive['is_cartesian'][i])} "
          f"{int(archive['group_index'][i])} {int(archive['coefficients_are_normalized'][i])} {nprim}")
    w("</Shell Records>")
    w("<Primitive Offsets>")
    for first in range(0, n_shells + 1, 8):
        w(" " + " ".join(str(int(x)) for x in archive["primitive_offsets"][first:first + 8]))
    w("</Primitive Offsets>")
    for tag, key in (("Primitive Exponents", "exponents"),
                     ("Contraction Coefficients", "contraction_coefficients")):
        w(f"<{tag}>")
        values = np.asarray(archive[key], dtype=np.float64)
        for first in range(0, len(values), 5):
            w(" " + " ".join(f"{float(x):.16E}" for x in values[first:first + 5]))
        w(f"</{tag}>")
    w("</AIM NEO Species Basis Shell Archive>")


# ---------------------------------------------------------------------------
# NEO (nuclear-electronic Hartree-Fock) states: electrons plus quantum nuclei
# ---------------------------------------------------------------------------
# The driver (src/neo/neo.cpp, neo_export.cpp) stores the state of /result/wavefunctions/neo as
# unnormalized Cartesian primitives under /result/wavefunctions/neo/aim, after checking that they
# reproduce its overlap matrices. This section only formats them. Conventions of the file:
#   * Levy-Leblond electrons: scalar natural orbitals of the spin-summed density, no relativistic
#     block (a nonrelativistic density, Gamma_MC with the nuclear species);
#   * X2C electrons: scalar natural orbitals of the two-component PICTURE density (renormalized
#     large components, not psi^+ psi of the lifted spinors), with <Relativistic Hamiltonian> X2C;
#   * Dirac-Coulomb electrons: occupied Kramers-paired spinors with large and restricted-balance
#     small components, so that J^0 = psi^+ psi is evaluated from the file;
#   * every quantum nucleus is a <Quantum Species> with its spin-summed primitive 1-RDM
#     (particle counting). The nuclear center of a quantum hydrogen is listed among the nuclei with
#     its charge, as in the multicomponent files of the other hosts.
_NEO_PICTURE_NAMES = {1: "nonrelativistic density", 2: "Dirac-picture J0", 3: "2c-picture density"}
_NEO_ISOTOPES = (("H", 1836.15267343), ("D", 3670.48296788), ("T", 5496.92153573))


def _neo_aim_array(group: h5py.Group, name: str, dtype: Any, required: bool = True) -> np.ndarray:
    if name not in group:
        if required:
            raise ValueError(f"NEO AIM arrays: dataset '{name}' is missing from {group.name}")
        return np.zeros(0, dtype=dtype)
    return np.asarray(group[name][:], dtype=dtype).reshape(-1)


def _read_neo_aim_state(f: h5py.File) -> Optional[Dict[str, Any]]:
    """The exported primitive representation of an active NEO state, or None for any other checkpoint."""
    root = "result/wavefunctions/neo"
    if root not in f or "active" not in f[root]:
        return None
    if int(np.asarray(f[root]["active"][()]).reshape(-1)[0]) != 1:
        return None
    if "aim" not in f[root]:
        raise ValueError("The NEO state has no /aim group: it was written by a driver without the AIM export.")
    g = f[root + "/aim"]
    if int(np.asarray(g["active"][()]).reshape(-1)[0]) != 1:
        raise ValueError("The NEO AIM arrays are inactive: the driver reported 'AIM export skipped' in its output.")
    neo = f[root]
    st: Dict[str, Any] = {
        "mode": int(_neo_aim_array(g, "mode", np.int64)[0]),
        "picture": int(_neo_aim_array(g, "electron_picture", np.int64)[0]),
        "n_electrons": float(_neo_aim_array(g, "electron_count", np.float64)[0]),
        "n_species": int(_neo_aim_array(g, "n_species", np.int64)[0]),
        "energy": float(_neo_aim_array(neo, "energy", np.float64)[0]),
        "c_au": float(_neo_aim_array(neo, "speed_of_light", np.float64)[0]),
        "mass": _neo_aim_array(neo, "mass", np.float64),
        "centers": _neo_aim_array(neo, "centers", np.int64),
        "check_max_error": float(_neo_aim_array(g, "check_max_error", np.float64)[0]),
        "xyz": _neo_aim_array(g, "nuclear_xyz", np.float64).reshape(-1, 3),
        "charge": _neo_aim_array(g, "nuclear_charge", np.float64),
        "large_center": _neo_aim_array(g, "electron_large_prim_center", np.int64),
        "large_lxyz": _neo_aim_array(g, "electron_large_prim_lxyz", np.int64).reshape(-1, 3),
        "large_alpha": _neo_aim_array(g, "electron_large_prim_alpha", np.float64),
    }
    n_sp = st["n_species"]
    if st["mass"].size != n_sp or st["centers"].size != n_sp or st["xyz"].shape[0] != st["charge"].size:
        raise ValueError("NEO AIM arrays: inconsistent species or center counts")
    if st["mode"] == 4:
        st.update(
            small_center=_neo_aim_array(g, "electron_small_prim_center", np.int64),
            small_lxyz=_neo_aim_array(g, "electron_small_prim_lxyz", np.int64).reshape(-1, 3),
            small_alpha=_neo_aim_array(g, "electron_small_prim_alpha", np.float64),
            occupation=_neo_aim_array(g, "electron_spinor_occupation", np.float64),
            pair=_neo_aim_array(g, "electron_spinor_pair", np.int64),
            partner=_neo_aim_array(g, "electron_spinor_partner", np.int64),
        )
        n_spin = st["occupation"].size
        st["spinor_large"] = _neo_aim_array(g, "electron_spinor_large", np.float64).reshape(n_spin, -1, 4)
        st["spinor_small"] = _neo_aim_array(g, "electron_spinor_small", np.float64).reshape(n_spin, -1, 4)
    else:
        st.update(
            no_occupation=_neo_aim_array(g, "electron_no_occupation", np.float64),
            no_coefficient=_neo_aim_array(g, "electron_no_coefficient", np.float64),
        )
        st["no_coefficient"] = st["no_coefficient"].reshape(st["no_occupation"].size, -1)
    counts = _neo_aim_array(g, "species_prim_count", np.int64, required=n_sp > 1)
    species: List[Dict[str, Any]] = []
    first = 0
    rdm_first = 0
    center = _neo_aim_array(g, "species_prim_center", np.int64, required=n_sp > 1)
    lxyz = _neo_aim_array(g, "species_prim_lxyz", np.int64, required=n_sp > 1).reshape(-1, 3)
    pxyz = _neo_aim_array(g, "species_prim_xyz", np.float64, required=n_sp > 1).reshape(-1, 3)
    alpha = _neo_aim_array(g, "species_prim_alpha", np.float64, required=n_sp > 1)
    rdm = _neo_aim_array(g, "species_rdm1", np.float64, required=n_sp > 1)
    count = _neo_aim_array(g, "species_particle_count", np.float64, required=n_sp > 1)
    if counts.size != n_sp - 1:
        raise ValueError("NEO AIM arrays: species primitive counts do not match the species count")
    for k, npr in enumerate(counts):
        npr = int(npr)
        species.append(
            {
                "mass": float(st["mass"][k + 1]),
                "center_index": int(st["centers"][k + 1]),
                "count": float(count[k]),
                "center": center[first : first + npr],
                "lxyz": lxyz[first : first + npr],
                "xyz": pxyz[first : first + npr],
                "alpha": alpha[first : first + npr],
                "rdm1": rdm[rdm_first : rdm_first + npr * npr].reshape(npr, npr),
            }
        )
        first += npr
        rdm_first += npr * npr
    st["species"] = species
    names: List[str] = []
    if "input/molecule/symbols" in f and len(f["input/molecule/symbols"]) == st["charge"].size:
        names = [
            (x.decode("utf-8", errors="replace") if isinstance(x, (bytes, np.bytes_)) else str(x)).strip()
            for x in f["input/molecule/symbols"][:]
        ]
    if not names:
        names = [ATOMIC_SYMBOLS.get(int(round(z)), "X") for z in st["charge"]]
    st["names"] = [f"{nm}{i + 1}" for i, nm in enumerate(names)]
    st["atomic_numbers"] = [int(round(z)) for z in st["charge"]]
    return st


def _neo_types(lxyz: np.ndarray) -> np.ndarray:
    try:
        return np.asarray([LMN_TO_WFX_TYPE[(int(a), int(b), int(c))] for a, b, c in lxyz], dtype=np.int64)
    except KeyError as exc:
        raise ValueError(f"NEO export: Cartesian powers {exc} are beyond the WFX primitive table") from None


def _neo_species_labels(species: List[Dict[str, Any]]) -> List[str]:
    labels: List[str] = []
    for k, sp in enumerate(species):
        base = "Q%d" % (k + 1)
        for symbol, mass in _NEO_ISOTOPES:
            if abs(sp["mass"] - mass) < 1e-3 * mass:
                base = symbol
                break
        label = base
        n = 1
        while label in labels:
            n += 1
            label = f"{base}_{n}"
        labels.append(label)
    return labels


def _neo_lines(st: Dict[str, Any], title: str) -> List[str]:
    out: List[str] = []
    w = out.append

    def f17(x: float) -> str:
        return f"{float(x):.17e}"

    n_nuc = st["xyz"].shape[0]
    n_e = st["n_electrons"]
    n_e_int = int(round(n_e))
    n_alpha = (n_e_int + 1) // 2
    w("<AIM Extended WFX Version>")
    w(" AIM-WFX-3.0  DIRAC")
    w("</AIM Extended WFX Version>")
    w("<PGA Extended WFX Version>")
    w(" PGA-WFX-2.0  DIRAC")
    w("</PGA Extended WFX Version>")
    w("<Title>")
    w(" " + title)
    w("</Title>")
    w("<Keywords>")
    w(" GTO")
    w("</Keywords>")
    w("<Model>")
    w(" NEO-HF " + {1: "LEVY-LEBLOND", 2: "X2C", 4: "4C-DC"}[st["mode"]])
    w("</Model>")
    w("<Number of Nuclei>")
    w(f" {n_nuc}")
    w("</Number of Nuclei>")
    w("<Number of Primitives>")
    w(f" {st['large_alpha'].size}")
    w("</Number of Primitives>")
    if st["mode"] != 4:
        w("<Number of Occupied Molecular Orbitals>")
        w(f" {st['no_occupation'].size}")
        w("</Number of Occupied Molecular Orbitals>")
    w("<Number of Perturbations>")
    w(" 0")
    w("</Number of Perturbations>")
    w("<Net Charge>")
    w(f" {float(np.sum(st['charge'])) - n_e:.1f}")
    w("</Net Charge>")
    w("<Number of Electrons>")
    w(f" {n_e_int}")
    w("</Number of Electrons>")
    w("<Number of Alpha Electrons>")
    w(f" {n_alpha}")
    w("</Number of Alpha Electrons>")
    w("<Number of Beta Electrons>")
    w(f" {n_e_int - n_alpha}")
    w("</Number of Beta Electrons>")
    w("<Electronic Spin Multiplicity>")
    w(f" {n_alpha - (n_e_int - n_alpha) + 1}")
    w("</Electronic Spin Multiplicity>")
    w("<Nuclear Names>")
    for nm in st["names"]:
        w(f" {nm}")
    w("</Nuclear Names>")
    w("<Atomic Numbers>")
    for z in st["atomic_numbers"]:
        w(f" {z}")
    w("</Atomic Numbers>")
    w("<Nuclear Charges>")
    for z in st["charge"]:
        w(" " + f17(z))
    w("</Nuclear Charges>")
    w("<Nuclear Cartesian Coordinates>")
    for xyz in st["xyz"]:
        w(" " + " ".join(f17(v) for v in xyz))
    w("</Nuclear Cartesian Coordinates>")
    w("<Primitive Centers>")
    w(fmt_ints_5(st["large_center"]))
    w("</Primitive Centers>")
    w("<Primitive Types>")
    w(fmt_ints_5(_neo_types(st["large_lxyz"])))
    w("</Primitive Types>")
    w("<Primitive Exponents>")
    w(fmt_floats_5(st["large_alpha"], decimals=16))
    w("</Primitive Exponents>")
    if st["mode"] != 4:
        w("<Molecular Orbital Occupation Numbers>")
        w(fmt_floats_5(st["no_occupation"]))
        w("</Molecular Orbital Occupation Numbers>")
        w("<Molecular Orbital Energies>")
        w(fmt_floats_5(np.zeros(st["no_occupation"].size)))
        w("</Molecular Orbital Energies>")
        w("<Molecular Orbital Spin Types>")
        for _ in range(st["no_occupation"].size):
            w(" Alpha and Beta")
        w("</Molecular Orbital Spin Types>")
        w("<Molecular Orbital Primitive Coefficients>")
        for k, coefficients in enumerate(st["no_coefficient"], start=1):
            w("<MO Number>")
            w(f" {k}")
            w("</MO Number>")
            w(fmt_floats_5(coefficients, decimals=16))
        w("</Molecular Orbital Primitive Coefficients>")
    if st["mode"] == 2:
        w("<Relativistic 4c and X2C Spinor Blocks>")
        w("<Relativistic Hamiltonian>")
        w(f" X2C  {st['c_au']:22.15E}")
        w("</Relativistic Hamiltonian>")
        w("</Relativistic 4c and X2C Spinor Blocks>")
    if st["mode"] == 4:
        n_sp = st["occupation"].size
        w("<Relativistic 4c and X2C Spinor Blocks>")
        w("<Relativistic Hamiltonian>")
        w(f" 4C-DC  {st['c_au']:22.15E}")
        w("</Relativistic Hamiltonian>")
        w("<Nuclear Charge Distribution>")
        w(" POINT")
        w("</Nuclear Charge Distribution>")
        w("<Nuclear Gaussian Exponents>")
        w(fmt_floats_5(np.zeros(n_nuc), decimals=16))
        w("</Nuclear Gaussian Exponents>")
        w("<Kramers Symmetry Mode>")
        w(" KR")
        w("</Kramers Symmetry Mode>")
        w("<Small Component Primitive Count>")
        w(f" {st['small_alpha'].size}")
        w("</Small Component Primitive Count>")
        w("<Small Component Primitive Centers>")
        w(fmt_ints_5(st["small_center"]))
        w("</Small Component Primitive Centers>")
        w("<Small Component Primitive Types>")
        w(fmt_ints_5(_neo_types(st["small_lxyz"])))
        w("</Small Component Primitive Types>")
        w("<Small Component Primitive Exponents>")
        w(fmt_floats_5(st["small_alpha"], decimals=16))
        w("</Small Component Primitive Exponents>")
        w("<Kramers Spinor Count>")
        w(f" {n_sp}")
        w("</Kramers Spinor Count>")
        w("<Kramers Pair Spinor Count>")
        w(f" {n_sp // 2}")
        w("</Kramers Pair Spinor Count>")
        w("<Quaternion Kramers Spinor Basis>")
        for j in range(n_sp):
            w("<Spinor Number>")
            w(f" {j + 1}")
            w("</Spinor Number>")
            w(f" {int(st['pair'][j])} {int(st['partner'][j]):+d} UNAVAILABLE {st['occupation'][j]:.16e} 0")
            w("<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>")
            for row in st["spinor_large"][j]:
                w(" " + " ".join(f"{v:22.15E}" for v in row))
            w("</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>")
            w("<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>")
            for row in st["spinor_small"][j]:
                w(" " + " ".join(f"{v:22.15E}" for v in row))
            w("</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>")
        w("</Quaternion Kramers Spinor Basis>")
        w("</Relativistic 4c and X2C Spinor Blocks>")
    # quantum nuclei
    labels = _neo_species_labels(st["species"])
    w("<Non-BO Quantum Species>")
    w("<Number of Quantum Species>")
    w(f" {len(st['species'])}")
    w("</Number of Quantum Species>")
    w("<Coordinate Frame>")
    w(" lab_pinned")
    w("</Coordinate Frame>")
    w("<RDM Normalization>")
    w(" PARTICLE_COUNTING")
    w("</RDM Normalization>")
    for sp, label in zip(st["species"], labels):
        npr = sp["alpha"].size
        w("<Quantum Species>")
        w("<Species Symbol>")
        w(f" {label}")
        w("</Species Symbol>")
        w("<Species Mass Me>")
        w(" " + f17(sp["mass"]))
        w("</Species Mass Me>")
        w("<Species Charge>")
        w(" 1.0")
        w("</Species Charge>")
        w("<Species Spin>")
        w(" 0.5")
        w("</Species Spin>")
        w("<Species Statistics>")
        w(" FERMION")
        w("</Species Statistics>")
        w("<Species Particle Count>")
        w(" " + f17(sp["count"]))
        w("</Species Particle Count>")
        w("<Species Number of Primitives>")
        w(f" {npr}")
        w("</Species Number of Primitives>")
        w("<Species Primitive Centers>")
        for xyz in sp["xyz"]:
            w(" " + " ".join(f17(v) for v in xyz))
        w("</Species Primitive Centers>")
        w("<Species Primitive Types>")
        w(fmt_ints_5(_neo_types(sp["lxyz"])))
        w("</Species Primitive Types>")
        w("<Species Primitive Exponents>")
        w(fmt_floats_5(sp["alpha"], decimals=16))
        w("</Species Primitive Exponents>")
        w("<Species Primitive Exponents Lx Ly Lz>")
        w(fmt_ints_5(sp["lxyz"].reshape(-1)))
        w("</Species Primitive Exponents Lx Ly Lz>")
        w("<Species Primitive 1-RDM>")
        w(fmt_floats_5(sp["rdm1"].reshape(-1), decimals=16))
        w("</Species Primitive 1-RDM>")
        w("</Quantum Species>")
    w("</Non-BO Quantum Species>")
    return out


def convert_neo_state_to_wfx(f: h5py.File, st: Dict[str, Any], wfx_path: str, archive: Optional[Dict[str, Any]],
                             summary_json_path: Optional[str]) -> Dict[str, Any]:
    """Write the WFX of an active NEO state; returns the summary of convert_dirac_to_expanded_wfx."""
    labels = _neo_species_labels(st["species"])
    count, ortho, nuclear = _neo_independent_check(st)
    if abs(count - st["n_electrons"]) > 1e-8 or ortho > 1e-8 or nuclear > 1e-8:
        raise ValueError(
            f"NEO export check failed: electrons {count:.12f} (expected {st['n_electrons']:.0f}), "
            f"orthonormality {ortho:.2e}, nuclear counts {nuclear:.2e}"
        )
    title = (
        f"DIRAC NEO-HF, {ham_name(st)} electrons ({_NEO_PICTURE_NAMES[st['picture']]}), quantum nuclei "
        f"{' '.join(labels)}; E(total) = {st['energy']:.12f} Eh"
    )
    lines = _neo_lines(st, title)
    if archive is not None:
        # the descriptive shell archive of the maintainer's export, before the species and state blocks
        shell: List[str] = []
        _append_neo_basis_shell_archive(shell, archive)
        at = lines.index("<Title>")
        lines[at:at] = shell
    lines.append("<End of WFX File>")
    out_dir = os.path.dirname(os.path.abspath(wfx_path))
    os.makedirs(out_dir, exist_ok=True)
    with open(wfx_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    summary = {
        "wfx_path": wfx_path,
        "hamiltonian": {1: "LEVY-LEBLOND", 2: "X2C", 4: "4C-DC"}[st["mode"]],
        "neo_electron_picture": _NEO_PICTURE_NAMES[st["picture"]],
        "neo_speed_of_light_au": st["c_au"],
        "neo_energy_hartree": st["energy"],
        "neo_quantum_species": labels,
        "neo_export_max_check_error": st["check_max_error"],
        "n_prim_large": int(st["large_alpha"].size),
        "n_prim_small": int(st["small_alpha"].size) if st["mode"] == 4 else 0,
        "integrated_psi_dag_psi": count,
        "electron_count_error": abs(count - st["n_electrons"]),
        "neo_orthonormality_error": ortho,
        "neo_nuclear_count_error": nuclear,
    }
    if summary_json_path:
        os.makedirs(os.path.dirname(os.path.abspath(summary_json_path)), exist_ok=True)
        with open(summary_json_path, "w", encoding="utf-8") as fj:
            json.dump(summary, fj, indent=2)
    return summary


def ham_name(st: Dict[str, Any]) -> str:
    return {1: "Levy-Leblond", 2: "X2C", 4: "Dirac-Coulomb"}[st["mode"]]


def _neo_independent_check(st: Dict[str, Any]) -> Tuple[float, float, float]:
    """Electron count, orthonormality error and nuclear counts from the stored arrays, with the analytic
    primitive overlaps of this module (the driver checked the same quantities with its own)."""
    xyz = st["xyz"]
    sl = compute_raw_primitive_overlap(xyz[st["large_center"] - 1], st["large_lxyz"], st["large_alpha"])
    if st["mode"] == 4:
        ss = compute_raw_primitive_overlap(xyz[st["small_center"] - 1], st["small_lxyz"], st["small_alpha"])
        lu = st["spinor_large"][:, :, 0] + 1j * st["spinor_large"][:, :, 1]
        ld = st["spinor_large"][:, :, 2] + 1j * st["spinor_large"][:, :, 3]
        su = st["spinor_small"][:, :, 0] + 1j * st["spinor_small"][:, :, 1]
        sd = st["spinor_small"][:, :, 2] + 1j * st["spinor_small"][:, :, 3]
        gram = (np.conj(lu) @ sl @ lu.T + np.conj(ld) @ sl @ ld.T + np.conj(su) @ ss @ su.T + np.conj(sd) @ ss @ sd.T)
        count = float(np.real(np.sum(st["occupation"] * np.real(np.diag(gram)))))
        ortho = float(np.max(np.abs(gram - np.eye(gram.shape[0]))))
    else:
        c = st["no_coefficient"]
        gram = c @ sl @ c.T
        count = float(np.sum(st["no_occupation"] * np.diag(gram)))
        ortho = float(np.max(np.abs(gram - np.eye(gram.shape[0]))))
    nuclear = 0.0
    for sp in st["species"]:
        s_sp = compute_raw_primitive_overlap(sp["xyz"], sp["lxyz"], sp["alpha"])
        nuclear = max(nuclear, abs(float(np.sum(sp["rdm1"] * s_sp)) - sp["count"]))
    return count, ortho, nuclear


def convert_dirac_to_expanded_wfx(
    h5_path: str,
    wfx_path: str,
    out_path: Optional[str] = None,
    meta_path: Optional[str] = None,
    section: str = "scf",
    summary_json_path: Optional[str] = None,
    state_root: Optional[int] = None,
    state_symmetry: Optional[int] = None,
    wfx_h5_path: Optional[str] = None,
    neo_shell_archive: bool = False,
) -> Dict[str, Any]:
    is_krci_gascip = section == "krci-gascip"
    is_mp2_unrelaxed = section == "mp2-unrelaxed"
    is_ccsdg = section == "ccsdg"
    if is_krci_gascip and (state_root is None or state_symmetry is None):
        raise ValueError("--section krci-gascip requires both --state-root and --state-symmetry.")
    if not is_krci_gascip and (state_root is not None or state_symmetry is not None):
        raise ValueError("--state-root and --state-symmetry are supported only with --section krci-gascip.")
    meta = parse_pga_meta(meta_path)
    out_info = parse_dirac_output(out_path)
    krmc_natural = read_single_krmc_state(out_path) if section == "krmc-natural" else None
    krci_gascip: Optional[Dict[str, Any]] = None
    mp2_unrelaxed: Optional[Dict[str, Any]] = None
    ccsdg_data: Optional[Dict[str, Any]] = None
    neo_basis_archive: Optional[Dict[str, Any]] = None

    with h5py.File(h5_path, "r") as f:
        neo_basis_archive = _read_neo_basis_shell_archive(f)
        neo_state = _read_neo_aim_state(f)
        if neo_state is not None:
            # The descriptive shell archive repeats the standard tag <Primitive Exponents> inside its own block, which
            # aim refuses as a duplicated block, so a NEO file carries it only when asked for.
            summary = convert_neo_state_to_wfx(
                f, neo_state, wfx_path, neo_basis_archive if neo_shell_archive else None, summary_json_path
            )
            if wfx_h5_path:
                # The writer below has no /multicomponent group: an AIM HDF5 file written here would read as an
                # electronic-only state. aim writes it from the .wfx, with the quantum species.
                summary["neo_aimh5"] = "not written"
                print(
                    f"  [PGA-WFX-2.0] NEO state: {wfx_h5_path} is not written by this converter (it has no quantum "
                    f"species); run `aim convert {wfx_path} {wfx_h5_path}`",
                    file=sys.stderr,
                )
            return summary
        inp_lines: List[str] = []
        if "input/dirac_inp" in f:
            inp_lines = [
                x.decode("utf-8", errors="replace") if isinstance(x, (bytes, np.bytes_)) else str(x)
                for x in f["input/dirac_inp"][:]
            ]
        ham_fb, mod_fb, ef_fb, bf_fb = parse_inp_lines_for_ham_and_fields(inp_lines)
        c_fb = parse_inp_cvalue(inp_lines)

        ham_str = meta.get("HAMILTONIAN", ham_fb)
        model_str = meta.get("MODEL", mod_fb)
        c_au = float(meta.get("C_AU", out_info.get("c_au", c_fb if c_fb is not None else 137.035999177)))
        xtang = float(meta.get("XTANG", out_info.get("xtang", 0.529177210903)))
        efield = list(meta.get("EFIELD", ef_fb))
        bfield = list(meta.get("BFIELD", bf_fb))
        em_fb = parse_inp_lines_for_em_meta(inp_lines, c_au)
        vec_pot = list(meta.get("VECPOT", em_fb["vec_pot"]))
        gauge_origin = list(meta.get("GAGORG", em_fb["gauge_origin"]))
        has_gauge_origin = bool(int(meta.get("GAGORG_SET", 1 if em_fb["has_gauge_origin"] else 0)))
        london_flag = bool(int(meta.get("LONDON", 1 if em_fb["london"] else 0)))
        xlr_freqs = list(meta.get("XLR_FREQS", em_fb["xlr_freqs"]))
        xlr_imfreq = bool(int(meta.get("XLR_IMFREQ", 1 if em_fb["xlr_imfreq"] else 0)))
        xlr_dmpfrlr = float(meta.get("XLR_DMPFRLR", em_fb["xlr_dmpfrlr"]))

        maxopr = int(f["result/symmetry/maxopr"][0]) if "result/symmetry/maxopr" in f else 0
        has_c1_basis_l = "input/aobasis/3/n_ao" in f
        has_c1_basis_s = "input/aobasis/4/n_ao" in f
        grp_l_path = "input/aobasis/3" if (maxopr > 0 and has_c1_basis_l) else "input/aobasis/1"
        grp_s_path = "input/aobasis/4" if (maxopr > 0 and has_c1_basis_s) else "input/aobasis/2"

        if "input/molecule/nuc_gaussian_exp" in f:
            h5_gnuexp = np.asarray(f["input/molecule/nuc_gaussian_exp"][:], dtype=np.float64)
        else:
            h5_gnuexp = None

        # Determine exact nuclear coordinates in Bohr & nuclear charges/names
        if "ATOMS" in meta:
            atoms_meta = meta["ATOMS"]
            n_nuc = len(atoms_meta)
            nuc_charges = np.array([a["charge"] for a in atoms_meta], dtype=np.float64)
            nuc_coords = np.array([a["xyz_bohr"] for a in atoms_meta], dtype=np.float64)
            nuc_names = [a["name"] for a in atoms_meta]
            geometry_source = "pga_metadata"
        else:
            n_nuc = int(f["input/molecule/n_atoms"][0])
            nuc_charges = np.asarray(f["input/molecule/nuc_charge"][:], dtype=np.float64)
            raw_syms = [
                (s.decode("utf-8", errors="replace") if isinstance(s, (bytes, np.bytes_)) else str(s)).strip()
                for s in f["input/molecule/symbols"][:]
            ]
            nuc_names = []
            for idx_a, (s_raw, z_val) in enumerate(zip(raw_syms, nuc_charges), start=1):
                elem = re.sub(r"[^A-Za-z]", "", s_raw) or ATOMIC_SYMBOLS.get(int(round(z_val)), "X")
                nuc_names.append(f"{elem}{idx_a}")
            nuc_coords = np.asarray(f["input/molecule/geometry"][:], dtype=np.float64).reshape(n_nuc, 3) / xtang
            geometry_source = "checkpoint_input_geometry"

        nuc_gnuexp = None
        if h5_gnuexp is not None and len(h5_gnuexp) == n_nuc:
            if geometry_source == "checkpoint_input_geometry":
                nuc_gnuexp = h5_gnuexp.copy()
            elif "input/molecule/geometry" in f:
                h5_coords = np.asarray(f["input/molecule/geometry"][:], dtype=np.float64).reshape(-1, 3) / xtang
                if len(h5_coords) == n_nuc:
                    nuc_gnuexp = np.zeros(n_nuc, dtype=np.float64)
                    for idx_a in range(n_nuc):
                        d_a = np.linalg.norm(h5_coords - nuc_coords[idx_a], axis=1)
                        nuc_gnuexp[idx_a] = h5_gnuexp[int(np.argmin(d_a))]

        # Native SCF operator description and complete ERGCAL energy-term record (dirscf.F
        # scf_two_electron_operator_to_checkpoint). Per-atom small-component charges follow
        # /input/molecule order; map them onto the WFX atom order like the Gaussian exponents.
        scf_g = "result/wavefunctions/scf/"
        op_classes = None
        if scf_g + "two_electron_integral_classes" in f:
            op_classes = [int(v) for v in np.asarray(f[scf_g + "two_electron_integral_classes"][...]).reshape(-1)[:4]]
        op_ss_model = None
        if scf_g + "small_small_model" in f:
            raw = np.asarray(f[scf_g + "small_small_model"][...]).reshape(-1)[0]
            op_ss_model = (raw.decode("utf-8", errors="replace") if isinstance(raw, (bytes, np.bytes_)) else str(raw)).strip()
        op_sc_charges = None
        if scf_g + "small_component_atomic_charges" in f:
            h5_q = np.asarray(f[scf_g + "small_component_atomic_charges"][...], dtype=np.float64).reshape(-1)
            if len(h5_q) == n_nuc and geometry_source == "checkpoint_input_geometry":
                op_sc_charges = h5_q.copy()
            elif "input/molecule/geometry" in f:
                h5_coords = np.asarray(f["input/molecule/geometry"][:], dtype=np.float64).reshape(-1, 3) / xtang
                if len(h5_coords) == len(h5_q):
                    op_sc_charges = np.array([h5_q[int(np.argmin(np.linalg.norm(h5_coords - nuc_coords[a], axis=1)))]
                                              for a in range(n_nuc)], dtype=np.float64)
        native_energy_terms = None
        if scf_g + "energy_terms" in f and scf_g + "energy_terms_order" in f:
            raw = np.asarray(f[scf_g + "energy_terms_order"][...]).reshape(-1)[0]
            order = (raw.decode("utf-8", errors="replace") if isinstance(raw, (bytes, np.bytes_)) else str(raw)).strip()
            names_part, _, identity = order.partition(";")
            vals = np.asarray(f[scf_g + "energy_terms"][...], dtype=np.float64).reshape(-1)
            names = [t.strip() for t in names_part.split(",") if t.strip()]
            if len(names) == len(vals):
                native_energy_terms = {"identity": identity.strip(), "terms": list(zip(names, vals.tolist()))}
        # The descriptor is written after the first SCF only (dirscf.F), while ERGCAL records every
        # SCF. Keep the operator description and manifest only when they describe the SCF whose
        # energy the checkpoint reports; otherwise the consumer must treat the operator as unknown.
        if native_energy_terms is not None or op_classes is not None:
            ckpt_e = None
            if scf_g + "energy" in f:
                ckpt_e = float(np.asarray(f[scf_g + "energy"][...], dtype=np.float64).reshape(-1)[0])
            man_total = dict(native_energy_terms["terms"]).get("total") if native_energy_terms else None
            if ckpt_e is None or man_total is None or ckpt_e == 0.0 or abs(man_total - ckpt_e) > 1e-8 * max(1.0, abs(ckpt_e)):
                native_energy_terms = None
                op_classes = None
                op_ss_model = None
                op_sc_charges = None

        # Geometry optimization leaves input/molecule/geometry at the initial geometry while
        # updating the AO basis and orbitals. Use the final printed atom order to align the basis.
        sh_centers = np.asarray(f[f"{grp_l_path}/center"][:], dtype=np.float64).reshape(-1, 3)
        aligned_coords = align_geometry_to_basis(nuc_coords, sh_centers)
        if aligned_coords is None:
            final_coords = np.asarray(out_info.get("final_coords_bohr", []), dtype=np.float64)
            final_names = [re.sub(r"[^A-Za-z]", "", name).casefold() for name in out_info.get("final_atom_names", [])]
            input_names = [re.sub(r"[^A-Za-z]", "", name).casefold() for name in nuc_names]
            if final_coords.shape == nuc_coords.shape and final_names == input_names:
                aligned_coords = align_geometry_to_basis(final_coords, sh_centers)
                geometry_source = "final_output_geometry"
        if aligned_coords is None:
            raise ValueError("Cannot match checkpoint AO centres to the WFX geometry; provide the matching DIRAC output.")
        nuc_coords = aligned_coords

        if is_krci_gascip:
            assert state_root is not None and state_symmetry is not None
            krci_gascip = read_krci_gascip_state(f, state_root, state_symmetry)
            mo_grp = None
        elif is_mp2_unrelaxed:
            if "X2C" not in ham_str:
                raise ValueError("The selected MP2 unrelaxed density route currently requires an X2C checkpoint.")
            mp2_unrelaxed = read_mp2_unrelaxed_density(
                f, int(f[f"{grp_l_path}/n_ao"][0]), bfield,
                paired_output_energies=out_info.get("energies") if out_path else None,
            )
            if out_path:
                output_mp2_energy = out_info.get("energies", {}).get("mp2")
                if output_mp2_energy is None or abs(output_mp2_energy - mp2_unrelaxed["total_energy_hartree"]) > 1.0e-8:
                    raise ValueError("Paired DIRAC output does not verify the saved total MP2 energy.")
                mp2_unrelaxed["output_total_energy_hartree"] = float(output_mp2_energy)
            wf_root = "result/wavefunctions/mbpt"
            mo_grp = f[mp2_unrelaxed["basis_group"].lstrip("/")]
        else:
            # Select wave function group. KRCI GASCIP has its own exact C1 CMO source and
            # never enters this branch, so its coefficients and density cannot fall back to SCF.
            wf_root = f"result/wavefunctions/{'scf' if krmc_natural is not None or is_ccsdg else section}"
            if wf_root not in f:
                wf_root = "result/wavefunctions/scf"
            if f"{wf_root}/x2c_mobasis/mobasis/nz" in f and ham_str.endswith("X2C"):
                mo_grp = f[f"{wf_root}/x2c_mobasis/mobasis"]
            else:
                mo_grp = f[f"{wf_root}/mobasis"]
            # After KR-SA-GASSCF the final orbitals (and their C1 data) are in /result/krmcscf_sagasscf; the
            # SCF group keeps the SCF wave function. (Older checkpoints had them written over the SCF group.)
            if "result/krmcscf_sagasscf/active" in f and "result/krmcscf_sagasscf/mobasis/nz" in f:
                if "result/krmcscf_sagasscf/x2c_mobasis/mobasis/nz" in f and ham_str.endswith("X2C"):
                    mo_grp = f["result/krmcscf_sagasscf/x2c_mobasis/mobasis"]
                else:
                    mo_grp = f["result/krmcscf_sagasscf/mobasis"]

        if krmc_natural is not None:
            source = _h5_string(mo_grp["occupations_C1_source"]) if "occupations_C1_source" in mo_grp else ""
            expected_source = "KR-MCSCF natural orbital occupations (from the active density on file MCDENS)"
            if ("result/krmcscf_sagasscf/active" in f or "KRMCSCF" not in model_str
                    or source != expected_source or "orbitals_C1" not in mo_grp
                    or "occupations_C1" not in mo_grp or "occupations" not in mo_grp
                    or max(abs(x) for x in bfield) > 1.0e-14):
                raise ValueError("A legacy Kramers-restricted KR-MCSCF checkpoint with MCDENS natural spinors is required.")
            reference_occs = np.asarray(mo_grp["occupations"][:], dtype=np.float64)
            if not np.all((reference_occs == 0.0) | (reference_occs == 1.0)) or not np.any(reference_occs == 1.0):
                raise ValueError("Selected KR-MCSCF export currently requires a closed-shell SCF reference.")
            reference_nelec = 2 * int(np.count_nonzero(reference_occs))
            krmc_natural["occupation_source"] = source
            krmc_natural["basis_order"] = "WFX explicit spinors: positive and negative member of each Kramers pair"

        if krci_gascip is not None:
            tot_energy = krci_gascip["state_energy_hartree"]
            model_str = "KRCI GASCIP"
        elif mp2_unrelaxed is not None:
            tot_energy = mp2_unrelaxed["total_energy_hartree"]
            model_str = "MP2"
        else:
            tot_energy = float(f[f"{wf_root}/energy"][0])
            if abs(tot_energy) == 0.0 and "TOTERG" in meta and float(meta["TOTERG"]) != 0.0:
                tot_energy = float(meta["TOTERG"])
            elif abs(tot_energy) == 0.0 and wf_root == "result/wavefunctions/scf" and "scf" in out_info["energies"]:
                tot_energy = float(out_info["energies"]["scf"])
            if "krmcscf" in out_info["energies"] and "KRMCSCF" in model_str:
                tot_energy = out_info["energies"]["krmcscf"]
            if krmc_natural is not None:
                tot_energy = krmc_natural["energy_hartree"]

        # Unfold Large-component basis
        prim_l = unfold_c1_basis_group(f[grp_l_path], nuc_coords)
        nao_l = prim_l["n_ao"]

        # Check whether wave function is 4-component (with physical Small component) vs 2c/Levy-Leblond
        if krci_gascip is not None:
            n_mo_arr = np.zeros(0, dtype=int)
            n_po_arr = np.zeros(0, dtype=int)
            n_fsym = 0
            nmo_total = krci_gascip["n_mo_c1"]
            raw_orb = krci_gascip["cmo_c1"]
            eig_all = None
            occ_kp_all = None
            shid_all = krci_gascip["kp_class"]
        else:
            assert mo_grp is not None
            n_basis_arr = np.asarray(mo_grp["n_basis"][:], dtype=int)
            n_mo_arr = np.asarray(mo_grp["n_mo"][:], dtype=int)
            n_po_arr = np.asarray(mo_grp["n_po"][:], dtype=int) if "n_po" in mo_grp else np.zeros_like(n_mo_arr)
            n_fsym = int(mo_grp["n_fsym"][0])
            nz = int(mo_grp["nz"][0])

            use_c1_stored = ("orbitals_C1" in mo_grp)
            if maxopr > 0 and not use_c1_stored:
                raise RuntimeError(
                    f"Symmetry run (maxopr={maxopr}) in {h5_path} lacks orbitals_C1; "
                    "re-run with build_ecbrown/dirac.x (which syncs C1 automatically) or .ACMOUT."
                )

            nmo_total = int(np.sum(n_mo_arr[:n_fsym]))
            if use_c1_stored:
                raw_orb = np.asarray(mo_grp["orbitals_C1"][:], dtype=np.float64)
                eig_all = np.asarray(mo_grp["eigenvalues_C1"][:], dtype=np.float64)
                if "occupations_C1" in mo_grp:
                    occ_kp_all = np.asarray(mo_grp["occupations_C1"][:], dtype=np.float64)
                else:
                    occ_kp_all = np.asarray(mo_grp["occupations"][:], dtype=np.float64)
                if "shell_id_C1" in mo_grp:
                    shid_all = np.asarray(mo_grp["shell_id_C1"][:], dtype=int)
                elif "shell_id" in mo_grp:
                    shid_all = np.asarray(mo_grp["shell_id"][:], dtype=int)
                else:
                    shid_all = np.zeros(nmo_total, dtype=int)
                    shid_all[: int(np.sum(n_po_arr[:n_fsym]))] = -2
            else:
                raw_orb = np.asarray(mo_grp["orbitals"][:], dtype=np.float64)
                eig_all = np.asarray(mo_grp["eigenvalues"][:], dtype=np.float64)
                occ_kp_all = (
                    np.asarray(mo_grp["occupations"][:], dtype=np.float64)
                    if "occupations" in mo_grp
                    else np.zeros(nmo_total, dtype=np.float64)
                )
                if "shell_id" in mo_grp:
                    shid_all = np.asarray(mo_grp["shell_id"][:], dtype=int)
                else:
                    shid_all = np.zeros(nmo_total, dtype=int)
                    shid_all[: int(np.sum(n_po_arr[:n_fsym]))] = -2

        if is_ccsdg:
            if mo_grp is None:
                raise ValueError("Selected CCSDG export has no linked SCF reference-orbital basis.")
            if "result/krmcscf_sagasscf/active" in f and int(f["result/krmcscf_sagasscf/active"][0]) == 1:
                raise ValueError("CCSDG and KR-SA-GASSCF checkpoint densities cannot share one selected WFX state.")
            n_po_total = int(np.sum(n_po_arr[:n_fsym]))
            if np.any(shid_all == -2):
                ccsdg_electron_mask = shid_all != -2
            else:
                ccsdg_electron_mask = np.ones(nmo_total, dtype=bool)
                ccsdg_electron_mask[:n_po_total] = False
            if occ_kp_all.shape != (nmo_total,):
                raise ValueError("CCSDG reference occupations do not match its linked SCF C1 basis.")
            reference_occupations = occ_kp_all[ccsdg_electron_mask]
            if (not np.all(np.isfinite(reference_occupations))
                    or not np.all((reference_occupations == 0.0) | (reference_occupations == 1.0))):
                raise ValueError("Selected CCSDG export currently requires a closed-shell SCF reference.")
            ccsdg_reference_electrons = 2.0 * float(np.sum(reference_occupations))
            ccsdg_data = read_ccsdg_spinor_density(
                f, mo_grp, nmo_total, n_fsym, n_mo_arr, n_po_total, ccsdg_electron_mask,
            )
            if abs(ccsdg_reference_electrons - ccsdg_data["n_electrons_reference"]) > 1.0e-8:
                raise ValueError("CCSDG density electron count disagrees with the linked SCF reference occupations.")
            if "ccsd" not in out_info["energies"]:
                raise ValueError("Selected CCSDG export requires the matching DIRAC output with a total CCSD energy.")
            tot_energy = float(out_info["energies"]["ccsd"])
            if not math.isfinite(tot_energy):
                raise ValueError("Matching DIRAC output has a non-finite total CCSD energy.")
            model_str = "CCSDG"

        # Infer ordinary MO C1 dimensions, or use the explicit native KRCI GASCIP shape.
        nao_s_h5 = int(f[f"{grp_s_path}/n_ao"][0]) if f"{grp_s_path}/n_ao" in f else 0
        if krci_gascip is not None:
            nao_c1 = krci_gascip["n_ao_c1"]
            nz_c1 = krci_gascip["nzc1"]
            if nao_c1 == nao_l:
                has_cmo_small = False
            elif nao_s_h5 > 0 and nao_c1 == nao_l + nao_s_h5:
                has_cmo_small = True
            else:
                raise ValueError(
                    f"KRCI GASCIP C1 AO count {nao_c1} does not match large/small basis sizes "
                    f"{nao_l}+{nao_s_h5}."
                )
            if nz_c1 * nao_c1 * nmo_total != len(raw_orb):
                raise ValueError("KRCI GASCIP C1 CMO dimensions do not match cmo_c1 storage.")
        else:
            if len(raw_orb) in (nao_l * nmo_total, 2 * nao_l * nmo_total, 4 * nao_l * nmo_total):
                nao_c1 = nao_l
                has_cmo_small = False
            else:
                nao_c1 = nao_l + nao_s_h5
                has_cmo_small = (nao_s_h5 > 0)

            nz_c1 = len(raw_orb) // (nao_c1 * nmo_total)
            if nz_c1 * nao_c1 * nmo_total != len(raw_orb):
                raise RuntimeError(
                    f"Unexpected orbital array size {len(raw_orb)} for nao_c1={nao_c1}, nmo={nmo_total}"
                )

        is_levy_leblond = (ham_str == "LEVY-LEBLOND" or meta.get("NOSMLV", 0) == 1)
        has_physical_small = has_cmo_small and (not is_levy_leblond) and ("X2C" not in ham_str)
        if has_physical_small:
            prim_s = unfold_c1_basis_group(f[grp_s_path], nuc_coords)
            nao_s = prim_s["n_ao"]
        else:
            prim_s = {
                "n_prim": 0,
                "n_ao": 0,
                "centers": np.zeros(0, dtype=int),
                "types": np.zeros(0, dtype=int),
                "lmn": np.zeros((0, 3), dtype=int),
                "exponents": np.zeros(0, dtype=np.float64),
                "coords": np.zeros((0, 3), dtype=np.float64),
                "prim_to_ao": np.zeros((0, 0), dtype=np.float64),
            }
            nao_s = 0

        # Optional X2C 4-component picture-change spinor data (/result/x2c_pct/* + /input/aobasis/5)
        x2c_pct_data: Optional[Dict[str, Any]] = None
        if (
            krmc_natural is None
            and not is_krci_gascip
            and "X2C" in ham_str
            and "result/x2c_pct/active" in f
            and "result/x2c_pct/orbitals_4c_pc_C1" in f
            and "input/aobasis/5/n_ao" in f
        ):
            prim_s_pc = unfold_c1_basis_group(f["input/aobasis/5"], nuc_coords)
            nao_4c_pc = int(f["result/x2c_pct/nao_4c_c1"][0])
            nzc1_pc = int(f["result/x2c_pct/nzc1"][0])
            raw_pc = np.asarray(f["result/x2c_pct/orbitals_4c_pc_C1"][:], dtype=np.float64)
            c_pc_all = np.zeros((nao_4c_pc, nmo_total, 4), dtype=np.float64)
            c_pc_all[:, :, :nzc1_pc] = raw_pc.reshape((nao_4c_pc, nmo_total, nzc1_pc), order="F")
            x2c_pct_data = {
                "prim_s_pc": prim_s_pc,
                "nao_4c_pc": nao_4c_pc,
                "c_pc_all": c_pc_all,
            }

        # Optional KR-SA-GASSCF lossless checkpoint group (/result/krmcscf_sagasscf/*)
        sagas_data: Optional[Dict[str, Any]] = None
        if not is_krci_gascip and not is_mp2_unrelaxed and not is_ccsdg and "result/krmcscf_sagasscf/active" in f:
            sg = f["result/krmcscf_sagasscf"]
            n_gas_sg = int(sg["n_gas"][0])
            n_sp_sg = int(sg["n_spinors"][0])
            n_rt_sg = int(sg["n_roots"][0])
            n_ktdm_sg = int(sg["n_ktdm"][0])
            n_si_sg = int(sg["n_si"][0])
            has_zvec_sg = bool(int(sg["has_zvec"][0]) == 1)
            sa_energy_sg = float(sg["sa_energy"][0])
            tot_energy = sa_energy_sg
            reference = re.fullmatch(r"(.+?)-(?:KRMCSCF|DHF|RHF|SCF|D?KS(?:-.+)?)", model_str)
            if reference:
                model_str = reference.group(1) + "-KR-SA-GASSCF"
            bfield_sg = list(np.asarray(sg["bfield"][:], dtype=np.float64))
            if max(abs(x) for x in bfield_sg) > max(abs(x) for x in bfield):
                bfield = bfield_sg

            krdm_u_re = np.asarray(sg["krdm_unrel_re"][:], dtype=np.float64).reshape((n_rt_sg, n_sp_sg, n_sp_sg))
            krdm_u_im = np.asarray(sg["krdm_unrel_im"][:], dtype=np.float64).reshape((n_rt_sg, n_sp_sg, n_sp_sg))
            krdm_r_re = np.asarray(sg["krdm_rel_re"][:], dtype=np.float64).reshape((n_rt_sg, n_sp_sg, n_sp_sg))
            krdm_r_im = np.asarray(sg["krdm_rel_im"][:], dtype=np.float64).reshape((n_rt_sg, n_sp_sg, n_sp_sg))

            if n_ktdm_sg > 0:
                ktdm_pairs_sg = np.asarray(sg["ktdm_pairs"][:], dtype=int).reshape((n_ktdm_sg, 2))
                ktdm_re_sg = np.asarray(sg["ktdm_re"][:], dtype=np.float64).reshape((n_ktdm_sg, n_sp_sg, n_sp_sg))
                ktdm_im_sg = np.asarray(sg["ktdm_im"][:], dtype=np.float64).reshape((n_ktdm_sg, n_sp_sg, n_sp_sg))
            else:
                ktdm_pairs_sg = np.zeros((0, 2), dtype=int)
                ktdm_re_sg = np.zeros((0, n_sp_sg, n_sp_sg), dtype=np.float64)
                ktdm_im_sg = np.zeros((0, n_sp_sg, n_sp_sg), dtype=np.float64)

            if n_si_sg > 0:
                si_idx_sg = np.asarray(sg["si_idx"][:], dtype=int).reshape((n_si_sg, 3))
                si_vals_sg = np.asarray(sg["si_vals"][:], dtype=np.float64).reshape((n_si_sg, 4))
            else:
                si_idx_sg = np.zeros((0, 3), dtype=int)
                si_vals_sg = np.zeros((0, 4), dtype=np.float64)

            k2rdm_sg = None
            k2rdm_map_sg = None
            if "has_kdm2" in sg and int(sg["has_kdm2"][0]) == 1:
                n_act_k2 = int(sg["kdm2_n_act"][0])
                if n_act_k2 > 0 and n_rt_sg > 0:
                    k2rdm_map_sg = np.asarray(sg["kdm2_act_map"][:], dtype=int)
                    shp_k2 = (n_rt_sg, n_act_k2, n_act_k2, n_act_k2, n_act_k2)
                    k2_re_sg = np.asarray(sg["kdm2_act_re"][:], dtype=np.float64).reshape(shp_k2)
                    k2_im_sg = np.asarray(sg["kdm2_act_im"][:], dtype=np.float64).reshape(shp_k2)
                    k2rdm_sg = k2_re_sg + 1j * k2_im_sg

            sagas_data = {
                "ku_mode": bool(int(sg["ku_mode"][0]) == 1),
                "n_gas": n_gas_sg,
                "n_inactive_kp": int(sg["n_inactive_kp"][0]),
                "n_active_kp": int(sg["n_active_kp"][0]),
                "n_active_elec": int(sg["n_active_elec"][0]),
                "n_spinors": n_sp_sg,
                "n_roots": n_rt_sg,
                "n_ktdm": n_ktdm_sg,
                "has_zvec": has_zvec_sg,
                "sa_energy": sa_energy_sg,
                "gnorm": float(sg["gnorm"][0]),
                # convergence of the orbital optimization (absent on checkpoints of older versions)
                "converged": (bool(int(sg["converged"][0]) == 1) if "converged" in sg else None),
                "convergence": (_h5_string(sg["convergence"]) if "convergence" in sg else ""),
                "kp_igas": np.asarray(sg["kp_igas"][:], dtype=int),
                "gas_table": np.asarray(sg["gas_table"][:], dtype=int).reshape((n_gas_sg, 4)),
                "root_irrep": np.asarray(sg["root_irrep"][:], dtype=int),
                "weights": np.asarray(sg["weights"][:], dtype=np.float64),
                "energies": np.asarray(sg["energies"][:], dtype=np.float64),
                "krdm_unrel": krdm_u_re + 1j * krdm_u_im,
                "krdm_rel": krdm_r_re + 1j * krdm_r_im,
                "ktdm_pairs": ktdm_pairs_sg,
                "ktdm": ktdm_re_sg + 1j * ktdm_im_sg,
                "si_idx": si_idx_sg,
                "si_vals": si_vals_sg,
                "k2rdm": k2rdm_sg,
                "k2rdm_map": k2rdm_map_sg,
            }

    xc_functional = None
    ks_reference = False
    if (sagas_data is None and krmc_natural is None and krci_gascip is None
            and mp2_unrelaxed is None and ccsdg_data is None and wf_root == "result/wavefunctions/scf"):
        # Older native META files always named the mean-field model HF/SCF,
        # including on DFT runs. The checkpoint input retains the functional.
        reference = re.fullmatch(r"(.+?)-(DHF|RHF|SCF|DKS|KS)(?:-(.+))?", model_str)
        if reference:
            prefix, method, model_functional = reference.groups()
            ks_reference = method in ("DKS", "KS")
            xc_functional = (meta.get("XC_FUNCTIONAL") or (model_functional if ks_reference else None)
                             or scf_xc_functional(inp_lines))
            if xc_functional:
                ks_reference = True
                ks_method = "DKS" if method in ("DHF", "DKS") else "KS"
                model_str = f"{prefix}-{ks_method}-{xc_functional}"

    # After KR-SA-GASSCF the DHF/HF/DFT pass of the property module describes the SCF wave function (the
    # driver leaves /result/wavefunctions/scf untouched; DIRAC prints a NOTE there): its dipole,
    # excitations, polarizabilities, shieldings and PV energy are not properties of the state-averaged
    # density of this file. Keep only a dipole from a KRMC property pass, whose density is the
    # state-averaged one (MCDENS), and leave the other output-parsed blocks out.
    dropped_out_props: List[str] = []
    if sagas_data is not None or krmc_natural is not None or krci_gascip is not None or mp2_unrelaxed is not None:
        dip_krmc = out_info.get("dipole_au_by_wf", {}).get("KRMC")
        if out_info.get("dipole_au") is not None and dip_krmc is None:
            dropped_out_props.append("dipole_au")
        for key_p in ("excitations", "polarizabilities", "nmr_shieldings"):
            if out_info.get(key_p):
                dropped_out_props.append(key_p)
        if out_info.get("epv_au") is not None:
            dropped_out_props.append("epv_au")
        out_info = dict(out_info, dipole_au=(None if krci_gascip is not None or mp2_unrelaxed is not None else dip_krmc), excitations=[], polarizabilities=[],
                        nmr_shieldings=[], epv_au=None)

    if krci_gascip is not None:
        # cmo_c1 stores C1COEF of the live GASCIP input CMO, with AO fastest and
        # the original DIRAC MO column next. Map only through the native 1-based
        # kp_to_iorb map; this branch never reads SCF orbitals or eigenvalues.
        cmo_c1 = raw_orb.reshape((nao_c1, nmo_total, nz_c1), order="F")
        iorb = krci_gascip["kp_to_iorb"] - 1
        c_reshaped = cmo_c1[:, iorb, :]
        c_elec = np.zeros((nao_c1, len(iorb), 4), dtype=np.float64)
        c_elec[:, :, :nz_c1] = c_reshaped
        eig_elec = None
        shid_elec = krci_gascip["kp_class"].copy()
        n_kp = int(c_elec.shape[1])
        dbar_sp = krci_gascip["rdm"]
        spinor_diag = np.real(np.diag(dbar_sp))
        occ_elec = spinor_diag[0::2] + spinor_diag[1::2]
    elif mp2_unrelaxed is not None:
        c_ao_all = np.zeros((nao_c1, nmo_total, 4), dtype=np.float64)
        c_reshaped = raw_orb.reshape((nao_c1, nmo_total, nz_c1), order="F")
        c_ao_all[:, :, :nz_c1] = c_reshaped
        if not np.array_equal(raw_orb, mp2_unrelaxed["c1_orbitals"]):
            raise ValueError("Selected MP2 C1 coefficients differ from the exact native linked mobasis.")
        n_po_tot = int(np.sum(n_po_arr[:n_fsym]))
        if np.any(shid_all == -2):
            elec_mask = shid_all != -2
        else:
            elec_mask = np.ones(nmo_total, dtype=bool)
            elec_mask[:n_po_tot] = False
        if not np.all(elec_mask):
            raise ValueError("MP2 linked basis unexpectedly includes positronic columns in this X2C route.")
        c_elec = c_ao_all
        eig_elec = eig_all
        shid_elec = shid_all
        n_kp = int(c_elec.shape[1])
        dbar_sp = mp2_unrelaxed["spinor_rdm"]
        occ_elec = np.real(np.diag(dbar_sp)[0::2] + np.diag(dbar_sp)[1::2])
    elif ccsdg_data is not None:
        c_ao_all = np.zeros((nao_c1, nmo_total, 4), dtype=np.float64)
        c_reshaped = raw_orb.reshape((nao_c1, nmo_total, nz_c1), order="F")
        c_ao_all[:, :, :nz_c1] = c_reshaped
        n_po_tot = int(np.sum(n_po_arr[:n_fsym]))
        if np.any(shid_all == -2):
            elec_mask = shid_all != -2
        else:
            elec_mask = np.ones(nmo_total, dtype=bool)
            elec_mask[:n_po_tot] = False
        if not np.array_equal(elec_mask, ccsdg_electron_mask):
            raise ValueError("CCSDG electron-space C1 selection changed after density mapping.")
        c_elec = c_ao_all[:, elec_mask, :]
        eig_elec = eig_all[elec_mask]
        shid_elec = shid_all[elec_mask]
        n_kp = int(c_elec.shape[1])
        dbar_sp = ccsdg_data["rdm"]
        occ_elec = np.real(np.diag(dbar_sp)[0::2] + np.diag(dbar_sp)[1::2])
    else:
        # Reshape C1 orbitals: Fortran order (nao_c1, nmo_total, nz_c1) -> pad to 4 quaternion units
        c_ao_all = np.zeros((nao_c1, nmo_total, 4), dtype=np.float64)
        c_reshaped = raw_orb.reshape((nao_c1, nmo_total, nz_c1), order="F")
        c_ao_all[:, :, :nz_c1] = c_reshaped

        # Filter out negative-energy positronic solutions (shid == -2 or first sum(n_po) states)
        n_po_tot = int(np.sum(n_po_arr[:n_fsym]))
        if np.any(shid_all == -2):
            elec_mask = (shid_all != -2)
        else:
            elec_mask = np.ones(nmo_total, dtype=bool)
            elec_mask[:n_po_tot] = False

        c_elec = c_ao_all[:, elec_mask, :]
        eig_elec = eig_all[elec_mask]
        occ_elec = 2.0 * occ_kp_all[elec_mask]  # Total electron occupation per Kramers pair (0..2)
        shid_elec = shid_all[elec_mask]
        n_kp = int(c_elec.shape[1])

    # Analytical overlap matrices in unnormalized Cartesian primitive & C1 AO bases
    s_prim_l = compute_raw_primitive_overlap(prim_l["coords"], prim_l["lmn"], prim_l["exponents"])
    p_l = prim_l["prim_to_ao"]
    s_ao_l = p_l.T @ s_prim_l @ p_l

    if has_physical_small:
        s_prim_s = compute_raw_primitive_overlap(prim_s["coords"], prim_s["lmn"], prim_s["exponents"])
        p_s = prim_s["prim_to_ao"]
        s_ao_s = p_s.T @ s_prim_s @ p_s
    else:
        s_prim_s = np.zeros((0, 0), dtype=np.float64)
        p_s = np.zeros((0, 0), dtype=np.float64)
        s_ao_s = np.zeros((0, 0), dtype=np.float64)

    # Unfold Kramers spinors directly onto unnormalized Cartesian primitives:
    #   Q_L: (n_kp, n_prim_L, 4), Q_S: (n_kp, n_prim_S, 4)
    q_prim_l = np.einsum("ka,apq->pkq", p_l, c_elec[:nao_l, :, :])
    if has_physical_small:
        q_prim_s = np.einsum("ka,apq->pkq", p_s, c_elec[nao_l : nao_l + nao_s, :, :])
    else:
        q_prim_s = np.zeros((n_kp, 0, 4), dtype=np.float64)

    # Analytical verification of Kramers spinor metric orthonormality & density integrals!
    # Notice for real primitive overlap S_prim:
    #   Re(<psi_p | psi_q>) = sum_{q=0..3} Q_{p,:,q}^T S_prim Q_{q,:,q}
    gram_l = np.einsum("piq,ij,rjq->pr", q_prim_l, s_prim_l, q_prim_l, optimize=True)
    if has_physical_small:
        gram_s = np.einsum("piq,ij,rjq->pr", q_prim_s, s_prim_s, q_prim_s, optimize=True)
    else:
        gram_s = np.zeros_like(gram_l)
    gram_tot = gram_l + gram_s
    max_ortho_err = float(np.max(np.abs(gram_tot - np.eye(n_kp)))) if n_kp > 0 else 0.0

    norm_l_per_kp = np.diag(gram_l)
    norm_s_per_kp = np.diag(gram_s)
    int_rho_l = float(np.dot(occ_elec, norm_l_per_kp))
    int_rho_s = float(np.dot(occ_elec, norm_s_per_kp))
    int_psi_dag_psi = int_rho_l + int_rho_s
    int_psi_bar_psi = int_rho_l - int_rho_s

    # Construct real orthonormal Large-component / X2C scalar natural orbitals for Standard WFX core
    sp_l_explicit = quat_prim_to_explicit_spinors(q_prim_l)
    sp_s_explicit = quat_prim_to_explicit_spinors(q_prim_s)
    sp_ao_l = quat_prim_to_explicit_spinors(np.transpose(c_elec[:nao_l, :, :], (1, 0, 2)))

    if sagas_data is not None:
        w_sg = sagas_data["weights"]
        dbar_sp = np.einsum("r,rpq->pq", w_sg, sagas_data["krdm_unrel"])
        occ_elec = np.real(np.diag(dbar_sp)[0::2] + np.diag(dbar_sp)[1::2])
        # Build exact ensemble scalar AO density d_ao_l from full complex spinor 1-RDM
        d_ao_l = np.real(np.einsum("pq,pac,qbc->ab", dbar_sp, np.conj(sp_ao_l), sp_ao_l, optimize=True))
        # Recompute integrated L/S densities using full off-diagonal spinor 1-RDM!
        # rho = sum_pq D_pq psi_p^+ psi_q (D_pq = <a+_p a_q>), so int rho_L = sum_pq D_pq <psi_p|psi_q>_L,
        # no transpose (with the transpose, 4c complex cases were off by ~1e-8; the pairing was checked
        # with the dipole moment of asymmetric H2O in Cs, 4C-DC: equal to the driver's to 1e-9)
        s_sp_l = np.einsum("ric,ij,sjc->rs", np.conj(sp_l_explicit), s_prim_l, sp_l_explicit, optimize=True)
        int_rho_l = float(np.real(np.sum(dbar_sp * s_sp_l)))
        if has_physical_small:
            s_sp_s = np.einsum("ric,ij,sjc->rs", np.conj(sp_s_explicit), s_prim_s, sp_s_explicit, optimize=True)
            int_rho_s = float(np.real(np.sum(dbar_sp * s_sp_s)))
        else:
            int_rho_s = 0.0
        int_psi_dag_psi = int_rho_l + int_rho_s
        int_psi_bar_psi = int_rho_l - int_rho_s
    elif krci_gascip is not None or mp2_unrelaxed is not None or ccsdg_data is not None:
        # Preserve the selected full complex Hermitian CI 1-RDM without averaging,
        # diagonalizing it, or changing its sign/index convention.
        d_ao_l = np.real(np.einsum("pq,pac,qbc->ab", dbar_sp, np.conj(sp_ao_l), sp_ao_l, optimize=True))
        s_sp_l = np.einsum("ric,ij,sjc->rs", np.conj(sp_l_explicit), s_prim_l, sp_l_explicit, optimize=True)
        int_rho_l = float(np.real(np.sum(dbar_sp * s_sp_l)))
        if has_physical_small:
            s_sp_s = np.einsum("ric,ij,sjc->rs", np.conj(sp_s_explicit), s_prim_s, sp_s_explicit, optimize=True)
            int_rho_s = float(np.real(np.sum(dbar_sp * s_sp_s)))
        else:
            int_rho_s = 0.0
        int_psi_dag_psi = int_rho_l + int_rho_s
        int_psi_bar_psi = int_rho_l - int_rho_s
    else:
        dbar_sp = np.diag(np.repeat(0.5 * occ_elec, 2)).astype(np.complex128)
        d_ao_l = np.einsum("p,apq,bpq->ab", occ_elec, c_elec[:nao_l, :, :], c_elec[:nao_l, :, :], optimize=True)

    if krci_gascip is None:
        f_ao_l = np.einsum("p,apq,bpq->ab", eig_elec, c_elec[:nao_l, :, :], c_elec[:nao_l, :, :], optimize=True)

    s_sym = 0.5 * (s_ao_l + s_ao_l.T)
    s_evals, s_evecs = np.linalg.eigh(s_sym)
    keep = s_evals > 1.0e-10
    x_orth = s_evecs[:, keep] / np.sqrt(s_evals[keep])[None, :]
    n_mo_scalar = int(x_orth.shape[1])

    d_orth = x_orth.T @ s_sym @ d_ao_l @ s_sym @ x_orth
    d_orth = 0.5 * (d_orth + d_orth.T)
    no_evals, no_vecs = np.linalg.eigh(d_orth)
    order = np.argsort(no_evals)[::-1]
    no_occ = (
        no_evals[order]
        if ccsdg_data is not None
        else np.maximum(0.0, no_evals[order])
    )
    c_no_ao = x_orth @ no_vecs[:, order]
    if krci_gascip is None:
        f_cov = s_sym @ f_ao_l @ s_sym
        no_ene = np.einsum("am,ab,bm->m", c_no_ao, f_cov, c_no_ao, optimize=True)
    else:
        # The native KRCI checkpoint does not define one-electron orbital energies.
        # Leave the optional WFX MO-energy values absent instead of borrowing SCF data.
        no_ene = None
    c_no_prim = p_l @ c_no_ao

    # Verify scalar NO orthonormality <phi_m | phi_n> = delta_mn
    no_gram = c_no_prim.T @ s_prim_l @ c_no_prim
    max_no_ortho_err = float(np.max(np.abs(no_gram - np.eye(n_mo_scalar)))) if n_mo_scalar > 0 else 0.0

    # A small positive occupation can carry finite density at a nuclear
    # probe when its natural orbital has large primitive coefficients.
    scalar_occupation_floor = 0.0 if ccsdg_data is not None else 1.0e-12
    occ_no_mask = no_occ > scalar_occupation_floor
    n_occ_no = int(np.sum(occ_no_mask))
    if n_occ_no == 0 and n_mo_scalar > 0:
        if ccsdg_data is not None:
            raise ValueError("Selected CCSDG density has no positive scalar natural occupations to write.")
        n_occ_no = 1
        occ_no_mask[0] = True
    occ_no_indices = np.where(occ_no_mask)[0]
    scalar_projection_trace = float(np.sum(no_occ[occ_no_indices]))
    scalar_projection_trace_error = abs(scalar_projection_trace - int_rho_l)
    scalar_ao_trace = float(np.trace(s_sym @ d_ao_l))
    scalar_ao_trace_error = abs(scalar_ao_trace - int_rho_l)
    d_ao_skew_error = float(np.max(np.abs(d_ao_l - d_ao_l.T))) if d_ao_l.size else 0.0
    if (krci_gascip is not None or mp2_unrelaxed is not None or ccsdg_data is not None) and (
        scalar_projection_trace_error > 1.0e-8
        or scalar_ao_trace_error > 1.0e-8
        or d_ao_skew_error > 1.0e-8
    ):
        raise ValueError(
            "Selected full-RDM scalar WFX projection failed its AO/NO trace or symmetry check "
            f"(AO={scalar_ao_trace_error:.3e}, NO={scalar_projection_trace_error:.3e}, "
            f"skew={d_ao_skew_error:.3e})."
        )
    scalar_projection_max_density_error: Optional[float] = None
    if krci_gascip is not None or mp2_unrelaxed is not None or ccsdg_data is not None:
        projection_points = build_canonical_probe_points(nuc_coords)
        chi_l_probe = eval_raw_primitives_at_points(
            nuc_coords, prim_l["centers"], prim_l["types"], prim_l["exponents"], projection_points
        )
        phi_no_probe = chi_l_probe @ c_no_prim[:, occ_no_indices]
        rho_core_no_probe = np.einsum(
            "m,pm,pm->p", no_occ[occ_no_indices], phi_no_probe, phi_no_probe, optimize=True
        )
        chi_ao_probe = chi_l_probe @ p_l
        rho_ao_probe = np.einsum(
            "pa,ab,pb->p", chi_ao_probe, d_ao_l, chi_ao_probe, optimize=True
        )
        rho_spinor_probe = eval_spinor_rdm_densities_at_points(
            nuc_coords, prim_l, prim_s, sp_l_explicit, sp_s_explicit, dbar_sp, projection_points
        )["rho_large"]
        scalar_projection_max_density_error = float(max(
            np.max(np.abs(rho_core_no_probe - rho_ao_probe)),
            np.max(np.abs(rho_core_no_probe - rho_spinor_probe)),
        ))
        if scalar_projection_max_density_error > 1.0e-8:
            raise ValueError(
                "Standard scalar WFX projection does not reproduce the selected full-RDM large density "
                f"at canonical probe points (max error {scalar_projection_max_density_error:.3e})."
            )

    tot_z = float(np.sum(nuc_charges))
    n_elec_float = float(np.sum(occ_elec))
    if krmc_natural is not None:
        # Accept numerical noise at the precision of the spinor metric and preserve
        # the saved occupations. Check the final expansion before writing any WFX.
        if (not np.all(np.isfinite(occ_elec)) or not math.isfinite(int_psi_dag_psi)
                or not math.isfinite(max_ortho_err) or max_ortho_err > 1.0e-8
                or np.any(occ_elec < -1.0e-8) or np.any(occ_elec > 2.0 + 1.0e-8)
                or abs(n_elec_float - reference_nelec) > 1.0e-8
                or abs(int_psi_dag_psi - n_elec_float) > 1.0e-8):
            raise ValueError("Selected KR-MCSCF natural spinors failed the metric, occupation, or trace check.")
        krmc_natural["electron_count"] = reference_nelec
    if krci_gascip is not None:
        rdm_eigenvalues = np.linalg.eigvalsh(dbar_sp)
        if (not np.all(np.isfinite(occ_elec)) or not math.isfinite(int_psi_dag_psi)
                or not math.isfinite(max_ortho_err) or max_ortho_err > 1.0e-8
                or not math.isfinite(max_no_ortho_err) or max_no_ortho_err > 1.0e-8
                or np.any(occ_elec < -1.0e-8) or np.any(occ_elec > 2.0 + 1.0e-8)
                or np.min(rdm_eigenvalues) < -1.0e-8 or np.max(rdm_eigenvalues) > 1.0 + 1.0e-8
                or abs(n_elec_float - krci_gascip["electron_count"]) > 1.0e-8
                or abs(int_psi_dag_psi - krci_gascip["electron_count"]) > 1.0e-8):
            raise ValueError("Selected KRCI GASCIP density failed the metric, occupation, or trace check.")
    if mp2_unrelaxed is not None:
        rdm_eigenvalues = np.linalg.eigvalsh(dbar_sp)
        if (not np.all(np.isfinite(occ_elec)) or not math.isfinite(int_psi_dag_psi)
                or not math.isfinite(max_ortho_err) or max_ortho_err > 1.0e-8
                or not math.isfinite(max_no_ortho_err) or max_no_ortho_err > 1.0e-8
                or np.any(occ_elec < -1.0e-8) or np.any(occ_elec > 2.0 + 1.0e-8)
                or np.min(rdm_eigenvalues) < -1.0e-8 or np.max(rdm_eigenvalues) > 1.0 + 1.0e-8
                or abs(n_elec_float - mp2_unrelaxed["reference_electrons"]) > 1.0e-8
                or abs(int_psi_dag_psi - mp2_unrelaxed["reference_electrons"]) > 1.0e-8):
            raise ValueError("Selected MP2 unrelaxed density failed the metric, occupation, or trace check.")
    if ccsdg_data is not None:
        if (not np.all(np.isfinite(occ_elec)) or not math.isfinite(int_psi_dag_psi)
                or not math.isfinite(max_ortho_err) or max_ortho_err > 1.0e-8
                or not math.isfinite(max_no_ortho_err) or max_no_ortho_err > 1.0e-8
                or np.any(occ_elec < -1.0e-8) or np.any(occ_elec > 2.0 + 1.0e-8)
                or np.any(no_occ < -1.0e-12) or np.any(no_occ > 2.0 + 1.0e-8)
                or abs(n_elec_float - ccsdg_data["n_electrons_reference"]) > 1.0e-8
                or abs(int_psi_dag_psi - ccsdg_data["n_electrons_reference"]) > 1.0e-8):
            raise ValueError("Selected CCSDG density failed the metric, occupation, or electron-trace check.")
    n_elec_int = int(round(n_elec_float))
    net_charge = tot_z - n_elec_float
    if krci_gascip is not None:
        nopen = int(n_elec_int % 2)
    elif krmc_natural is not None or mp2_unrelaxed is not None or ccsdg_data is not None:
        nopen = 0
    else:
        nopen = int(meta.get("NOPEN", int(np.sum((occ_elec > 0.01) & (occ_elec < 1.99)))))
    mult_2s1 = max(1, nopen + 1)
    n_alpha = (n_elec_int + (mult_2s1 - 1)) // 2
    n_beta = n_elec_int - n_alpha
    npert = 3 if (max(abs(x) for x in efield) > 1e-14 or max(abs(x) for x in bfield) > 1e-14) else 0

    krci_provenance: Optional[Dict[str, Any]] = None
    if krci_gascip is not None:
        krci_provenance = {
            "wfx_state": 1,
            "state_root": krci_gascip["state_root"],
            "state_symmetry": krci_gascip["state_symmetry"],
            "energy_hartree": tot_energy,
            "energy_convention": krci_gascip["energy_convention"],
            "electron_count": krci_gascip["electron_count"],
            "occupation_source": krci_gascip["density_type"],
            "basis_order": KRCI_GASCIP_BASIS_ORDER,
            "rdm_convention": KRCI_GASCIP_RDM_CONVENTION,
            "rdm_block_type": "KRCI_GASCIP_UNRELAXED",
            "state_converged": krci_gascip["state_converged"],
            "orbital_energy_status": "not present in the native KRCI GASCIP checkpoint; omitted",
            "n_spinors": krci_gascip["n_spinors"],
            "n_active_electrons": krci_gascip["n_active_electrons"],
            "kp_to_iorb": krci_gascip["kp_to_iorb"].tolist(),
            "kp_ifsym": krci_gascip["kp_ifsym"].tolist(),
            "kp_class": krci_gascip["kp_class"].tolist(),
            "kp_igas": krci_gascip["kp_igas"].tolist(),
            "molfdir_to_spinor": krci_gascip["molfdir_to_spinor"].tolist(),
            "density_type": krci_gascip["density_type"],
            "density_convention_source": krci_gascip["density_convention_source"],
            "native_basis_order": krci_gascip["basis_order_source"],
            "native_c1_mo_index_order": krci_gascip["c1_mo_index_order"],
            "source_state_root": krci_gascip["source_state_root"].tolist(),
            "source_state_symmetry": krci_gascip["source_state_symmetry"].tolist(),
            "state_roots_in_symmetry": krci_gascip["state_roots_in_symmetry"].tolist(),
            "state_energies_in_symmetry_hartree": krci_gascip["state_energies_in_symmetry"].tolist(),
            "state_converged_in_symmetry": krci_gascip["state_converged_in_symmetry"].tolist(),
        }

    mp2_provenance: Optional[Dict[str, Any]] = None
    if mp2_unrelaxed is not None:
        mp2_provenance = {
            "wfx_state": 1,
            "kind": "MP2_UNRELAXED",
            "rdm_block_type": "MP2_UNRELAXED",
            "method": "MP2",
            "energy_hartree": tot_energy,
            "energy_convention": MP2_UNRELAXED_ENERGY_CONVENTION,
            "scf_energy_hartree": mp2_unrelaxed["scf_energy_hartree"],
            "correlation_energy_hartree": mp2_unrelaxed["correlation_energy_hartree"],
            "energy_component_residual_hartree": mp2_unrelaxed["energy_component_residual_hartree"],
            "energy_component_source": mp2_unrelaxed["energy_component_source"],
            "checkpoint_scf_energy_hartree": mp2_unrelaxed["scf_energy_hartree"],
            "paired_output_scf_energy_hartree": mp2_unrelaxed["paired_output_scf_energy_hartree"],
            "paired_output_correlation_energy_hartree": mp2_unrelaxed["paired_output_correlation_energy_hartree"],
            "paired_output_component_residual_hartree": mp2_unrelaxed["paired_output_component_residual_hartree"],
            "paired_output_energy_hartree": mp2_unrelaxed.get("output_total_energy_hartree"),
            "reference_density_added": 1,
            "reference_electrons": mp2_unrelaxed["reference_electrons"],
            "electron_count": mp2_unrelaxed["reference_electrons"],
            "density_trace": mp2_unrelaxed["density_trace"],
            "trace_error": mp2_unrelaxed["trace_error"],
            "reported_density_trace": mp2_unrelaxed["reported_density_trace"],
            "reported_trace_error": mp2_unrelaxed["reported_trace_error"],
            "basis_group": mp2_unrelaxed["basis_group"],
            "basis_mobasis_id": mp2_unrelaxed["basis_mobasis_id"],
            "basis_dimensions_verified": 1,
            "basis_order": MP2_UNRELAXED_BASIS_ORDER,
            "rdm_convention": MP2_UNRELAXED_RDM_CONVENTION,
            "n_mo": mp2_unrelaxed["n_mo"],
            "n_spinors": mp2_unrelaxed["n_spinors"],
            "n_fsym": mp2_unrelaxed["n_fsym"],
            "n_ao_c1": mp2_unrelaxed["basis_n_ao_c1"],
            "n_c1_components": mp2_unrelaxed["nzc1"],
            "c1_column_to_native_mo": mp2_unrelaxed["c1_column_to_native_mo"],
            "c1_mo_map_direction": mp2_unrelaxed["c1_mo_map_direction"],
            "c1_mo_map_source": mp2_unrelaxed["c1_mo_map_source"],
            "c1_mo_map_energy_max_error_hartree": mp2_unrelaxed["c1_mo_map_energy_max_error_hartree"],
            "c1_mo_map_occupation_max_error": mp2_unrelaxed["c1_mo_map_occupation_max_error"],
            "inter_irrep_density_max_abs": mp2_unrelaxed["inter_irrep_density_max_abs"],
            "density_kind": mp2_unrelaxed["density_kind"],
            "density_scope": mp2_unrelaxed["density_scope"],
            "matrix_layout": mp2_unrelaxed["matrix_layout"],
            "matrix_hermiticity_error": mp2_unrelaxed["matrix_hermiticity_error"],
            "occupation_source": "native closed-shell SCF occupations in the exact linked mobasis",
            "scalar_mo_energy_source": (
                "expectation value of the linked SCF MO Fock diagonal in the MP2 scalar natural-orbital basis; "
                "not MP2 natural-orbital eigenvalues"
            ),
            "selector_source": mp2_unrelaxed["selector_source"],
            "active_selectors": mp2_unrelaxed["active_selectors"],
            "active_selectors_resolved": mp2_unrelaxed["active_selectors_resolved"],
            "mp2no_active_selector": mp2_unrelaxed["mp2no_active_selector"],
            "frozen_orbitals": mp2_unrelaxed["frozen_orbitals"],
            "relcc_freeze_input_mask": mp2_unrelaxed["relcc_freeze_input_mask"],
            "mp2_energy_status": mp2_unrelaxed["mp2_energy_status"],
            "convergence_status": mp2_unrelaxed["convergence_status"],
        }

    ccsdg_provenance: Optional[Dict[str, Any]] = None
    if ccsdg_data is not None:
        ccsdg_provenance = {
            "wfx_state": 1,
            "kind": "CCSDG_LAMBDA_UNRELAXED",
            "rdm_block_type": "CCSDG_LAMBDA_UNRELAXED",
            "method": "CCSDG",
            "energy_hartree": tot_energy,
            "energy_convention": "Total CCSD energy from the matching DIRAC output, in hartree.",
            "n_electrons_reference": ccsdg_data["n_electrons_reference"],
            "n_open_shells": ccsdg_data["n_open_shells"],
            "electron_count": ccsdg_data["electron_count"],
            "basis_order": CCSDG_UNRELAXED_BASIS_ORDER,
            "rdm_convention": CCSDG_UNRELAXED_RDM_CONVENTION,
            "amplitude_rms": ccsdg_data["amplitude_rms"],
            "amplitude_tolerance": ccsdg_data["amplitude_tolerance"],
            "amplitude_iterations": ccsdg_data["amplitude_iterations"],
            "lambda_rms": ccsdg_data["lambda_rms"],
            "lambda_tolerance": ccsdg_data["lambda_tolerance"],
            "lambda_iterations": ccsdg_data["lambda_iterations"],
            "density_basis": "DIRAC Kramers-spinor MO basis mapped to C1 electron-pair order",
            "density_nz": ccsdg_data["nz"],
            "n_spinors": int(dbar_sp.shape[0]),
            "n_mo": ccsdg_data["n_mo"],
            "n_fsym": ccsdg_data["n_fsym"],
            "n_positronic": ccsdg_data["n_positronic"],
            "c1_column_to_native_mo": ccsdg_data["c1_column_to_native_mo"],
            "rdm_hermiticity_error": ccsdg_data["hermiticity_error"],
            "natural_spinor_occupation_min": ccsdg_data["natural_spinor_occupation_min"],
            "natural_spinor_occupation_max": ccsdg_data["natural_spinor_occupation_max"],
        }

    # Assemble WFX document
    out_lines: List[str] = []
    w = out_lines.append

    def write_krdm(root: int, kind: str, matrix: np.ndarray) -> None:
        w("<KRDM Block>")
        w(f" {root}  {kind}  {matrix.shape[0]}")
        w("<Real Part>")
        w(fmt_floats_5(np.real(matrix).ravel(order="C")))
        w("</Real Part>")
        w("<Imag Part>")
        w(fmt_floats_5(np.imag(matrix).ravel(order="C")))
        w("</Imag Part>")
        w("</KRDM Block>")

    sa_not_conv = sagas_data is not None and sagas_data.get("converged") is False
    krci_not_conv = krci_gascip is not None and not krci_gascip["state_converged"]
    w("<Title>")
    w(f" DIRAC {model_str} ({ham_str}) PGA-WFX-2.0 Expanded Wavefunction" + (" NOT CONVERGED" if sa_not_conv or krci_not_conv else ""))
    w("</Title>")
    w("<Keywords>")
    w(" GTO")
    w("</Keywords>")
    w("<Number of Nuclei>")
    w(f" {n_nuc}")
    w("</Number of Nuclei>")
    w("<Number of Primitives>")
    w(f" {prim_l['n_prim']}")
    w("</Number of Primitives>")
    w("<Number of Occupied Molecular Orbitals>")
    w(f" {n_occ_no}")
    w("</Number of Occupied Molecular Orbitals>")
    w("<Number of Perturbations>")
    w(f" {npert}")
    w("</Number of Perturbations>")
    w("<Net Charge>")
    w(f" {net_charge:22.15E}")
    w("</Net Charge>")
    w("<Number of Electrons>")
    w(f" {n_elec_int}")
    w("</Number of Electrons>")
    w("<Number of Alpha Electrons>")
    w(f" {n_alpha}")
    w("</Number of Alpha Electrons>")
    w("<Number of Beta Electrons>")
    w(f" {n_beta}")
    w("</Number of Beta Electrons>")
    w("<Electronic Spin Multiplicity>")
    w(f" {mult_2s1}")
    w("</Electronic Spin Multiplicity>")
    w("<Model>")
    w(f" {model_str}")
    w("</Model>")
    if xc_functional:
        w("<AIM Exchange-Correlation Functional>")
        w(f" {xc_functional}")
        w("</AIM Exchange-Correlation Functional>")
    if ks_reference:
        w("<AIM Pair Density Unavailable>")
        w(" 1")
        w("</AIM Pair Density Unavailable>")

    w("<Nuclear Names>")
    for nm in nuc_names:
        w(f" {nm}")
    w("</Nuclear Names>")
    w("<Atomic Numbers>")
    for name, charge in zip(nuc_names, nuc_charges, strict=True):
        symbol = re.sub(r"[^A-Za-z]", "", name).casefold()
        # Checkpoint charges may already have the ECP core removed. The
        # DIRAC element label retains the chemical identity.
        atomic_number = ATOMIC_NUMBERS.get(symbol, int(round(charge))) if charge else 0
        w(f" {atomic_number}")
    w("</Atomic Numbers>")
    w("<Nuclear Charges>")
    for z in nuc_charges:
        w(f" {float(z):22.15E}")
    w("</Nuclear Charges>")
    w("<Nuclear Cartesian Coordinates>")
    for xyz in nuc_coords:
        w(f" {xyz[0]:22.15E} {xyz[1]:22.15E} {xyz[2]:22.15E}")
    w("</Nuclear Cartesian Coordinates>")

    w("<Primitive Centers>")
    w(fmt_ints_5(prim_l["centers"]))
    w("</Primitive Centers>")
    w("<Primitive Types>")
    w(fmt_ints_5(prim_l["types"]))
    w("</Primitive Types>")
    w("<Primitive Exponents>")
    w(fmt_floats_5(prim_l["exponents"], decimals=16))
    w("</Primitive Exponents>")

    w("<Molecular Orbital Occupation Numbers>")
    w(fmt_floats_5(no_occ[occ_no_indices]))
    w("</Molecular Orbital Occupation Numbers>")
    if no_ene is not None:
        w("<Molecular Orbital Energies>")
        w(fmt_floats_5(no_ene[occ_no_indices]))
        w("</Molecular Orbital Energies>")
    w("<Molecular Orbital Spin Types>")
    for _ in range(n_occ_no):
        w(" Alpha and Beta")
    w("</Molecular Orbital Spin Types>")
    w("<Molecular Orbital Primitive Coefficients>")
    for idx_out, m_idx in enumerate(occ_no_indices, start=1):
        w("<MO Number>")
        w(f" {idx_out}")
        w("</MO Number>")
        w(fmt_floats_5(c_no_prim[:, m_idx]))
    w("</Molecular Orbital Primitive Coefficients>")

    w("<Energy = T + Vne + Vee + Vnn>")
    w(f" {tot_energy:22.15E}")
    w("</Energy = T + Vne + Vee + Vnn>")
    w("<Virial Ratio (-V/T)>")
    w(f" {2.0:22.15E}")
    w("</Virial Ratio (-V/T)>")

    # -----------------------------------------------------------------------
    # Standardized PGA-WFX-2.0 Extended Tags
    # -----------------------------------------------------------------------
    w("<PGA Extended WFX Version>")
    w(" PGA-WFX-2.0  DIRAC")
    w("</PGA Extended WFX Version>")
    w("<AIM Extended WFX Version>")
    w(" AIM-WFX-3.0  DIRAC")
    w("</AIM Extended WFX Version>")
    if neo_basis_archive is not None:
        _append_neo_basis_shell_archive(out_lines, neo_basis_archive)

    w("<Extended MO Count>")
    w(f" {n_mo_scalar}")
    w("</Extended MO Count>")

    w("<Extended MO Primitive Coefficients>")
    for m_idx in range(n_mo_scalar):
        w("<MO Number>")
        w(f" {m_idx + 1}")
        w("</MO Number>")
        w(fmt_floats_5(c_no_prim[:, m_idx]))
    w("</Extended MO Primitive Coefficients>")

    w("<External Electromagnetic Fields>")
    w(f" {efield[0]:22.15E} {efield[1]:22.15E} {efield[2]:22.15E}")
    w(f" {bfield[0]:22.15E} {bfield[1]:22.15E} {bfield[2]:22.15E}")
    w(f" {vec_pot[0]:22.15E} {vec_pot[1]:22.15E} {vec_pot[2]:22.15E}"
      f" {gauge_origin[0]:22.15E} {gauge_origin[1]:22.15E} {gauge_origin[2]:22.15E}")
    w("</External Electromagnetic Fields>")
    if has_gauge_origin:
        w("<Field Gauge Origin>")
        w(f" {gauge_origin[0]:22.15E} {gauge_origin[1]:22.15E} {gauge_origin[2]:22.15E}")
        w("</Field Gauge Origin>")
    if max(abs(v) for v in vec_pot) > 1.0e-15:
        w("<External Vector Potential>")
        w(f" {vec_pot[0]:22.15E} {vec_pot[1]:22.15E} {vec_pot[2]:22.15E}")
        w("</External Vector Potential>")
    if london_flag:
        w("<London GIAO Flag>")
        w(" 1")
        w("</London GIAO Flag>")
    if xlr_freqs:
        w("<Frequency Dependent Electromagnetic Fields>")
        w(f" {len(xlr_freqs)}")
        damp_use = xlr_dmpfrlr if xlr_imfreq else 0.0
        for w_au in xlr_freqs:
            mode_kw = "STATIC" if abs(w_au) <= 1.0e-14 else "CW"
            w("<EM Mode>")
            w(f" {mode_kw} {w_au:22.15E} {damp_use:22.15E} {0.0:22.15E} {0.0:22.15E} {0.0:22.15E}")
            w(f" {efield[0]:22.15E} {efield[1]:22.15E} {efield[2]:22.15E} {0.0:22.15E} {0.0:22.15E} {0.0:22.15E}")
            w(f" {bfield[0]:22.15E} {bfield[1]:22.15E} {bfield[2]:22.15E} {0.0:22.15E} {0.0:22.15E} {0.0:22.15E}")
            w(f" {vec_pot[0]:22.15E} {vec_pot[1]:22.15E} {vec_pot[2]:22.15E} {0.0:22.15E} {0.0:22.15E} {0.0:22.15E}")
            w("</EM Mode>")
        w("</Frequency Dependent Electromagnetic Fields>")

    exc_list = out_info["excitations"]
    if sagas_data is not None:
        n_states = sagas_data["n_roots"]
        w("<State Ensemble Metadata>")
        w(f" {n_states}")
        for r_idx in range(n_states):
            irrep_id = int(sagas_data["root_irrep"][r_idx])
            wt_r = float(sagas_data["weights"][r_idx])
            en_r = float(sagas_data["energies"][r_idx])
            mult_r = (n_elec_int % 2) + 1
            w(
                f" {r_idx + 1}  {mult_r}  {irrep_id}  {wt_r:22.15E}  "
                f"{en_r:22.15E}  KR_SA_GASSCF_R{r_idx + 1}"
            )
        w("</State Ensemble Metadata>")

        # Scalar MO projection of each state's spinor 1-RDM (Large/2c scalar NO basis)
        sc_proj = s_sym @ c_no_ao  # (nao_l, n_mo_scalar)
        w("<State Specific 1-RDMs>")
        for r_idx in range(n_states):
            d_u_ao = np.real(np.einsum("pq,pac,qbc->ab", sagas_data["krdm_unrel"][r_idx], np.conj(sp_ao_l), sp_ao_l, optimize=True))
            rdm_u_sc = sc_proj.T @ d_u_ao @ sc_proj
            w("<RDM Block>")
            w(f" {r_idx + 1}  CI_UNRELAXED")
            w(fmt_floats_5(rdm_u_sc.ravel(order="C")))
            w("</RDM Block>")
            if sagas_data["has_zvec"]:
                d_r_ao = np.real(np.einsum("pq,pac,qbc->ab", sagas_data["krdm_rel"][r_idx], np.conj(sp_ao_l), sp_ao_l, optimize=True))
                rdm_r_sc = sc_proj.T @ d_r_ao @ sc_proj
                w("<RDM Block>")
                w(f" {r_idx + 1}  ZVEC_RELAXED")
                w(fmt_floats_5(rdm_r_sc.ravel(order="C")))
                w("</RDM Block>")
        w("</State Specific 1-RDMs>")
    elif krci_gascip is not None:
        n_states = 1
        w("<State Ensemble Metadata>")
        w(" 1")
        w(
            f" 1  {mult_2s1}  {krci_gascip['state_symmetry']}  {1.0:22.15E}  "
            f"{tot_energy:22.15E}  KRCI_GASCIP_SYM{krci_gascip['state_symmetry']}_R{krci_gascip['state_root']}"
        )
        w("</State Ensemble Metadata>")

        sc_proj = s_sym @ c_no_ao
        rdm_gascip_sc = sc_proj.T @ d_ao_l @ sc_proj
        w("<State Specific 1-RDMs>")
        w("<RDM Block>")
        w(" 1  CI_UNRELAXED")
        w(fmt_floats_5(rdm_gascip_sc.ravel(order="C")))
        w("</RDM Block>")
        w("</State Specific 1-RDMs>")
    elif mp2_unrelaxed is not None:
        n_states = 1
        w("<State Ensemble Metadata>")
        w(" 1")
        w(f" 1  {mult_2s1}  1  {1.0:22.15E}  {tot_energy:22.15E}  MP2_UNRELAXED")
        w("</State Ensemble Metadata>")

        sc_proj = s_sym @ c_no_ao
        rdm_mp2_sc = sc_proj.T @ d_ao_l @ sc_proj
        w("<State Specific 1-RDMs>")
        w("<RDM Block>")
        w(" 1  CI_UNRELAXED")
        w(fmt_floats_5(rdm_mp2_sc.ravel(order="C")))
        w("</RDM Block>")
        w("</State Specific 1-RDMs>")
    elif ccsdg_data is not None:
        n_states = 1
        w("<State Ensemble Metadata>")
        w(" 1")
        w(f" 1  {mult_2s1}  1  {1.0:22.15E}  {tot_energy:22.15E}  CCSDG_LAMBDA_UNRELAXED")
        w("</State Ensemble Metadata>")

        sc_proj = s_sym @ c_no_ao
        rdm_ccsdg_sc = sc_proj.T @ d_ao_l @ sc_proj
        w("<State Specific 1-RDMs>")
        w("<RDM Block>")
        w(" 1  CCSDG_LAMBDA_UNRELAXED")
        w(fmt_floats_5(rdm_ccsdg_sc.ravel(order="C")))
        w("</RDM Block>")
        w("</State Specific 1-RDMs>")
    else:
        n_states = 1 + len(exc_list)
        w("<State Ensemble Metadata>")
        w(f" {n_states}")
        state_irrep = krmc_natural["state_irrep"] if krmc_natural is not None else 1
        w(f" 1  {mult_2s1}  {state_irrep}  {1.0:22.15E}  {tot_energy:22.15E}  {model_str}_GS")
        for ex in exc_list:
            st_id = ex["level"] + 1
            e_exc_tot = tot_energy + ex["omega_au"]
            w(
                f" {st_id}  0  1  {0.0:22.15E}  {e_exc_tot:22.15E}  "
                f"PAMPRPRSP_{ex['sym']}_{ex['sym_idx']}"
            )
        w("</State Ensemble Metadata>")

        rdm_gs = np.diag(no_occ)
        w("<State Specific 1-RDMs>")
        w("<RDM Block>")
        w(" 1  CI_UNRELAXED")
        w(fmt_floats_5(rdm_gs.ravel(order="C")))
        w("</RDM Block>")
        w("</State Specific 1-RDMs>")

    # State Interaction Matrix Elements (KR-SA-GASSCF T-even/T-odd + PAMPRPRSP)
    si_rows: List[str] = []
    opid_map = {
        1: "DIPLEN",
        2: "DIPLEN_UNRELAXED",
        3: "ANGMOM",
        4: "SPIN_S",
        5: "DIRAC_ALPHA",
    }
    state_dipoles_summary: List[Dict[str, Any]] = []
    if sagas_data is not None and len(sagas_data["si_idx"]) > 0:
        dip_by_state: Dict[int, Dict[str, Any]] = {}
        for (bra_i, ket_i, op_id), vals4 in zip(sagas_data["si_idx"], sagas_data["si_vals"]):
            op_lbl = opid_map.get(int(op_id), f"OP_{int(op_id)}")
            si_rows.append(
                f" {int(bra_i)}  {int(ket_i)}  {op_lbl}  "
                f"{vals4[0]:22.15E}  {vals4[1]:22.15E}  {vals4[2]:22.15E}  {vals4[3]:22.15E}"
            )
            if int(bra_i) == int(ket_i):
                st_d = dip_by_state.setdefault(int(bra_i), {"state_idx": int(bra_i)})
                st_d[op_lbl] = [float(vals4[0]), float(vals4[1]), float(vals4[2])]
        for s_id in sorted(dip_by_state.keys()):
            state_dipoles_summary.append(dip_by_state[s_id])
    else:
        if out_info["dipole_au"] is not None:
            d_tot = out_info["dipole_au"]["tot"]
            d_norm = math.sqrt(sum(v * v for v in d_tot))
            si_rows.append(
                f" 1  1  DIPLEN  {d_tot[0]:22.15E}  {d_tot[1]:22.15E}  {d_tot[2]:22.15E}  {d_norm:22.15E}"
            )
    for ex in exc_list:
        tx, ty, tz = ex["tdm_x"], ex["tdm_y"], ex["tdm_z"]
        tnorm = math.sqrt(tx * tx + ty * ty + tz * tz)
        if tnorm > 0.0:
            st_id = ex["level"] + 1
            si_rows.append(
                f" 1  {st_id}  DIPLEN  {tx:22.15E}  {ty:22.15E}  {tz:22.15E}  {tnorm:22.15E}"
            )
    if si_rows:
        w("<State Interaction Matrix Elements>")
        for rline in si_rows:
            w(rline)
        w("</State Interaction Matrix Elements>")

    # -----------------------------------------------------------------------
    # Section 2.12: <Relativistic 4c and X2C Spinor Blocks>
    # -----------------------------------------------------------------------
    if native_energy_terms is not None:
        # Complete native SCF energy decomposition (DIRAC ERGCAL). It describes the SCF state;
        # a consumer may use it for another exported state only if that state's energy equals
        # the 'total' term.
        w("<AIM Native Energy Terms>")
        w(" STATE SCF")
        w(f" IDENTITY {native_energy_terms['identity']}")
        for t_name, t_val in native_energy_terms["terms"]:
            w(f" {t_name} {t_val:24.16E}")
        w("</AIM Native Energy Terms>")
    w("<Relativistic 4c and X2C Spinor Blocks>")
    w("<Relativistic Hamiltonian>")
    w(f" {ham_str}  {c_au:22.15E}")
    w("</Relativistic Hamiltonian>")
    if op_classes is not None:
        w("<AIM Two-Electron Integral Classes>")
        w(" " + " ".join(str(v) for v in op_classes))
        w("</AIM Two-Electron Integral Classes>")
    if op_ss_model is not None:
        w("<AIM Small-Small Model>")
        w(f" {op_ss_model}")
        w("</AIM Small-Small Model>")
        if op_ss_model != "NONE" and native_energy_terms is not None:
            ss_e = dict(native_energy_terms["terms"]).get("small_small_model")
            if ss_e is not None:
                w("<AIM Small-Small Model Energy Hartree>")
                w(f" {ss_e:24.16E}")
                w("</AIM Small-Small Model Energy Hartree>")
    if op_sc_charges is not None:
        w("<AIM Small Component Atomic Charges>")
        for chunk_i in range(0, len(op_sc_charges), 5):
            w(" " + " ".join(f"{val:23.15E}" for val in op_sc_charges[chunk_i : chunk_i + 5]))
        w("</AIM Small Component Atomic Charges>")
    if nuc_gnuexp is not None:
        is_gauss_nuc = bool(np.any(nuc_gnuexp > 0.0))
        w("<Nuclear Charge Distribution>")
        w(" GAUSSIAN" if is_gauss_nuc else " POINT")
        w("</Nuclear Charge Distribution>")
        w("<Nuclear Gaussian Exponents>")
        for chunk_i in range(0, len(nuc_gnuexp), 5):
            chunk = nuc_gnuexp[chunk_i : chunk_i + 5]
            w(" " + " ".join(f"{val:23.15E}" for val in chunk))
        w("</Nuclear Gaussian Exponents>")

    kramers_mode = "KU" if (
        (sagas_data is not None and sagas_data["ku_mode"])
        or max(abs(x) for x in bfield) > 1.0e-14
    ) else "KR"
    w("<Kramers Symmetry Mode>")
    w(f" {kramers_mode}")
    w("</Kramers Symmetry Mode>")

    if sagas_data is not None:
        # Convergence of the KR-SA-GASSCF orbital optimization (same tag as the native DIRAC.wfx)
        if sagas_data.get("converged") is not None:
            w("<KR-SA-GASSCF Convergence>")
            w(" CONVERGED" if sagas_data["converged"] else " NOT CONVERGED")
            w(f" {sagas_data['convergence']}")
            w("</KR-SA-GASSCF Convergence>")
        w("<GAS Subspace Specification>")
        w(
            f" {sagas_data['n_gas']}  {sagas_data['n_inactive_kp']}  "
            f"{sagas_data['n_active_elec']}"
        )
        for row_g in sagas_data["gas_table"]:
            w(f" {int(row_g[0])}  {int(row_g[1])}  {int(row_g[2])}  {int(row_g[3])}")
        w("</GAS Subspace Specification>")

    w("<Small Component Primitive Count>")
    w(f" {prim_s['n_prim']}")
    w("</Small Component Primitive Count>")
    if prim_s["n_prim"] > 0:
        w("<Small Component Primitive Centers>")
        w(fmt_ints_5(prim_s["centers"]))
        w("</Small Component Primitive Centers>")
        w("<Small Component Primitive Types>")
        w(fmt_ints_5(prim_s["types"]))
        w("</Small Component Primitive Types>")
        w("<Small Component Primitive Exponents>")
        w(fmt_floats_5(prim_s["exponents"], decimals=16))
        w("</Small Component Primitive Exponents>")

    n_spinors = 2 * n_kp
    w("<Kramers Spinor Count>")
    w(f" {n_spinors}")
    w("</Kramers Spinor Count>")

    w("<Kramers Pair Spinor Count>")
    w(f" {n_kp}")
    w("</Kramers Pair Spinor Count>")

    w("<Kramers Spinor Quaternion Coefficients>")
    for p in range(n_kp):
        w("<Kramers Pair>")
        kp_energy = f"{eig_elec[p]:22.15E}" if eig_elec is not None else "UNAVAILABLE"
        w(f" {p + 1}  {kp_energy}  {occ_elec[p]:22.15E}  {int(shid_elec[p])}")
        w("<Large Quaternion Q0 Q1 Q2 Q3>")
        ql = q_prim_l[p]
        for k in range(prim_l["n_prim"]):
            w(f" {ql[k, 0]:22.15E} {ql[k, 1]:22.15E} {ql[k, 2]:22.15E} {ql[k, 3]:22.15E}")
        w("</Large Quaternion Q0 Q1 Q2 Q3>")
        if prim_s["n_prim"] > 0:
            w("<Small Quaternion Q0 Q1 Q2 Q3>")
            qs = q_prim_s[p]
            for k in range(prim_s["n_prim"]):
                w(f" {qs[k, 0]:22.15E} {qs[k, 1]:22.15E} {qs[k, 2]:22.15E} {qs[k, 3]:22.15E}")
            w("</Small Quaternion Q0 Q1 Q2 Q3>")
        w("</Kramers Pair>")
    w("</Kramers Spinor Quaternion Coefficients>")

    # Explicit 2*n_kp Kramers spinors (<Quaternion Kramers Spinor Basis>)
    kp_igas_arr = (
        sagas_data["kp_igas"]
        if (sagas_data is not None and len(sagas_data["kp_igas"]) == n_kp)
        else (krci_gascip["kp_igas"] if krci_gascip is not None else np.maximum(0, shid_elec))
    )
    w("<Quaternion Kramers Spinor Basis>")
    for s_idx in range(n_spinors):
        kp_0 = s_idx // 2
        kbar_sign = 1 if (s_idx % 2 == 0) else -1
        occ_sp = float(np.real(dbar_sp[s_idx, s_idx]))
        w("<Spinor Number>")
        w(f" {s_idx + 1}")
        w("</Spinor Number>")
        spinor_energy = f"{eig_elec[kp_0]:22.15E}" if eig_elec is not None else "UNAVAILABLE"
        w(f" {kp_0 + 1}  {kbar_sign:+d}  {spinor_energy}  {occ_sp:22.15E}  {int(kp_igas_arr[kp_0])}")
        w("<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>")
        sl = sp_l_explicit[s_idx]
        for k in range(prim_l["n_prim"]):
            w(
                f" {sl[k, 0].real:22.15E} {sl[k, 0].imag:22.15E} "
                f"{sl[k, 1].real:22.15E} {sl[k, 1].imag:22.15E}"
            )
        w("</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>")
        if prim_s["n_prim"] > 0:
            w("<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>")
            ss = sp_s_explicit[s_idx]
            for k in range(prim_s["n_prim"]):
                w(
                    f" {ss[k, 0].real:22.15E} {ss[k, 0].imag:22.15E} "
                    f"{ss[k, 1].real:22.15E} {ss[k, 1].imag:22.15E}"
                )
            w("</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>")
    w("</Quaternion Kramers Spinor Basis>")

    def _write_aim_catalog(cat: Dict[str, Any]) -> None:
        _emit_aim_rdm_catalog_wfx_lines(cat, w, fmt_floats_5)

    sym_pgroup = meta.get("PGROUP") or out_info.get("point_group") or "C1"
    sym_boson_reps = list(meta.get("BOSON_REPS") or out_info.get("boson_reps") or [])
    sym_fermion_reps = list(meta.get("FERMION_REPS") or out_info.get("fermion_reps") or [])

    # <Kramers State Specific Spinor 1-RDMs> & <Kramers Transition Spinor 1-RDMs>
    if sagas_data is not None:
        w("<Kramers State Specific Spinor 1-RDMs>")
        for r_idx in range(sagas_data["n_roots"]):
            write_krdm(r_idx + 1, "CI_UNRELAXED", sagas_data["krdm_unrel"][r_idx])
            if sagas_data["has_zvec"]:
                write_krdm(r_idx + 1, "ZVEC_RELAXED", sagas_data["krdm_rel"][r_idx])
        w("</Kramers State Specific Spinor 1-RDMs>")

        if sagas_data["n_ktdm"] > 0:
            w("<Kramers Transition Spinor 1-RDMs>")
            for p_idx in range(sagas_data["n_ktdm"]):
                bra_s, ket_s = sagas_data["ktdm_pairs"][p_idx]
                kt = sagas_data["ktdm"][p_idx]
                w("<KTDM Block>")
                w(f" {int(bra_s)}  {int(ket_s)}  {n_spinors}")
                w("<Real Part>")
                w(fmt_floats_5(np.real(kt).ravel(order="C")))
                w("</Real Part>")
                w("<Imag Part>")
                w(fmt_floats_5(np.imag(kt).ravel(order="C")))
                w("</Imag Part>")
                w("</KTDM Block>")
            w("</Kramers Transition Spinor 1-RDMs>")
    elif krmc_natural is not None:
        w("<KRMC Natural Spinor Density Provenance>")
        w(json.dumps(krmc_natural, allow_nan=False))
        w("</KRMC Natural Spinor Density Provenance>")
        w("<Kramers State Specific Spinor 1-RDMs>")
        write_krdm(1, "KRMC_NATURAL_UNRELAXED", dbar_sp)
        w("</Kramers State Specific Spinor 1-RDMs>")
    elif krci_gascip is not None:
        w("<KRCI GASCIP Density Provenance>")
        w(json.dumps(krci_provenance, allow_nan=False))
        w("</KRCI GASCIP Density Provenance>")
        w("<Kramers State Specific Spinor 1-RDMs>")
        write_krdm(1, "KRCI_GASCIP_UNRELAXED", dbar_sp)
        w("</Kramers State Specific Spinor 1-RDMs>")
    elif mp2_unrelaxed is not None:
        w("<MP2 Unrelaxed Density Provenance>")
        w(json.dumps(mp2_provenance, allow_nan=False))
        w("</MP2 Unrelaxed Density Provenance>")
        w("<Kramers State Specific Spinor 1-RDMs>")
        write_krdm(1, "MP2_UNRELAXED", dbar_sp)
        w("</Kramers State Specific Spinor 1-RDMs>")
    elif ccsdg_data is not None:
        w("<CCSDG Density Provenance>")
        w(json.dumps(ccsdg_provenance, allow_nan=False))
        w("</CCSDG Density Provenance>")
        w("<CCSDG Density Basis Order>")
        w(CCSDG_UNRELAXED_BASIS_ORDER)
        w("</CCSDG Density Basis Order>")
        w("<Kramers State Specific Spinor 1-RDMs>")
        write_krdm(1, "CCSDG_LAMBDA_UNRELAXED", dbar_sp)
        w("</Kramers State Specific Spinor 1-RDMs>")
    elif n_spinors > 0:
        occ_sp_scf = np.real(np.diag(dbar_sp))
        is_one_elec_scf = False
        is_closed_det_scf = False
        if not ks_reference:
            if (n_elec_int == 1 and abs(float(np.sum(occ_sp_scf)) - 1.0) <= 1.0e-10
                    and float(np.max(occ_sp_scf)) <= 1.0 + 1.0e-8
                    and float(np.min(occ_sp_scf)) >= -1.0e-12):
                is_one_elec_scf = True
            elif (n_elec_int >= 2 and (n_elec_int % 2 == 0)
                  and abs(float(np.sum(occ_sp_scf)) - float(n_elec_int)) <= 1.0e-10
                  and bool(np.all(np.minimum(np.abs(occ_sp_scf), np.abs(occ_sp_scf - 1.0)) <= 1.0e-10))):
                is_closed_det_scf = True
        if is_closed_det_scf:
            scf_krdm_kind = "SCF" if (is_levy_leblond or ham_str == "NONRELATIVISTIC") else "DHF"
        else:
            scf_krdm_kind = "CI_UNRELAXED"
        state_conv_scf = (
            bool(int(meta["SCF_CONVERGED"]) != 0)
            if "SCF_CONVERGED" in meta
            else (
                bool(out_info["scf_converged"])
                if out_info.get("scf_converged") is not None
                else (tot_energy != 0.0)
            )
        )
        w("<Kramers State Specific Spinor 1-RDMs>")
        write_krdm(1, scf_krdm_kind, dbar_sp)
        w("</Kramers State Specific Spinor 1-RDMs>")
        scf_sym_str = _format_dirac_state_symmetry(
            (n_elec_int % 2) != 0, 1, sym_pgroup, sym_boson_reps, sym_fermion_reps
        )
        scf_cat = _build_scf_aim_rdm_catalog(
            n_spinors=n_spinors,
            dbar_sp=dbar_sp,
            n_elec_int=n_elec_int,
            tot_energy=tot_energy,
            mult_2s1=2 if is_one_elec_scf else mult_2s1,
            converged=state_conv_scf,
            state_symmetry=scf_sym_str,
            ham_str=ham_str,
            model_str=model_str,
            scf_krdm_kind=scf_krdm_kind,
            is_one_elec=is_one_elec_scf,
            is_closed_det=is_closed_det_scf,
            ks_reference=ks_reference,
        )
        _write_aim_catalog(scf_cat)
    # <Kramers State Specific Active 2-RDMs> (only when DIRAC ran with DIRAC_PGA_EXPORT_2RDM=1)
    if sagas_data is not None and sagas_data.get("k2rdm") is not None:
        k2 = sagas_data["k2rdm"]
        n_act_k2 = k2.shape[1]
        w("<Kramers State Specific Active 2-RDMs>")
        w(f" {sagas_data['n_roots']}  {n_act_k2}  {n_spinors}")
        w("<Active Spinor Map>")
        w(" ".join(str(int(v)) for v in sagas_data["k2rdm_map"]))
        w("</Active Spinor Map>")
        for r_idx in range(sagas_data["n_roots"]):
            w("<K2RDM Block>")
            w(f" {r_idx + 1}  CI_UNRELAXED_GAMMA_APRQ  {n_act_k2}")
            w("<Real Part>")
            w(fmt_floats_5(np.real(k2[r_idx]).ravel(order="C")))
            w("</Real Part>")
            w("<Imag Part>")
            w(fmt_floats_5(np.imag(k2[r_idx]).ravel(order="C")))
            w("</Imag Part>")
            w("</K2RDM Block>")
        w("</Kramers State Specific Active 2-RDMs>")
    if sagas_data is not None and n_spinors > 0:
        sagas_cat = _build_sagas_aim_rdm_catalog(
            sagas_data=sagas_data,
            n_spinors=n_spinors,
            n_elec_int=n_elec_int,
            model_str=model_str,
            pgroup=sym_pgroup,
            boson_reps=sym_boson_reps,
            fermion_reps=sym_fermion_reps,
        )
        _write_aim_catalog(sagas_cat)

    # <X2C Picture Change Density>: probe-point comparison of bare 2c vs PC-corrected 4c X2C / 4c-DC
    probe_pts = build_canonical_probe_points(nuc_coords)
    x2c_pc_summary: Optional[Dict[str, Any]] = None
    if x2c_pct_data is not None:
        prim_s_pc = x2c_pct_data["prim_s_pc"]
        c_pc_elec = x2c_pct_data["c_pc_all"][:, elec_mask, :]
        p_s_pc = prim_s_pc["prim_to_ao"]
        s_prim_s_pc = compute_raw_primitive_overlap(
            prim_s_pc["coords"], prim_s_pc["lmn"], prim_s_pc["exponents"]
        )
        q_pc_l = np.einsum("ka,apq->pkq", p_l, c_pc_elec[:nao_l, :, :])
        q_pc_s = np.einsum("ka,apq->pkq", p_s_pc, c_pc_elec[nao_l:, :, :])
        sp_pc_l = quat_prim_to_explicit_spinors(q_pc_l)
        sp_pc_s = quat_prim_to_explicit_spinors(q_pc_s)

        gram_pc = (
            np.einsum("piq,ij,rjq->pr", q_pc_l, s_prim_l, q_pc_l, optimize=True)
            + np.einsum("piq,ij,rjq->pr", q_pc_s, s_prim_s_pc, q_pc_s, optimize=True)
        )
        max_pc_ortho_err = float(np.max(np.abs(gram_pc - np.eye(n_kp)))) if n_kp > 0 else 0.0

        s_sp_pc_l = np.einsum("ric,ij,sjc->rs", np.conj(sp_pc_l), s_prim_l, sp_pc_l, optimize=True)
        s_sp_pc_s = np.einsum("ric,ij,sjc->rs", np.conj(sp_pc_s), s_prim_s_pc, sp_pc_s, optimize=True)
        int_pc_l = float(np.real(np.sum(dbar_sp * s_sp_pc_l.T)))
        int_pc_s = float(np.real(np.sum(dbar_sp * s_sp_pc_s.T)))

        bare_probe = eval_spinor_rdm_densities_at_points(
            nuc_coords, prim_l, prim_s, sp_l_explicit, sp_s_explicit, dbar_sp, probe_pts
        )
        pc_probe = eval_spinor_rdm_densities_at_points(
            nuc_coords, prim_l, prim_s_pc, sp_pc_l, sp_pc_s, dbar_sp, probe_pts
        )
        w("<X2C Picture Change Density>")
        w(
            f" MODE  2C_X2C_PICTURE_CHANGE  {len(probe_pts)}  "
            f"{int_psi_dag_psi:22.15E}  {int_pc_l + int_pc_s:22.15E}  "
            f"{int_pc_l:22.15E}  {int_pc_s:22.15E}  {max_pc_ortho_err:22.15E}"
        )
        for idx_pt in range(len(probe_pts)):
            px, py, pz = probe_pts[idx_pt]
            w(
                f" {px:22.15E} {py:22.15E} {pz:22.15E} "
                f"{bare_probe['psi_dag_psi'][idx_pt]:22.15E} "
                f"{pc_probe['psi_dag_psi'][idx_pt]:22.15E} "
                f"{pc_probe['psi_bar_psi'][idx_pt]:22.15E} "
                f"{pc_probe['rho_large'][idx_pt]:22.15E} "
                f"{pc_probe['rho_small'][idx_pt]:22.15E}"
            )
        w("</X2C Picture Change Density>")
        x2c_pc_summary = {
            "mode": "2C_X2C_PICTURE_CHANGE",
            "integrated_bare_2c": int_psi_dag_psi,
            "integrated_pc_psidag_psi": int_pc_l + int_pc_s,
            "integrated_pc_psibar_psi": int_pc_l - int_pc_s,
            "integrated_pc_large": int_pc_l,
            "integrated_pc_small": int_pc_s,
            "max_pc_spinor_ortho_err": max_pc_ortho_err,
            "probe_points_bohr": probe_pts.tolist(),
            "rho_2c_bare": bare_probe["psi_dag_psi"].tolist(),
            "rho_4c_pc_psidag_psi": pc_probe["psi_dag_psi"].tolist(),
            "rho_4c_pc_psibar_psi": pc_probe["psi_bar_psi"].tolist(),
            "rho_4c_pc_large": pc_probe["rho_large"].tolist(),
            "rho_4c_pc_small": pc_probe["rho_small"].tolist(),
        }
    elif has_physical_small:
        dc_probe = eval_spinor_rdm_densities_at_points(
            nuc_coords, prim_l, prim_s, sp_l_explicit, sp_s_explicit, dbar_sp, probe_pts
        )
        w("<X2C Picture Change Density>")
        w(
            f" MODE  4C_DIRAC_COULOMB_REFERENCE  {len(probe_pts)}  "
            f"{int_rho_l:22.15E}  {int_psi_dag_psi:22.15E}  "
            f"{int_rho_l:22.15E}  {int_rho_s:22.15E}  {max_ortho_err:22.15E}"
        )
        for idx_pt in range(len(probe_pts)):
            px, py, pz = probe_pts[idx_pt]
            w(
                f" {px:22.15E} {py:22.15E} {pz:22.15E} "
                f"{dc_probe['rho_large'][idx_pt]:22.15E} "
                f"{dc_probe['psi_dag_psi'][idx_pt]:22.15E} "
                f"{dc_probe['psi_bar_psi'][idx_pt]:22.15E} "
                f"{dc_probe['rho_large'][idx_pt]:22.15E} "
                f"{dc_probe['rho_small'][idx_pt]:22.15E}"
            )
        w("</X2C Picture Change Density>")
        x2c_pc_summary = {
            "mode": "4C_DIRAC_COULOMB_REFERENCE",
            "integrated_large_only": int_rho_l,
            "integrated_4c_psidag_psi": int_psi_dag_psi,
            "integrated_4c_psibar_psi": int_psi_bar_psi,
            "integrated_4c_large": int_rho_l,
            "integrated_4c_small": int_rho_s,
            "probe_points_bohr": probe_pts.tolist(),
            "rho_large_only": dc_probe["rho_large"].tolist(),
            "rho_4c_psidag_psi": dc_probe["psi_dag_psi"].tolist(),
            "rho_4c_psibar_psi": dc_probe["psi_bar_psi"].tolist(),
            "rho_4c_large": dc_probe["rho_large"].tolist(),
            "rho_4c_small": dc_probe["rho_small"].tolist(),
        }

    w("<Relativistic Density Invariants Summary>")
    w(f" Integrated_PsiDag_Psi  {int_psi_dag_psi:22.15E}")
    w(f" Integrated_PsiBar_Psi  {int_psi_bar_psi:22.15E}")
    w(f" Integrated_Large_RhoL  {int_rho_l:22.15E}")
    w(f" Integrated_Small_RhoS  {int_rho_s:22.15E}")
    w(f" Max_Spinor_Orthonormality_Error  {max_ortho_err:22.15E}")
    w(f" Max_Scalar_NO_Orthonormality_Error  {max_no_ortho_err:22.15E}")
    w("</Relativistic Density Invariants Summary>")

    w("<Relativistic Response Properties>")
    if london_flag or has_gauge_origin:
        w("<Magnetic Gauge Metadata>")
        w(f" LONDON_GIAO {1 if london_flag else 0}")
        w(f" GAGORG {1 if has_gauge_origin else 0} {gauge_origin[0]:22.15E} {gauge_origin[1]:22.15E} {gauge_origin[2]:22.15E}")
        w("</Magnetic Gauge Metadata>")
    if xlr_freqs:
        w("<Linear Response Frequencies>")
        damp_use = xlr_dmpfrlr if xlr_imfreq else 0.0
        w(f" {len(xlr_freqs)} {1 if xlr_imfreq else 0} {damp_use:22.15E}")
        for idx_f, w_au in enumerate(xlr_freqs, start=1):
            w(f" {idx_f} {w_au:22.15E}")
        w("</Linear Response Frequencies>")
    if out_info["dipole_au"] is not None:
        dp = out_info["dipole_au"]
        w("<Dipole Moment AU>")
        w(
            f" {dp['elec'][0]:22.15E} {dp['elec'][1]:22.15E} {dp['elec'][2]:22.15E}"
            f" {dp['nuc'][0]:22.15E} {dp['nuc'][1]:22.15E} {dp['nuc'][2]:22.15E}"
            f" {dp['tot'][0]:22.15E} {dp['tot'][1]:22.15E} {dp['tot'][2]:22.15E}"
        )
        w("</Dipole Moment AU>")

    if exc_list:
        w("<Relativistic Excitations>")
        w(f" {len(exc_list)}")
        for ex in exc_list:
            w(
                f" {ex['level']:4d}  {ex['sym']:6s}  {ex['omega_au']:22.15E}  "
                f"{ex['omega_ev']:22.15E}  {ex['f_length']:22.15E}  {ex['f_velocity']:22.15E}  "
                f"{ex['tdm_x']:22.15E}  {ex['tdm_y']:22.15E}  {ex['tdm_z']:22.15E}"
            )
        w("</Relativistic Excitations>")

    if out_info["polarizabilities"]:
        w("<Dynamic Polarizability Tensors>")
        w(f" {len(out_info['polarizabilities'])}")
        for pol in out_info["polarizabilities"]:
            w(
                f" {pol['omega_au']:22.15E}  {pol['xx']:22.15E}  {pol['xy']:22.15E}  "
                f"{pol['xz']:22.15E}  {pol['yy']:22.15E}  {pol['yz']:22.15E}  "
                f"{pol['zz']:22.15E}  {pol['iso']:22.15E}  {pol['aniso']:22.15E}"
            )
        w("</Dynamic Polarizability Tensors>")

    if out_info["nmr_shieldings"]:
        out_info["nmr_shieldings"] = out_info["nmr_shieldings"][:n_nuc]
        w("<NMR Shielding Tensors PPM>")
        w(f" {len(out_info['nmr_shieldings'])}")
        for sh in out_info["nmr_shieldings"]:
            t = sh["tensor"]
            w(
                f" {sh['atom_index']:4d}  {sh['label']:8s}  {sh['sigma_iso']:22.15E}  "
                f"{sh['sigma_dia']:22.15E}  {sh['sigma_para']:22.15E}  "
                f"{t[0][0]:22.15E}  {t[0][1]:22.15E}  {t[0][2]:22.15E}  "
                f"{t[1][0]:22.15E}  {t[1][1]:22.15E}  {t[1][2]:22.15E}  "
                f"{t[2][0]:22.15E}  {t[2][1]:22.15E}  {t[2][2]:22.15E}"
            )
        w("</NMR Shielding Tensors PPM>")

    if out_info["epv_au"] is not None:
        w("<Parity Violating Energy AU>")
        w(f" {out_info['epv_au']:22.15E}")
        w("</Parity Violating Energy AU>")

    w("</Relativistic Response Properties>")
    w("</Relativistic 4c and X2C Spinor Blocks>")
    w("<End of WFX File>")

    os.makedirs(os.path.dirname(os.path.abspath(wfx_path)), exist_ok=True)
    with open(wfx_path, "w", encoding="utf-8") as fw:
        fw.write("\n".join(out_lines) + "\n")
    vnn_val = out_info["energies"].get("vnn")
    if vnn_val is None:
        vnn_val = _compute_nuclear_repulsion_energy(nuc_charges, nuc_coords)
    if wfx_h5_path:
        write_aimh5_from_wfx(
            wfx_path,
            wfx_h5_path,
            smat_l=s_prim_l,
            smat_s=s_prim_s if prim_s["n_prim"] > 0 else None,
            potnuc=float(vnn_val),
        )

    nuc_field_shift = -float(np.dot(nuc_charges, nuc_coords @ np.asarray(efield)))
    summary = {
        "wfx_path": os.path.abspath(wfx_path),
        **({"wfx_h5_path": os.path.abspath(wfx_h5_path)} if wfx_h5_path else {}),
        "hamiltonian": ham_str,
        "model": model_str,
        "c_au": c_au,
        "geometry_source": geometry_source,
        **({"krmc_natural_density": krmc_natural} if krmc_natural is not None else {}),
        **({"krci_gascip_density": krci_provenance} if krci_provenance is not None else {}),
        **({"mp2_unrelaxed_density": mp2_provenance} if mp2_provenance is not None else {}),
        **({"ccsdg_density": ccsdg_provenance} if ccsdg_provenance is not None else {}),
        "n_nuclei": n_nuc,
        "n_electrons": n_elec_int,
        "n_prim_large": int(prim_l["n_prim"]),
        "n_prim_small": int(prim_s["n_prim"]),
        "n_kramers_pairs": n_kp,
        "n_scalar_mos": n_mo_scalar,
        "energy_dirac_au": tot_energy,
        "energy_total_with_nuc_field_au": tot_energy + nuc_field_shift,
        "vnn_au": out_info["energies"].get("vnn"),
        "efield_au": efield,
        "bfield_au": bfield,
        "integrated_psi_dag_psi": int_psi_dag_psi,
        "integrated_psi_bar_psi": int_psi_bar_psi,
        "integrated_rho_large": int_rho_l,
        "integrated_rho_small": int_rho_s,
        "electron_count_error": abs(int_psi_dag_psi - n_elec_float),
        "max_spinor_orthonormality_error": max_ortho_err,
        "max_scalar_no_orthonormality_error": max_no_ortho_err,
        "occupied_kramers_energies_au": (
            None if eig_elec is None else [
                float(eig_elec[p]) for p in range(n_kp) if occ_elec[p] > 1e-8
            ]
        ),
        "first_virtual_kramers_energies_au": (
            None if eig_elec is None else [
                float(eig_elec[p]) for p in range(n_kp) if occ_elec[p] <= 1e-8
            ][:6]
        ),
        "standard_scalar_projection_trace": scalar_projection_trace,
        "standard_scalar_projection_trace_error": scalar_projection_trace_error,
        "standard_scalar_projection_max_density_error": scalar_projection_max_density_error,
        "krci_gascip_rdm_hermiticity_error": (
            krci_gascip["hermiticity_error"] if krci_gascip is not None else None
        ),
        "mp2_unrelaxed_rdm_hermiticity_error": (
            mp2_unrelaxed["matrix_hermiticity_error"] if mp2_unrelaxed is not None else None
        ),
        "ccsdg_rdm_hermiticity_error": (
            ccsdg_data["hermiticity_error"] if ccsdg_data is not None else None
        ),
        "dipole_au": out_info["dipole_au"],
        "dropped_output_properties": dropped_out_props,
        "excitations": exc_list,
        "polarizabilities": out_info["polarizabilities"],
        "nmr_shieldings": out_info["nmr_shieldings"],
        "epv_au": out_info["epv_au"],
        "kramers_mode": kramers_mode,
        "x2c_picture_change": x2c_pc_summary,
        "kr_sagasscf": (
            {
                "n_gas": sagas_data["n_gas"],
                "n_inactive_kp": sagas_data["n_inactive_kp"],
                "n_active_kp": sagas_data["n_active_kp"],
                "n_active_elec": sagas_data["n_active_elec"],
                "n_spinors": sagas_data["n_spinors"],
                "n_roots": sagas_data["n_roots"],
                "sa_energy_au": sagas_data["sa_energy"],
                "gnorm": sagas_data["gnorm"],
                "converged": sagas_data.get("converged"),
                "convergence": sagas_data.get("convergence", ""),
                "gas_table": sagas_data["gas_table"].tolist(),
                "weights": sagas_data["weights"].tolist(),
                "state_energies_au": sagas_data["energies"].tolist(),
                "state_energies_with_nuc_field_au": (
                    sagas_data["energies"] + nuc_field_shift
                ).tolist(),
                "state_dipoles": state_dipoles_summary,
            }
            if sagas_data is not None
            else None
        ),
    }
    if summary_json_path:
        os.makedirs(os.path.dirname(os.path.abspath(summary_json_path)), exist_ok=True)
        with open(summary_json_path, "w", encoding="utf-8") as fj:
            json.dump(summary, fj, indent=2)
    return summary


# ---------------------------------------------------------------------------
# Reader & Real-Space Evaluator for Verification against DIRAC VISUAL
# ---------------------------------------------------------------------------
def parse_expanded_wfx_relativistic(wfx_path: str) -> Dict[str, Any]:
    """Parses a PGA-WFX-2.0 file back from disk for independent real-space verification."""
    with open(wfx_path, "r", encoding="utf-8") as f:
        text = f.read()

    def extract_tag(tag: str, src: str = text) -> Optional[str]:
        m = re.search(rf"<{re.escape(tag)}>\s*(.*?)\s*</{re.escape(tag)}>", src, re.DOTALL)
        return m.group(1) if m else None

    n_nuc = int(extract_tag("Number of Nuclei"))
    n_elec = int(extract_tag("Number of Electrons"))
    coords = np.fromstring(extract_tag("Nuclear Cartesian Coordinates"), sep=" ").reshape(n_nuc, 3)

    p_cent_l = np.fromstring(extract_tag("Primitive Centers"), sep=" ", dtype=int)
    p_type_l = np.fromstring(extract_tag("Primitive Types"), sep=" ", dtype=int)
    p_exp_l = np.fromstring(extract_tag("Primitive Exponents"), sep=" ", dtype=np.float64)

    ham_parts = extract_tag("Relativistic Hamiltonian").split()
    ham_str = ham_parts[0]
    c_au = float(ham_parts[1])

    n_prim_s = int(extract_tag("Small Component Primitive Count"))
    if n_prim_s > 0:
        p_cent_s = np.fromstring(extract_tag("Small Component Primitive Centers"), sep=" ", dtype=int)
        p_type_s = np.fromstring(extract_tag("Small Component Primitive Types"), sep=" ", dtype=int)
        p_exp_s = np.fromstring(extract_tag("Small Component Primitive Exponents"), sep=" ", dtype=np.float64)
    else:
        p_cent_s = np.zeros(0, dtype=int)
        p_type_s = np.zeros(0, dtype=int)
        p_exp_s = np.zeros(0, dtype=np.float64)

    n_kp = int(extract_tag("Kramers Pair Spinor Count"))
    kp_block = extract_tag("Kramers Spinor Quaternion Coefficients")
    kp_matches = re.findall(r"<Kramers Pair>\s*(.*?)\s*</Kramers Pair>", kp_block, re.DOTALL)
    if len(kp_matches) != n_kp:
        raise ValueError(f"Expected {n_kp} Kramers pairs, found {len(kp_matches)}")

    kp_energies = np.zeros(n_kp, dtype=np.float64)
    kp_occs = np.zeros(n_kp, dtype=np.float64)
    q_l = np.zeros((n_kp, len(p_exp_l), 4), dtype=np.float64)
    q_s = np.zeros((n_kp, n_prim_s, 4), dtype=np.float64)
    for p, blk in enumerate(kp_matches):
        first_line = blk.splitlines()[0].split()
        kp_energies[p] = np.nan if first_line[1] == "UNAVAILABLE" else float(first_line[1])
        kp_occs[p] = float(first_line[2])
        ql_txt = extract_tag("Large Quaternion Q0 Q1 Q2 Q3", blk)
        q_l[p] = np.fromstring(ql_txt, sep=" ", dtype=np.float64).reshape(len(p_exp_l), 4)
        if n_prim_s > 0:
            qs_txt = extract_tag("Small Quaternion Q0 Q1 Q2 Q3", blk)
            q_s[p] = np.fromstring(qs_txt, sep=" ", dtype=np.float64).reshape(n_prim_s, 4)

    # Also parse standard core NOs
    no_occs = np.fromstring(extract_tag("Molecular Orbital Occupation Numbers"), sep=" ", dtype=np.float64)
    mo_blk = extract_tag("Molecular Orbital Primitive Coefficients")
    mo_parts = re.split(r"<MO Number>\s*\d+\s*</MO Number>", mo_blk)
    mo_Parts_clean = [s.strip() for s in mo_parts if s.strip()]
    c_no = np.column_stack([np.fromstring(s, sep=" ", dtype=np.float64) for s in mo_Parts_clean])

    # Parse new Phase-2 KR-SA-GASSCF & explicit spinor blocks when present
    kramers_mode = (extract_tag("Kramers Symmetry Mode") or "KR").strip()
    n_spinors_txt = extract_tag("Kramers Spinor Count")
    n_spinors = int(n_spinors_txt) if n_spinors_txt else (2 * n_kp)

    conv_txt = extract_tag("KR-SA-GASSCF Convergence")
    sagas_convergence = None
    if conv_txt:
        clines = [ln.strip() for ln in conv_txt.strip().splitlines() if ln.strip()]
        sagas_convergence = {"converged": clines[0] == "CONVERGED", "text": " ".join(clines[1:])}

    gas_spec = None
    gas_txt = extract_tag("GAS Subspace Specification")
    if gas_txt:
        glines = [ln.split() for ln in gas_txt.strip().splitlines() if ln.strip()]
        n_gas = int(glines[0][0])
        gas_spec = {
            "n_gas": n_gas,
            "n_inactive_kp": int(glines[0][1]),
            "n_active_elec": int(glines[0][2]),
            "subspaces": [[int(x) for x in row] for row in glines[1 : 1 + n_gas]],
        }

    sp_basis_l = None
    sp_basis_s = None
    sp_blk = extract_tag("Quaternion Kramers Spinor Basis")
    if sp_blk:
        sp_parts = re.split(r"<Spinor Number>\s*\d+\s*</Spinor Number>", sp_blk)
        sp_clean = [s.strip() for s in sp_parts if s.strip()]
        sp_basis_l = np.zeros((len(sp_clean), len(p_exp_l), 2), dtype=np.complex128)
        sp_basis_s = np.zeros((len(sp_clean), n_prim_s, 2), dtype=np.complex128)
        for s_i, s_txt in enumerate(sp_clean):
            sl_txt = extract_tag("Large Spinor AlphaRe AlphaIm BetaRe BetaIm", s_txt)
            sl_arr = np.fromstring(sl_txt, sep=" ", dtype=np.float64).reshape(len(p_exp_l), 4)
            sp_basis_l[s_i, :, 0] = sl_arr[:, 0] + 1j * sl_arr[:, 1]
            sp_basis_l[s_i, :, 1] = sl_arr[:, 2] + 1j * sl_arr[:, 3]
            if n_prim_s > 0:
                ss_txt = extract_tag("Small Spinor AlphaRe AlphaIm BetaRe BetaIm", s_txt)
                ss_arr = np.fromstring(ss_txt, sep=" ", dtype=np.float64).reshape(n_prim_s, 4)
                sp_basis_s[s_i, :, 0] = ss_arr[:, 0] + 1j * ss_arr[:, 1]
                sp_basis_s[s_i, :, 1] = ss_arr[:, 2] + 1j * ss_arr[:, 3]

    state_weights: List[float] = []
    ens_txt = extract_tag("State Ensemble Metadata")
    if ens_txt:
        elines = [ln.split() for ln in ens_txt.strip().splitlines() if ln.strip()]
        if len(elines) >= 2:
            n_st_e = int(elines[0][0])
            for row_e in elines[1 : 1 + n_st_e]:
                state_weights.append(float(row_e[3]))

    krdm_blocks: List[Dict[str, Any]] = []
    krdm_sec = extract_tag("Kramers State Specific Spinor 1-RDMs")
    if krdm_sec:
        for blk in re.findall(r"<KRDM Block>\s*(.*?)\s*</KRDM Block>", krdm_sec, re.DOTALL):
            hdr = blk.splitlines()[0].split()
            st_i, kind_s, n_sp_b = int(hdr[0]), hdr[1], int(hdr[2])
            re_m = np.fromstring(extract_tag("Real Part", blk), sep=" ").reshape(n_sp_b, n_sp_b)
            im_m = np.fromstring(extract_tag("Imag Part", blk), sep=" ").reshape(n_sp_b, n_sp_b)
            krdm_blocks.append({"state": st_i, "kind": kind_s, "rdm": re_m + 1j * im_m})

    krmc_txt = extract_tag("KRMC Natural Spinor Density Provenance")
    krmc_natural_density = json.loads(krmc_txt) if krmc_txt else None
    if krmc_natural_density is not None and not isinstance(krmc_natural_density, dict):
        raise ValueError("KR-MCSCF natural spinor density provenance must be an object.")

    krci_txt = extract_tag("KRCI GASCIP Density Provenance")
    krci_gascip_density = json.loads(krci_txt) if krci_txt else None
    if krci_gascip_density is not None:
        if not isinstance(krci_gascip_density, dict):
            raise ValueError("KRCI GASCIP density provenance must be an object.")
        required_krci_keys = {
            "wfx_state", "state_root", "state_symmetry", "energy_hartree", "energy_convention",
            "electron_count", "basis_order", "rdm_convention", "rdm_block_type",
        }
        if required_krci_keys.difference(krci_gascip_density):
            raise ValueError("KRCI GASCIP density provenance is missing required state metadata.")
        if (krci_gascip_density["wfx_state"] != 1
                or krci_gascip_density["rdm_block_type"] != "KRCI_GASCIP_UNRELAXED"
                or krci_gascip_density["basis_order"] != KRCI_GASCIP_BASIS_ORDER
                or krci_gascip_density["rdm_convention"] != KRCI_GASCIP_RDM_CONVENTION
                or krci_gascip_density["energy_convention"] != KRCI_GASCIP_ENERGY_CONVENTION):
            raise ValueError("KRCI GASCIP density provenance does not match the converter contract.")
        if (len(krdm_blocks) != 1 or krdm_blocks[0]["state"] != 1
                or krdm_blocks[0]["kind"] != "KRCI_GASCIP_UNRELAXED"
                or krdm_blocks[0]["rdm"].shape != (n_spinors, n_spinors)):
            raise ValueError("KRCI GASCIP WFX must contain only one full-space selected-root KRDM block.")

    mp2_txt = extract_tag("MP2 Unrelaxed Density Provenance")
    mp2_unrelaxed_density = json.loads(mp2_txt) if mp2_txt else None
    if mp2_unrelaxed_density is not None:
        if not isinstance(mp2_unrelaxed_density, dict):
            raise ValueError("MP2 unrelaxed density provenance must be an object.")
        required_mp2_keys = {
            "wfx_state", "kind", "method", "energy_hartree", "energy_convention",
            "reference_density_added", "reference_electrons", "density_trace", "basis_group",
            "basis_order", "rdm_convention", "rdm_block_type", "matrix_layout",
        }
        if required_mp2_keys.difference(mp2_unrelaxed_density):
            raise ValueError("MP2 unrelaxed density provenance is missing required source metadata.")
        if (mp2_unrelaxed_density["wfx_state"] != 1
                or mp2_unrelaxed_density["kind"] != "MP2_UNRELAXED"
                or mp2_unrelaxed_density["rdm_block_type"] != "MP2_UNRELAXED"
                or mp2_unrelaxed_density["method"] != "MP2"
                or mp2_unrelaxed_density["energy_convention"] != MP2_UNRELAXED_ENERGY_CONVENTION
                or mp2_unrelaxed_density["basis_order"] != MP2_UNRELAXED_BASIS_ORDER
                or mp2_unrelaxed_density["rdm_convention"] != MP2_UNRELAXED_RDM_CONVENTION
                or mp2_unrelaxed_density["matrix_layout"] != "Fortran DMO(i,j,k); scalar k=IPQTOQ(1,0); full size"
                or mp2_unrelaxed_density["reference_density_added"] != 1
                or "state_root" in mp2_unrelaxed_density
                or "state_symmetry" in mp2_unrelaxed_density):
            raise ValueError("MP2 unrelaxed density provenance does not match the converter contract.")
        reference_electrons = float(mp2_unrelaxed_density["reference_electrons"])
        density_trace = float(mp2_unrelaxed_density["density_trace"])
        energy_hartree = float(mp2_unrelaxed_density["energy_hartree"])
        if (not math.isfinite(reference_electrons) or not math.isfinite(density_trace)
                or not math.isfinite(energy_hartree) or abs(density_trace - reference_electrons) > 1.0e-8):
            raise ValueError("MP2 unrelaxed density provenance has invalid energy or electron-trace metadata.")
        if n_elec != int(round(reference_electrons)):
            raise ValueError("MP2 scalar WFX electron count disagrees with the native reference count.")
        if (len(krdm_blocks) != 1 or krdm_blocks[0]["state"] != 1
                or krdm_blocks[0]["kind"] != "MP2_UNRELAXED"
                or n_spinors < 2 or n_spinors % 2
                or krdm_blocks[0]["rdm"].shape != (n_spinors, n_spinors)):
            raise ValueError("MP2 WFX must contain exactly one full-space ordinal-1 MP2_UNRELAXED KRDM block.")
        mp2_rdm = krdm_blocks[0]["rdm"]
        pair_residual = max(
            float(np.max(np.abs(mp2_rdm[0::2, 0::2] - mp2_rdm[1::2, 1::2]))),
            float(np.max(np.abs(mp2_rdm[0::2, 1::2]))),
            float(np.max(np.abs(mp2_rdm[1::2, 0::2]))),
        )
        if (not np.all(np.isfinite(mp2_rdm))
                or np.max(np.abs(mp2_rdm - mp2_rdm.conj().T)) > 1.0e-9
                or abs(np.trace(mp2_rdm) - reference_electrons) > 1.0e-8
                or pair_residual > 1.0e-9):
            raise ValueError("MP2 WFX spinor 1-RDM fails the Hermiticity, electron-trace, or paired-block check.")

    ccsdg_txt = extract_tag("CCSDG Density Provenance")
    ccsdg_basis_order_source = extract_tag("CCSDG Density Basis Order")
    ccsdg_provenance: Optional[Dict[str, Any]] = None
    ccsdg_basis_order: Optional[str] = None
    if ccsdg_txt:
        ccsdg_blocks = [b for b in krdm_blocks if b["kind"] == "CCSDG_LAMBDA_UNRELAXED"]
        if (len(ccsdg_blocks) != 1 or len(krdm_blocks) != 1 or ccsdg_blocks[0]["state"] != 1
                or ccsdg_blocks[0]["rdm"].shape != (n_spinors, n_spinors)):
            raise ValueError("CCSDG WFX must contain one full-space selected-state KRDM block.")
        ccsdg_rdm = ccsdg_blocks[0]["rdm"]
        ccsdg_rdm_eigenvalues = np.linalg.eigvalsh(ccsdg_rdm)
        ccsdg_rdm_hermiticity_error = float(np.max(np.abs(ccsdg_rdm - ccsdg_rdm.conj().T)))

        if ccsdg_txt.lstrip().startswith("{"):
            ccsdg_provenance = json.loads(ccsdg_txt)
            ccsdg_basis_order = ccsdg_basis_order_source
            if not isinstance(ccsdg_provenance, dict):
                raise ValueError("CCSDG density provenance must be a JSON object.")
            required_ccsdg_keys = {
                "wfx_state", "kind", "rdm_block_type", "method", "energy_hartree", "energy_convention",
                "n_electrons_reference", "n_open_shells", "electron_count", "basis_order", "rdm_convention",
                "amplitude_rms", "amplitude_tolerance", "lambda_rms", "lambda_tolerance",
                "amplitude_iterations", "lambda_iterations", "density_basis", "density_nz", "n_spinors",
                "n_mo", "n_fsym", "n_positronic", "c1_column_to_native_mo",
                "rdm_hermiticity_error", "natural_spinor_occupation_min", "natural_spinor_occupation_max",
            }
            if required_ccsdg_keys.difference(ccsdg_provenance):
                raise ValueError("CCSDG density provenance is missing required state or convergence metadata.")
            if (ccsdg_provenance["basis_order"] != CCSDG_UNRELAXED_BASIS_ORDER
                    or ccsdg_basis_order != CCSDG_UNRELAXED_BASIS_ORDER
                    or ccsdg_provenance["density_basis"] != "DIRAC Kramers-spinor MO basis mapped to C1 electron-pair order"
                    or ccsdg_provenance["density_nz"] not in (1, 2, 4)
                    or ccsdg_provenance["n_spinors"] != n_spinors
                    or ccsdg_provenance["n_mo"] <= 0 or ccsdg_provenance["n_fsym"] <= 0
                    or ccsdg_provenance["n_positronic"] < 0
                    or ccsdg_provenance["n_spinors"] != 2 * (ccsdg_provenance["n_mo"] - ccsdg_provenance["n_positronic"])):
                raise ValueError("CCSDG density provenance does not match the supported basis-order contract.")
            native_map = np.asarray(ccsdg_provenance["c1_column_to_native_mo"], dtype=np.int64)
            if (native_map.shape != (ccsdg_provenance["n_mo"],)
                    or np.any(native_map < 1) or np.any(native_map > ccsdg_provenance["n_mo"])
                    or np.unique(native_map).size != ccsdg_provenance["n_mo"]):
                raise ValueError("CCSDG WFX mo_index_C1 provenance is not a 1-based MO permutation.")
        else:
            # Earlier native and converter WFX files used a compact two-line record.
            # Preserve support for those files while normalizing their verified fields.
            provenance_lines = [line.split() for line in ccsdg_txt.strip().splitlines() if line.strip()]
            legacy_basis_lines = [line.strip() for line in (ccsdg_basis_order_source or "").splitlines() if line.strip()]
            expected_legacy_basis = [
                "DIRAC quaternion MO order: irrep-major Kramers pairs",
                "Spinor index 2p-1 is unbarred; 2p is barred",
                "Exported C1 pair p maps to source pair mo_index_C1[p]; positronic pairs excluded",
            ]
            if (len(provenance_lines) != 2 or provenance_lines[0] != ["CCSDG_LAMBDA_UNRELAXED"]
                    or len(provenance_lines[1]) != 9 or legacy_basis_lines != expected_legacy_basis):
                raise ValueError("Legacy CCSDG density provenance or basis order is malformed.")
            values = provenance_lines[1]
            try:
                n_ref, n_open = int(values[0]), int(values[1])
                electron_count = float(values[2])
                amp_rms, amp_tol, lambda_rms, lambda_tol = map(float, values[3:7])
                amp_iterations, lambda_iterations = int(values[7]), int(values[8])
            except (TypeError, ValueError, OverflowError) as exc:
                raise ValueError("Legacy CCSDG density convergence metadata is malformed.") from exc
            ccsdg_provenance = {
                "wfx_state": 1,
                "kind": "CCSDG_LAMBDA_UNRELAXED",
                "rdm_block_type": "CCSDG_LAMBDA_UNRELAXED",
                "method": "CCSDG",
                "energy_hartree": None,
                "energy_convention": "not stored in the legacy native WFX handoff",
                "n_electrons_reference": n_ref,
                "n_open_shells": n_open,
                "electron_count": electron_count,
                "basis_order": CCSDG_UNRELAXED_BASIS_ORDER,
                "basis_order_source": "\n".join(legacy_basis_lines),
                "rdm_convention": CCSDG_UNRELAXED_RDM_CONVENTION,
                "amplitude_rms": amp_rms,
                "amplitude_tolerance": amp_tol,
                "amplitude_iterations": amp_iterations,
                "lambda_rms": lambda_rms,
                "lambda_tolerance": lambda_tol,
                "lambda_iterations": lambda_iterations,
                "density_basis": "legacy native quaternion spinor order; C1 mo_index_C1 mapping declared",
                "density_nz": None,
                "n_spinors": n_spinors,
                "rdm_hermiticity_error": ccsdg_rdm_hermiticity_error,
                "natural_spinor_occupation_min": float(ccsdg_rdm_eigenvalues[0]),
                "natural_spinor_occupation_max": float(ccsdg_rdm_eigenvalues[-1]),
                "legacy_native_metadata": True,
            }
            ccsdg_basis_order = CCSDG_UNRELAXED_BASIS_ORDER

        if (ccsdg_provenance["wfx_state"] != 1
                or ccsdg_provenance["kind"] != "CCSDG_LAMBDA_UNRELAXED"
                or ccsdg_provenance["rdm_block_type"] != "CCSDG_LAMBDA_UNRELAXED"
                or ccsdg_provenance["method"] != "CCSDG"
                or ccsdg_provenance["basis_order"] != CCSDG_UNRELAXED_BASIS_ORDER
                or ccsdg_provenance["rdm_convention"] != CCSDG_UNRELAXED_RDM_CONVENTION
                or ccsdg_provenance["n_open_shells"] != 0):
            raise ValueError("CCSDG density provenance does not match the supported converter contract.")
        numeric_ccsdg = np.asarray([
            ccsdg_provenance["electron_count"], ccsdg_provenance["amplitude_rms"],
            ccsdg_provenance["amplitude_tolerance"], ccsdg_provenance["lambda_rms"],
            ccsdg_provenance["lambda_tolerance"], ccsdg_provenance["rdm_hermiticity_error"],
            ccsdg_provenance["natural_spinor_occupation_min"],
            ccsdg_provenance["natural_spinor_occupation_max"],
        ], dtype=np.float64)
        if not ccsdg_provenance.get("legacy_native_metadata", False):
            energy = ccsdg_provenance["energy_hartree"]
            if not math.isfinite(float(energy)):
                raise ValueError("CCSDG WFX provenance has a non-finite energy.")
        if (not np.all(np.isfinite(numeric_ccsdg))
                or ccsdg_provenance["amplitude_iterations"] < 0
                or ccsdg_provenance["lambda_iterations"] < 0
                or ccsdg_provenance["amplitude_tolerance"] <= 0.0
                or ccsdg_provenance["lambda_tolerance"] <= 0.0
                or ccsdg_provenance["amplitude_rms"] < 0.0
                or ccsdg_provenance["amplitude_rms"] > ccsdg_provenance["amplitude_tolerance"]
                or ccsdg_provenance["lambda_rms"] < 0.0
                or ccsdg_provenance["lambda_rms"] > ccsdg_provenance["lambda_tolerance"]
                or ccsdg_provenance["rdm_hermiticity_error"] > 1.0e-9):
            raise ValueError("CCSDG density provenance contains invalid convergence or Hermiticity values.")
        reference_electrons = float(ccsdg_provenance["n_electrons_reference"])
        if (reference_electrons <= 0.0
                or abs(reference_electrons - ccsdg_provenance["electron_count"]) > 1.0e-8
                or n_elec != int(round(reference_electrons))):
            raise ValueError("CCSDG WFX electron count disagrees with its native density provenance.")
        if (not np.all(np.isfinite(ccsdg_rdm))
                or ccsdg_rdm_hermiticity_error > 1.0e-9
                or abs(np.trace(ccsdg_rdm).real - reference_electrons) > 1.0e-8
                or ccsdg_rdm_eigenvalues[0] < -1.0e-8
                or ccsdg_rdm_eigenvalues[-1] > 1.0 + 1.0e-8):
            raise ValueError("CCSDG WFX spinor 1-RDM fails Hermiticity, trace, or natural-occupation checks.")

    ktdm_blocks: List[Dict[str, Any]] = []
    ktdm_sec = extract_tag("Kramers Transition Spinor 1-RDMs")
    if ktdm_sec:
        for blk in re.findall(r"<KTDM Block>\s*(.*?)\s*</KTDM Block>", ktdm_sec, re.DOTALL):
            hdr = blk.splitlines()[0].split()
            bra_i, ket_i, n_sp_b = int(hdr[0]), int(hdr[1]), int(hdr[2])
            re_m = np.fromstring(extract_tag("Real Part", blk), sep=" ").reshape(n_sp_b, n_sp_b)
            im_m = np.fromstring(extract_tag("Imag Part", blk), sep=" ").reshape(n_sp_b, n_sp_b)
            ktdm_blocks.append({"bra": bra_i, "ket": ket_i, "tdm": re_m + 1j * im_m})

    # Optional state-specific active-space 2-RDMs: Gamma_{pqrs} = <a+_p a+_r a_s a_q> in active-spinor index order
    k2rdm_blocks: List[Dict[str, Any]] = []
    k2rdm_map = None
    k2_sec = extract_tag("Kramers State Specific Active 2-RDMs")
    if k2_sec:
        map_txt = extract_tag("Active Spinor Map", k2_sec)
        k2rdm_map = np.fromstring(map_txt, sep=" ", dtype=float).astype(int)
        for blk in re.findall(r"<K2RDM Block>\s*(.*?)\s*</K2RDM Block>", k2_sec, re.DOTALL):
            hdr = blk.splitlines()[0].split()
            st_i, kind_s, n_a = int(hdr[0]), hdr[1], int(hdr[2])
            re_t = np.fromstring(extract_tag("Real Part", blk), sep=" ").reshape((n_a,) * 4)
            im_t = np.fromstring(extract_tag("Imag Part", blk), sep=" ").reshape((n_a,) * 4)
            k2rdm_blocks.append({"state": st_i, "kind": kind_s, "gamma": re_t + 1j * im_t})

    x2c_pc_block = None
    x2c_txt = extract_tag("X2C Picture Change Density")
    if x2c_txt:
        xlines = [ln.split() for ln in x2c_txt.strip().splitlines() if ln.strip()]
        hdr = xlines[0]
        rows = np.array([[float(v) for v in r] for r in xlines[1:]], dtype=np.float64)
        x2c_pc_block = {
            "mode": hdr[1],
            "n_points": int(hdr[2]),
            "header_vals": [float(v) for v in hdr[3:]],
            "table": rows,
        }

    return {
        "hamiltonian": ham_str,
        "kramers_mode": kramers_mode,
        "c_au": c_au,
        "n_nuc": n_nuc,
        "n_elec": n_elec,
        "n_prim_l": len(p_exp_l),
        "n_prim_s": int(n_prim_s),
        "n_spinors": n_spinors,
        "nuc_coords": coords,
        "prim_l": (p_cent_l, p_type_l, p_exp_l),
        "prim_s": (p_cent_s, p_type_s, p_exp_s),
        "kp_energies": kp_energies,
        "kp_occs": kp_occs,
        "q_l": q_l,
        "q_s": q_s,
        "sp_basis_l": sp_basis_l,
        "sp_basis_s": sp_basis_s,
        "gas_spec": gas_spec,
        "sagas_convergence": sagas_convergence,
        "state_weights": np.asarray(state_weights, dtype=np.float64),
        "krdm_blocks": krdm_blocks,
        "krmc_natural_density": krmc_natural_density,
        "krci_gascip_density": krci_gascip_density,
        "mp2_unrelaxed_density": mp2_unrelaxed_density,
        "ccsdg_provenance": ccsdg_provenance,
        "ccsdg_basis_order": ccsdg_basis_order,
        "ktdm_blocks": ktdm_blocks,
        "k2rdm_blocks": k2rdm_blocks,
        "k2rdm_map": k2rdm_map,
        "x2c_pc_block": x2c_pc_block,
        "no_occs": no_occs,
        "c_no": c_no,
    }


def eval_raw_primitives_at_points(
    nuc_coords: np.ndarray,
    p_cent: np.ndarray,
    p_type: np.ndarray,
    p_exp: np.ndarray,
    points: np.ndarray,
) -> np.ndarray:
    """Evaluates chi_k^raw(r) at M points in Bohr -> array of shape (M, N_prim)."""
    pts = np.atleast_2d(np.asarray(points, dtype=np.float64))
    m_pts = pts.shape[0]
    n_prim = len(p_exp)
    if n_prim == 0:
        return np.zeros((m_pts, 0), dtype=np.float64)
    out = np.zeros((m_pts, n_prim), dtype=np.float64)
    for k in range(n_prim):
        rc = nuc_coords[int(p_cent[k]) - 1]
        lx, ly, lz = WFX_TYPE_TO_LMN[int(p_type[k])]
        dx = pts[:, 0] - rc[0]
        dy = pts[:, 1] - rc[1]
        dz = pts[:, 2] - rc[2]
        r2 = dx * dx + dy * dy + dz * dz
        poly = np.ones(m_pts, dtype=np.float64)
        if lx:
            poly *= dx ** lx
        if ly:
            poly *= dy ** ly
        if lz:
            poly *= dz ** lz
        out[:, k] = poly * np.exp(-p_exp[k] * r2)
    return out


def evaluate_wfx_relativistic_fields(
    wfx_data: Dict[str, Any], points_bohr: np.ndarray
) -> Dict[str, np.ndarray]:
    """
    Reconstructs at arbitrary 3D points r (Bohr) directly from parsed WFX data:
      - rho_large(r) = sum_p occ_p |psi_{p,L}(r)|^2
      - rho_small(r) = sum_p occ_p |psi_{p,S}(r)|^2
      - psi_dag_psi(r) = rho_large(r) + rho_small(r)  (DMN-AIM osmotic density > 0, matches VISUAL 'ed')
      - psi_bar_psi(r) = rho_large(r) - rho_small(r)  (Dirac scalar density bar(psi) psi)
      - rho_core_no(r) = scalar density reconstructed from Standard Core WFX natural orbitals
    """
    pts = np.atleast_2d(np.asarray(points_bohr, dtype=np.float64))
    chi_l = eval_raw_primitives_at_points(wfx_data["nuc_coords"], *wfx_data["prim_l"], pts)
    chi_s = eval_raw_primitives_at_points(wfx_data["nuc_coords"], *wfx_data["prim_s"], pts)

    ccsdg_krdms = [
        b for b in wfx_data.get("krdm_blocks", [])
        if b["kind"] == "CCSDG_LAMBDA_UNRELAXED"
    ]
    unrel_krdms = [
        b for b in wfx_data.get("krdm_blocks", [])
        if b["kind"] in ("CI_UNRELAXED", "DHF", "SCF", "KRCI_GASCIP_UNRELAXED", "MP2_UNRELAXED")
    ]
    sp_l_bas = wfx_data.get("sp_basis_l")
    sp_s_bas = wfx_data.get("sp_basis_s")
    st_w = wfx_data.get("state_weights", np.zeros(0))

    if ccsdg_krdms and sp_l_bas is not None:
        dbar = ccsdg_krdms[0]["rdm"]
        psi_l_sp = np.einsum("mk,skc->msc", chi_l, sp_l_bas, optimize=True)
        rho_large = np.real(np.einsum("rs,mrc,msc->m", dbar, np.conj(psi_l_sp), psi_l_sp, optimize=True))
        if chi_s.shape[1] > 0 and sp_s_bas is not None and sp_s_bas.shape[1] > 0:
            psi_s_sp = np.einsum("mk,skc->msc", chi_s, sp_s_bas, optimize=True)
            rho_small = np.real(np.einsum("rs,mrc,msc->m", dbar, np.conj(psi_s_sp), psi_s_sp, optimize=True))
        else:
            rho_small = np.zeros(pts.shape[0], dtype=np.float64)
    elif unrel_krdms and sp_l_bas is not None and len(st_w) == len(unrel_krdms):
        dbar = sum(w * b["rdm"] for w, b in zip(st_w, unrel_krdms))
        psi_l_sp = np.einsum("mk,skc->msc", chi_l, sp_l_bas, optimize=True)
        rho_large = np.real(np.einsum("rs,mrc,msc->m", dbar, np.conj(psi_l_sp), psi_l_sp, optimize=True))
        if chi_s.shape[1] > 0 and sp_s_bas is not None and sp_s_bas.shape[1] > 0:
            psi_s_sp = np.einsum("mk,skc->msc", chi_s, sp_s_bas, optimize=True)
            rho_small = np.real(np.einsum("rs,mrc,msc->m", dbar, np.conj(psi_s_sp), psi_s_sp, optimize=True))
        else:
            rho_small = np.zeros(pts.shape[0], dtype=np.float64)
    else:
        occs = wfx_data["kp_occs"]
        occ_mask = occs > 1e-14
        psi_l_q = np.einsum("mk,pkq->mpq", chi_l, wfx_data["q_l"][occ_mask], optimize=True)
        rho_large = np.einsum("p,mpq,mpq->m", occs[occ_mask], psi_l_q, psi_l_q, optimize=True)

        if chi_s.shape[1] > 0:
            psi_s_q = np.einsum("mk,pkq->mpq", chi_s, wfx_data["q_s"][occ_mask], optimize=True)
            rho_small = np.einsum("p,mpq,mpq->m", occs[occ_mask], psi_s_q, psi_s_q, optimize=True)
        else:
            rho_small = np.zeros(pts.shape[0], dtype=np.float64)

    phi_no = chi_l @ wfx_data["c_no"]
    rho_core_no = np.einsum("m,pm,pm->p", wfx_data["no_occs"], phi_no, phi_no, optimize=True)

    return {
        "rho_large": rho_large,
        "rho_small": rho_small,
        "psi_dag_psi": rho_large + rho_small,
        "psi_bar_psi": rho_large - rho_small,
        "rho_core_no": rho_core_no,
    }


# ---------------------------------------------------------------------------
# Canonical Isomorphic WFX <-> HDF5 Mirror & Verification (AIM-WFX-HDF5-1.0)
# ---------------------------------------------------------------------------
WFX_HDF5_SCHEMA = "AIM-WFX-HDF5-1.0"
WFX_TAG_ALIASES: Dict[str, str] = {
    "Virial Ratio (-V/T)": "Virial Ratio (-V per T)",
}


def _hdf5_tag_name(wfx_tag: str) -> str:
    return WFX_TAG_ALIASES.get(wfx_tag, wfx_tag)


def _extract_top_tags(src: str) -> List[Tuple[str, str]]:
    """Extract top-level <Tag>...</Tag> blocks from src in document order."""
    blocks: List[Tuple[str, str]] = []
    stack: List[str] = []
    cur_tag: Optional[str] = None
    cur_lines: List[str] = []
    open_re = re.compile(r"^\s*<([^/>\n][^>\n]*)>\s*$")
    close_re = re.compile(r"^\s*</([^>\n]+)>\s*$")
    for line in src.splitlines():
        m_open = open_re.match(line)
        if m_open:
            tag = m_open.group(1).strip()
            if tag == "End of WFX File":
                continue
            if not stack:
                cur_tag = tag
                cur_lines = []
            else:
                cur_lines.append(line)
            stack.append(tag)
            continue
        m_close = close_re.match(line)
        if m_close:
            tag = m_close.group(1).strip()
            if stack and stack[-1] == tag:
                stack.pop()
                if not stack and cur_tag is not None:
                    blocks.append((cur_tag, "\n".join(cur_lines)))
                    cur_tag = None
                    cur_lines = []
                elif stack:
                    cur_lines.append(line)
                continue
        if stack:
            cur_lines.append(line)
    return blocks


def _parse_neo_basis_shell_archive(body: str) -> Dict[str, np.ndarray]:
    fields = dict(_extract_top_tags(body))
    required = ("Species Count", "Species Records", "Shell Record Count", "Primitive Count",
                "Shell Records", "Primitive Offsets", "Primitive Exponents", "Contraction Coefficients")
    if any(name not in fields for name in required):
        raise ValueError("incomplete AIM NEO species basis shell archive")
    n_species = int(fields["Species Count"].strip())
    n_shells = int(fields["Shell Record Count"].strip())
    n_primitives = int(fields["Primitive Count"].strip())
    if n_species <= 1 or n_shells <= 0 or n_primitives <= 0:
        raise ValueError("empty AIM NEO species basis shell archive")

    species_rows = [line.split() for line in fields["Species Records"].splitlines() if line.strip()]
    if len(species_rows) != n_species or any(len(row) != 4 for row in species_rows):
        raise ValueError("invalid AIM NEO species records")
    species_index_rows = np.asarray([int(row[0]) for row in species_rows], dtype=np.int32)
    species_center_one = np.asarray([int(row[1]) for row in species_rows], dtype=np.int32)
    species_mass = np.asarray([float(row[2]) for row in species_rows], dtype=np.float64)
    species_charge = np.asarray([float(row[3]) for row in species_rows], dtype=np.float64)
    if (not np.array_equal(species_index_rows, np.arange(n_species, dtype=np.int32)) or
            species_center_one[0] != 0 or np.any(species_center_one[1:] <= 0) or
            np.any(species_mass <= 0.0) or not np.all(np.isfinite(species_mass)) or
            not np.all(np.isfinite(species_charge))):
        raise ValueError("invalid AIM NEO species metadata")

    shell_rows = [line.split() for line in fields["Shell Records"].splitlines() if line.strip()]
    if len(shell_rows) != n_shells or any(len(row) != 7 for row in shell_rows):
        raise ValueError("invalid AIM NEO shell records")
    records = np.asarray([[int(value) for value in row] for row in shell_rows], dtype=np.int32)
    offsets = np.fromstring(fields["Primitive Offsets"], sep=" ", dtype=np.int32)
    exponents = np.fromstring(fields["Primitive Exponents"], sep=" ", dtype=np.float64)
    coefficients = np.fromstring(fields["Contraction Coefficients"], sep=" ", dtype=np.float64)
    if (offsets.shape != (n_shells + 1,) or offsets[0] != 0 or offsets[-1] != n_primitives or
            exponents.shape != (n_primitives,) or coefficients.shape != (n_primitives,) or
            np.any(offsets[1:] <= offsets[:-1]) or not np.all(np.isfinite(exponents)) or
            np.any(exponents <= 0.0) or not np.all(np.isfinite(coefficients))):
        raise ValueError("invalid AIM NEO primitive arrays")
    species_index = records[:, 0]
    center_one = records[:, 1]
    angular = records[:, 2]
    cart = records[:, 3]
    group = records[:, 4]
    normalized = records[:, 5]
    nprim = records[:, 6]
    if (np.any(species_index < 0) or np.any(species_index >= n_species) or
            np.any(center_one <= 0) or np.any(angular < 0) or np.any(group < 0) or
            np.any((cart != 0) & (cart != 1)) or np.any((normalized != 0) & (normalized != 1)) or
            not np.array_equal(np.diff(offsets), nprim)):
        raise ValueError("invalid AIM NEO shell metadata")
    for i in range(n_shells):
        s = int(species_index[i])
        if s > 0 and center_one[i] != species_center_one[s]:
            raise ValueError("AIM NEO quantum shell center does not match its species center")
    return {
        "n_species": np.asarray([n_species], dtype=np.int32),
        "species_center_index": np.where(species_center_one == 0, -1, species_center_one - 1).astype(np.int32),
        "species_mass_me": species_mass,
        "species_charge": species_charge,
        "species_index": species_index,
        "center_index": center_one - 1,
        "angular_momentum": angular,
        "is_cartesian": cart,
        "group_index": group,
        "coefficients_are_normalized": normalized,
        "primitive_offsets": offsets,
        "exponents": exponents,
        "contraction_coefficients": coefficients,
        "n_shell_records": np.asarray([n_shells], dtype=np.int32),
        "n_primitives": np.asarray([n_primitives], dtype=np.int32),
    }


def _put_h5_str_scalar(parent: h5py.Group, name: str, val: str) -> h5py.Dataset:
    s = val.strip()
    if not s:
        s = " "
    return parent.create_dataset(name, data=np.bytes_(s))


def _put_h5_str_array(parent: h5py.Group, name: str, vals: Sequence[str], min_len: int = 1) -> h5py.Dataset:
    enc = [v.strip().encode("utf-8") for v in vals]
    width = max(min_len, max((len(b) for b in enc), default=1), 1)
    arr = np.asarray(enc, dtype=f"|S{width}")
    return parent.create_dataset(name, data=arr)


def _decode_h5_str(val: Any) -> str:
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace").rstrip("\x00 ")
    return str(val).rstrip("\x00 ")


def _decode_h5_str_array(arr: np.ndarray) -> List[str]:
    return [_decode_h5_str(x) for x in arr.tolist()]


def _parse_mo_coef_blocks(body: str, n_mo: int, n_prim: int) -> np.ndarray:
    parts = re.split(r"<MO Number>\s*\d+\s*</MO Number>", body)
    chunks = [np.fromstring(p, sep=" ", dtype=np.float64) for p in parts[1:]]
    if n_mo == 0:
        return np.zeros((0, n_prim), dtype=np.float64)
    if len(chunks) != n_mo:
        raise ValueError(f"Expected {n_mo} MO blocks, found {len(chunks)}")
    return np.stack([c.reshape(n_prim) for c in chunks], axis=0)


def _float_or_nan(tok: str) -> float:
    return math.nan if tok.upper() == "UNAVAILABLE" else float(tok)


def _write_generic_block(parent: h5py.Group, name: str, body: str) -> None:
    lines = [ln.strip() for ln in body.splitlines() if ln.strip()]
    if not lines:
        _put_h5_str_scalar(parent, name, " ")
        return
    # Try homogeneous integer/float 2D table, flat 1D numeric vector, or 1D string lines
    int_re = re.compile(r"^[+-]?\d+$")
    try:
        rows_tok = [ln.split() for ln in lines]
        flat_tok = [t for r in rows_tok for t in r]
        if flat_tok and all(int_re.match(t) for t in flat_tok):
            arr = np.asarray([int(t) for t in flat_tok], dtype=np.int64)
            col_counts = {len(r) for r in rows_tok}
            if len(rows_tok) > 1 and len(col_counts) == 1 and next(iter(col_counts)) > 1:
                arr = arr.reshape(len(rows_tok), -1)
            elif len(arr) == 1:
                parent.create_dataset(name, data=np.int64(arr[0]))
                return
            parent.create_dataset(name, data=arr)
            return
        vals = [float(t) for t in flat_tok]
        col_counts = {len(r) for r in rows_tok}
        if len(rows_tok) == 1 and len(vals) == 1:
            parent.create_dataset(name, data=np.float64(vals[0]))
            return
        arr_f = np.asarray(vals, dtype=np.float64)
        if len(rows_tok) > 1 and len(col_counts) == 1 and next(iter(col_counts)) > 1:
            arr_f = arr_f.reshape(len(rows_tok), -1)
        parent.create_dataset(name, data=arr_f)
        return
    except ValueError:
        pass
    if len(lines) == 1:
        _put_h5_str_scalar(parent, name, lines[0])
    else:
        _put_h5_str_array(parent, name, lines)


AIMH5_CANONICAL_GROUPS = (
    "geometry",
    "system",
    "basis",
    "orbitals",
    "rdm",
    "fields",
    "multicomponent",
    "integrals",
    "approx_density",
    "aim",
    "metadata",
    "trajectory",
    "response",
    "wfx_passthrough",
)


def _compute_nuclear_repulsion_energy(charges: np.ndarray, coords: np.ndarray) -> float:
    n = len(charges)
    vnn = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            rij = float(np.linalg.norm(coords[j] - coords[i]))
            if rij > 1e-12:
                vnn += float(charges[i] * charges[j]) / rij
    return vnn


def _decode_lxyz_for_prims(
    lxyz_body: Optional[str], ptypes: np.ndarray, n_prim: int
) -> np.ndarray:
    if lxyz_body is not None and n_prim > 0:
        arr = np.fromstring(lxyz_body, sep=" ", dtype=np.int32)
        if arr.size == 3 * n_prim:
            return arr.reshape(n_prim, 3)
    out = np.zeros((n_prim, 3), dtype=np.int32)
    for idx_p, pt in enumerate(ptypes):
        out[idx_p, :] = WFX_TYPE_TO_LMN.get(int(pt), (0, 0, 0))
    return out


def _replace_str_array_dset(
    parent: h5py.Group, name: str, vals: Sequence[str], min_len: int = 1
) -> h5py.Dataset:
    if name in parent:
        del parent[name]
    return _put_h5_str_array(parent, name, vals, min_len=min_len)


def _write_aimh5_molecule_attrs(grp: h5py.Group, title_str: str, source_tag: str) -> None:
    grp.attrs["format"] = np.bytes_("aimh5")
    grp.attrs["format_name"] = np.bytes_("AIM HDF5")
    grp.attrs["format_version"] = np.bytes_("1.0.0")
    grp.attrs["hdf5_libver"] = np.bytes_("v110")
    grp.attrs["units"] = np.bytes_("hartree_atomic_units")
    grp.attrs["index_base"] = np.int32(0)
    grp.attrs["producer"] = np.bytes_("DIRAC")
    grp.attrs["source_format"] = np.bytes_(source_tag)
    grp.attrs["title"] = np.bytes_(title_str.strip() or "DIRAC Wavefunction")


def _open_aimh5_mol_root_ro(hf: h5py.File, mol_id: Optional[str]) -> h5py.Group:
    if mol_id:
        if "molecules" in hf and mol_id in hf["molecules"]:
            return hf["molecules"][mol_id]
        if mol_id == "default" and "geometry" in hf:
            return hf
        raise KeyError(f"Molecule {mol_id!r} not found in {hf.filename}")
    if "geometry" in hf:
        return hf
    if "molecules" in hf:
        mols = hf["molecules"]
        if "project" in hf and "active_molecule" in hf["project"].attrs:
            act = _decode_h5_str(hf["project"].attrs["active_molecule"])
            if act and act in mols:
                return mols[act]
        if "project" in hf and "molecule_ids" in hf["project"]:
            ids = _decode_h5_str_array(hf["project"]["molecule_ids"][:])
            if ids and ids[0] in mols:
                return mols[ids[0]]
        keys = list(mols.keys())
        if keys:
            return mols[keys[0]]
    raise KeyError(f"No molecule groups found in {hf.filename}")


def _build_scf_aim_rdm_catalog(
    *,
    n_spinors: int,
    dbar_sp: np.ndarray,
    n_elec_int: int,
    tot_energy: float,
    mult_2s1: int,
    converged: bool,
    state_symmetry: str,
    ham_str: str,
    model_str: str,
    scf_krdm_kind: str,
    is_one_elec: bool,
    is_closed_det: bool,
    ks_reference: bool,
) -> Dict[str, Any]:
    if is_closed_det:
        method = model_str
        spin_sector = "closed_shell_kramers_paired_determinant"
        state_label = "DIRAC closed-shell Kramers-paired determinant"
        ens_label = "DIRAC single-determinant state"
        rdm_label = "DIRAC closed-shell Kramers spinor 1-RDM"
        cov1_reason = "full closed-shell Kramers spinor 1-RDM"
        cov2_status = "NOT_EXPORTED"
        cov2_reason = (
            "closed-shell single determinant; exact 4C Hartree-Fock pair density "
            "reconstructed from idempotent 1-RDM"
        )
    elif is_one_elec:
        method = f"{ham_str}-SCF"
        spin_sector = "one_electron_Kramers_doublet_ensemble; 0.5 occupation per partner"
        state_label = "DIRAC four-component Kramers ensemble root 1"
        ens_label = "DIRAC Kramers-restricted root-1 ensemble"
        rdm_label = "DIRAC exact one-electron Kramers spinor 1-RDM"
        cov1_reason = "full one-electron Kramers spinor 1-RDM"
        cov2_status = "NOT_APPLICABLE"
        cov2_reason = "N=1: the electron-electron RDM sector vanishes by particle count"
    else:
        method = model_str
        ens_label = "DIRAC single-reference state"
        cov1_reason = "full Kramers spinor 1-RDM"
        cov2_status = "UNAVAILABLE"
        if ks_reference:
            spin_sector = "kohn_sham_reference_determinant"
            state_label = "DIRAC Kohn-Sham reference state"
            rdm_label = "DIRAC Kohn-Sham spinor 1-RDM"
            cov2_reason = "Kohn-Sham DFT/DKS reference does not define a wave-function 2-RDM"
        else:
            spin_sector = "fractional_open_shell_kramers_average_of_configuration"
            state_label = "DIRAC open-shell AOC-SCF Kramers ensemble"
            rdm_label = "DIRAC fractional Kramers spinor 1-RDM"
            cov2_reason = "fractional average-of-configuration open-shell SCF lacks exact wave-function 2-RDM"

    tr = complex(np.trace(dbar_sp))
    axes1 = [
        {"axis_ordinal": 0, "species": "electron", "basis_id": "dirac_kramers_spinor_mo", "dimension": int(n_spinors)},
        {"axis_ordinal": 1, "species": "electron", "basis_id": "dirac_kramers_spinor_mo", "dimension": int(n_spinors)},
    ]
    return {
        "schema_version": 1,
        "wfx_orbital_basis_id": None,
        "states": [{
            "state_id": 0,
            "producer": "DIRAC",
            "method": method,
            "has_native_root": 1,
            "native_root": 1,
            "root_index_base": 1,
            "root_resolved": 1,
            "symmetry": state_symmetry,
            "spin_sector": spin_sector,
            "has_multiplicity": 1,
            "multiplicity": int(mult_2s1),
            "has_spin_projection": 0,
            "label": state_label,
            "has_energy": 1,
            "energy_hartree": float(tot_energy),
            "has_ensemble_id": 1,
            "ensemble_id": 0,
            "ensemble_label": ens_label,
            "has_ensemble_member": 1,
            "ensemble_member": 1,
            "has_ensemble_weight": 1,
            "ensemble_weight": 1.0,
            "solved": 1,
            "converged": 1 if converged else 0,
            "selected": 1,
            "data_status": None,
            "links": [{
                "state_id": 0,
                "record_id": 0,
                "rank": 1,
                "density_kind": scf_krdm_kind,
                "wfx_ordinal": 1,
                "storage": "RDM_BLOCK",
            }],
        }],
        "basis_roots": [{
            "basis_id": "dirac_kramers_spinor_mo",
            "n_functions": int(n_spinors),
        }],
        "basis_maps": [],
        "tensors": [{
            "record_id": 0,
            "bra_state_id": 0,
            "ket_state_id": 0,
            "rank": 1,
            "axes": axes1,
            "dimensions": np.asarray([int(n_spinors), int(n_spinors)], dtype=np.int64),
            "density_kind": scf_krdm_kind,
            "normalization": "particle_counting",
            "basis_scope": "full",
            "representation": "complex",
            "index_convention": "aim.rdm.normal_ordered.v1",
            "source_index_convention": None,
            "source_axis_permutation": None,
            "metric_convention": "orthonormal_delta",
            "label": rdm_label,
            "has_trace": 1,
            "trace_real": float(tr.real),
            "trace_imag": float(tr.imag),
            "has_expected_trace": 1,
            "expected_trace_real": float(n_elec_int),
            "expected_trace_imag": 0.0,
            "trace_tolerance": 1.0e-10,
            "trace_verified": 1,
            "real_values": np.real(dbar_sp).ravel(order="C").astype(np.float64),
            "imag_values": np.imag(dbar_sp).ravel(order="C").astype(np.float64),
        }],
        "coverages": [
            {
                "state_id": 0,
                "rank": 1,
                "density_kind": scf_krdm_kind,
                "species_by_leg": ["electron"],
                "status": "AVAILABLE",
                "reason": cov1_reason,
            },
            {
                "state_id": 0,
                "rank": 2,
                "density_kind": scf_krdm_kind,
                "species_by_leg": ["electron", "electron"],
                "status": cov2_status,
                "reason": cov2_reason,
            },
        ],
    }


def _build_sagas_aim_rdm_catalog(
    *,
    sagas_data: Dict[str, Any],
    n_spinors: int,
    n_elec_int: int,
    model_str: str,
    pgroup: Optional[str],
    boson_reps: Sequence[str],
    fermion_reps: Sequence[str],
) -> Dict[str, Any]:
    n_roots = int(sagas_data["n_roots"])
    has_zvec = bool(sagas_data["has_zvec"])
    k2 = sagas_data.get("k2rdm")
    k2_map = sagas_data.get("k2rdm_map")
    has_k2 = (k2 is not None and k2_map is not None and int(k2.shape[1]) > 0)
    n_act_k2 = int(k2.shape[1]) if has_k2 else 0
    conv_ok = 0 if (sagas_data.get("converged") is False) else 1
    mult_sa = (max(0, int(n_elec_int)) % 2) + 1
    is_fermion = (max(0, int(n_elec_int)) % 2) != 0

    states: List[Dict[str, Any]] = []
    tensors: List[Dict[str, Any]] = []
    coverages: List[Dict[str, Any]] = []
    basis_maps: List[Dict[str, Any]] = []

    if has_k2:
        amap0 = (np.asarray(k2_map, dtype=np.int64) - 1).reshape(n_act_k2)
        act_coef = np.zeros((int(n_spinors), n_act_k2), dtype=np.float64)
        for q_i in range(n_act_k2):
            p_i = int(amap0[q_i])
            if 0 <= p_i < int(n_spinors):
                act_coef[p_i, q_i] = 1.0
        basis_maps.append({
            "basis_id": "dirac_kramers_active_spinor_mo",
            "parent_basis_id": "dirac_kramers_spinor_mo",
            "state_id": -1,
            "n_parent_functions": int(n_spinors),
            "n_functions": n_act_k2,
            "coefficients_real": act_coef,
            "coefficients_imag": None,
            "active_to_parent": amap0,
        })

    if has_k2:
        cov2_st = "ACTIVE_SPACE_ONLY"
        cov2_rsn = "active-space KR-SA-GASSCF spinor 2-RDM with inactive core determinant"
    elif int(n_elec_int) <= 1:
        cov2_st = "NOT_APPLICABLE"
        cov2_rsn = "N=1: the electron-electron RDM sector vanishes by particle count"
    else:
        cov2_st = "NOT_EXPORTED"
        cov2_rsn = "set DIRAC_PGA_EXPORT_2RDM=1 to export active-space Kramers spinor 2-RDMs"

    rec_next = 0
    rec_ci1_list: List[int] = []
    rec_zv1_list: List[Optional[int]] = []
    rec_ci2_list: List[Optional[int]] = []
    for _ in range(n_roots):
        rec_ci1_list.append(rec_next)
        rec_next += 1
        if has_zvec:
            rec_zv1_list.append(rec_next)
            rec_next += 1
        else:
            rec_zv1_list.append(None)
        if has_k2:
            rec_ci2_list.append(rec_next)
            rec_next += 1
        else:
            rec_ci2_list.append(None)

    axes1 = [
        {"axis_ordinal": 0, "species": "electron", "basis_id": "dirac_kramers_spinor_mo", "dimension": int(n_spinors)},
        {"axis_ordinal": 1, "species": "electron", "basis_id": "dirac_kramers_spinor_mo", "dimension": int(n_spinors)},
    ]
    axes2 = [
        {"axis_ordinal": ax, "species": "electron", "basis_id": "dirac_kramers_active_spinor_mo", "dimension": n_act_k2}
        for ax in range(4)
    ]

    for r_idx in range(n_roots):
        k1 = r_idx + 1
        irr_r = int(sagas_data["root_irrep"][r_idx])
        wt_r = max(0.0, float(sagas_data["weights"][r_idx]))
        en_r = float(sagas_data["energies"][r_idx])
        sym_str = _format_dirac_state_symmetry(is_fermion, irr_r, pgroup, boson_reps, fermion_reps)
        rec_ci1 = rec_ci1_list[r_idx]
        rec_zv1 = rec_zv1_list[r_idx]
        rec_ci2 = rec_ci2_list[r_idx]

        links = [{
            "state_id": r_idx,
            "record_id": rec_ci1,
            "rank": 1,
            "density_kind": "CI_UNRELAXED",
            "wfx_ordinal": k1,
            "storage": "RDM_BLOCK",
        }]
        if rec_zv1 is not None:
            links.append({
                "state_id": r_idx,
                "record_id": rec_zv1,
                "rank": 1,
                "density_kind": "ZVEC_RELAXED",
                "wfx_ordinal": k1,
                "storage": "RDM_BLOCK",
            })
        if rec_ci2 is not None:
            links.append({
                "state_id": r_idx,
                "record_id": rec_ci2,
                "rank": 2,
                "density_kind": "CI_UNRELAXED",
                "wfx_ordinal": k1,
                "storage": "RDM_BLOCK",
            })

        states.append({
            "state_id": r_idx,
            "producer": "DIRAC",
            "method": model_str,
            "has_native_root": 1,
            "native_root": k1,
            "root_index_base": 1,
            "root_resolved": 1,
            "symmetry": sym_str,
            "spin_sector": "kramers_state_averaged_gasscf_root",
            "has_multiplicity": 1,
            "multiplicity": int(mult_sa),
            "has_spin_projection": 0,
            "label": f"DIRAC KR-SA-GASSCF root {k1}",
            "has_energy": 1,
            "energy_hartree": en_r,
            "has_ensemble_id": 1,
            "ensemble_id": 0,
            "ensemble_label": "DIRAC KR-SA-GASSCF ensemble",
            "has_ensemble_member": 1,
            "ensemble_member": 1,
            "has_ensemble_weight": 1,
            "ensemble_weight": wt_r,
            "solved": 1,
            "converged": conv_ok,
            "selected": 1 if r_idx == 0 else 0,
            "data_status": None,
            "links": links,
        })

        d1u = sagas_data["krdm_unrel"][r_idx]
        tr1u = complex(np.trace(d1u))
        tensors.append({
            "record_id": rec_ci1,
            "bra_state_id": r_idx,
            "ket_state_id": r_idx,
            "rank": 1,
            "axes": axes1,
            "dimensions": np.asarray([int(n_spinors), int(n_spinors)], dtype=np.int64),
            "density_kind": "CI_UNRELAXED",
            "normalization": "particle_counting",
            "basis_scope": "full",
            "representation": "complex",
            "index_convention": "aim.rdm.normal_ordered.v1",
            "source_index_convention": None,
            "source_axis_permutation": None,
            "metric_convention": "orthonormal_delta",
            "label": "DIRAC KR-SA-GASSCF CI_UNRELAXED spinor 1-RDM",
            "has_trace": 1,
            "trace_real": float(tr1u.real),
            "trace_imag": float(tr1u.imag),
            "has_expected_trace": 1,
            "expected_trace_real": float(n_elec_int),
            "expected_trace_imag": 0.0,
            "trace_tolerance": 1.0e-8,
            "trace_verified": 1,
            "real_values": np.real(d1u).ravel(order="C").astype(np.float64),
            "imag_values": np.imag(d1u).ravel(order="C").astype(np.float64),
        })

        if rec_zv1 is not None:
            d1r = sagas_data["krdm_rel"][r_idx]
            tr1r = complex(np.trace(d1r))
            tensors.append({
                "record_id": rec_zv1,
                "bra_state_id": r_idx,
                "ket_state_id": r_idx,
                "rank": 1,
                "axes": axes1,
                "dimensions": np.asarray([int(n_spinors), int(n_spinors)], dtype=np.int64),
                "density_kind": "ZVEC_RELAXED",
                "normalization": "particle_counting",
                "basis_scope": "full",
                "representation": "complex",
                "index_convention": "aim.rdm.normal_ordered.v1",
                "source_index_convention": None,
                "source_axis_permutation": None,
                "metric_convention": "orthonormal_delta",
                "label": "DIRAC KR-SA-GASSCF ZVEC_RELAXED spinor 1-RDM",
                "has_trace": 1,
                "trace_real": float(tr1r.real),
                "trace_imag": float(tr1r.imag),
                "has_expected_trace": 1,
                "expected_trace_real": float(n_elec_int),
                "expected_trace_imag": 0.0,
                "trace_tolerance": 1.0e-8,
                "trace_verified": 1,
                "real_values": np.real(d1r).ravel(order="C").astype(np.float64),
                "imag_values": np.imag(d1r).ravel(order="C").astype(np.float64),
            })

        if rec_ci2 is not None and k2 is not None:
            p2_can = np.transpose(k2[r_idx], (0, 2, 1, 3))
            tr2 = complex(np.einsum("prpr->", p2_can))
            tensors.append({
                "record_id": rec_ci2,
                "bra_state_id": r_idx,
                "ket_state_id": r_idx,
                "rank": 2,
                "axes": axes2,
                "dimensions": np.asarray([n_act_k2] * 4, dtype=np.int64),
                "density_kind": "CI_UNRELAXED",
                "normalization": "particle_counting",
                "basis_scope": "active_space",
                "representation": "complex",
                "index_convention": "aim.rdm.normal_ordered.v1",
                "source_index_convention": None,
                "source_axis_permutation": None,
                "metric_convention": "orthonormal_delta",
                "label": "DIRAC KR-SA-GASSCF CI_UNRELAXED active spinor 2-RDM",
                "has_trace": 1,
                "trace_real": float(tr2.real),
                "trace_imag": float(tr2.imag),
                "has_expected_trace": 0,
                "expected_trace_real": 0.0,
                "expected_trace_imag": 0.0,
                "trace_tolerance": 1.0e-8,
                "trace_verified": 1,
                "real_values": np.real(p2_can).ravel(order="C").astype(np.float64),
                "imag_values": np.imag(p2_can).ravel(order="C").astype(np.float64),
            })

        coverages.append({
            "state_id": r_idx,
            "rank": 1,
            "density_kind": "CI_UNRELAXED",
            "species_by_leg": ["electron"],
            "status": "AVAILABLE",
            "reason": "full KR-SA-GASSCF CI_UNRELAXED spinor 1-RDM",
        })
        if has_zvec:
            coverages.append({
                "state_id": r_idx,
                "rank": 1,
                "density_kind": "ZVEC_RELAXED",
                "species_by_leg": ["electron"],
                "status": "AVAILABLE",
                "reason": "full KR-SA-GASSCF ZVEC_RELAXED spinor 1-RDM",
            })
        coverages.append({
            "state_id": r_idx,
            "rank": 2,
            "density_kind": "CI_UNRELAXED",
            "species_by_leg": ["electron", "electron"],
            "status": cov2_st,
            "reason": cov2_rsn,
        })
        if has_zvec:
            coverages.append({
                "state_id": r_idx,
                "rank": 2,
                "density_kind": "ZVEC_RELAXED",
                "species_by_leg": ["electron", "electron"],
                "status": "UNAVAILABLE",
                "reason": "Z-vector relaxed active-space 2-RDM is not exported for response density",
            })

    return {
        "schema_version": 1,
        "wfx_orbital_basis_id": None,
        "states": states,
        "basis_roots": [{
            "basis_id": "dirac_kramers_spinor_mo",
            "n_functions": int(n_spinors),
        }],
        "basis_maps": basis_maps,
        "tensors": tensors,
        "coverages": coverages,
    }


def _emit_aim_rdm_catalog_wfx_lines(
    catalog: Dict[str, Any],
    w: Any,
    fmt_reals_5_fn: Any,
) -> None:
    def _tag_txt(tag: str, val: str) -> None:
        w(f"<{tag}>")
        w(f" {val}")
        w(f"</{tag}>")

    def _tag_int(tag: str, val: int) -> None:
        _tag_txt(tag, str(int(val)))

    w("<AIM RDM State Catalog>")
    for st in catalog["states"]:
        w("<AIM State Identity Record>")
        _tag_int("AIM State ID", st["state_id"])
        if st.get("producer"):
            _tag_txt("AIM Producer", st["producer"])
        if st.get("method"):
            _tag_txt("AIM Method", st["method"])
        has_nr = int(st["has_native_root"])
        _tag_int("AIM Has Native Root", has_nr)
        if has_nr:
            _tag_int("AIM Native Root", st["native_root"])
            _tag_int("AIM Native Root Index Base", st["root_index_base"])
            _tag_int("AIM Native Root Resolved", st["root_resolved"])
        if st.get("symmetry"):
            _tag_txt("AIM State Symmetry", st["symmetry"])
        if st.get("spin_sector"):
            _tag_txt("AIM State Spin Sector", st["spin_sector"])
        has_mult = int(st["has_multiplicity"])
        _tag_int("AIM Has State Multiplicity", has_mult)
        if has_mult:
            _tag_int("AIM State Multiplicity", st["multiplicity"])
        has_sp_proj = int(st["has_spin_projection"])
        _tag_int("AIM Has State Spin Projection", has_sp_proj)
        if has_sp_proj:
            _tag_txt("AIM State Spin Projection", f"{float(st['spin_projection']):23.15E}")
        if st.get("label"):
            _tag_txt("AIM State Label", st["label"])
        has_en = int(st["has_energy"])
        _tag_int("AIM Has State Energy", has_en)
        if has_en:
            _tag_txt("AIM State Energy Hartree", f"{float(st['energy_hartree']):23.15E}")
        has_ens_id = int(st["has_ensemble_id"])
        _tag_int("AIM Has Ensemble ID", has_ens_id)
        if has_ens_id:
            _tag_int("AIM Ensemble ID", st["ensemble_id"])
        if st.get("ensemble_label"):
            _tag_txt("AIM Ensemble Label", st["ensemble_label"])
        has_ens_mem = int(st["has_ensemble_member"])
        _tag_int("AIM Has Ensemble Member", has_ens_mem)
        if has_ens_mem:
            _tag_int("AIM Ensemble Member", st["ensemble_member"])
        has_ens_wt = int(st["has_ensemble_weight"])
        _tag_int("AIM Has Ensemble Weight", has_ens_wt)
        if has_ens_wt:
            _tag_txt("AIM Ensemble Weight", f"{float(st['ensemble_weight']):23.15E}")
        _tag_int("AIM State Solved", st["solved"])
        _tag_int("AIM State Converged", st["converged"])
        _tag_int("AIM State Selected", st["selected"])
        if st.get("data_status"):
            _tag_txt("AIM State Data Status", st["data_status"])
        for lnk in st.get("links", []):
            w("<AIM RDM Block Link>")
            _tag_int("AIM RDM Record ID", lnk["record_id"])
            _tag_int("AIM RDM Rank", lnk["rank"])
            _tag_txt("AIM Density Kind", lnk["density_kind"])
            _tag_int("AIM WFX State Ordinal", lnk["wfx_ordinal"])
            _tag_txt("AIM RDM Storage", lnk["storage"])
            w("</AIM RDM Block Link>")
        w("</AIM State Identity Record>")
    w("</AIM RDM State Catalog>")

    w("<AIM RDM Basis Maps>")
    if catalog.get("wfx_orbital_basis_id"):
        _tag_txt("AIM RDM WFX Orbital Basis ID", catalog["wfx_orbital_basis_id"])
    for rt in catalog.get("basis_roots", []):
        w("<AIM RDM Basis Root>")
        _tag_txt("AIM RDM Basis ID", rt["basis_id"])
        _tag_int("AIM RDM Basis Function Count", rt["n_functions"])
        w("</AIM RDM Basis Root>")
    for mp in catalog.get("basis_maps", []):
        w("<AIM RDM Basis Map>")
        _tag_txt("AIM RDM Basis ID", mp["basis_id"])
        _tag_txt("AIM RDM Parent Basis ID", mp["parent_basis_id"])
        _tag_int("AIM State ID", mp["state_id"])
        _tag_int("AIM RDM Parent Function Count", mp["n_parent_functions"])
        _tag_int("AIM RDM Function Count", mp["n_functions"])
        w("<AIM RDM Coefficients Real>")
        w(fmt_reals_5_fn(np.asarray(mp["coefficients_real"], dtype=np.float64).ravel(order="C")))
        w("</AIM RDM Coefficients Real>")
        if mp.get("coefficients_imag") is not None:
            w("<AIM RDM Coefficients Imag>")
            w(fmt_reals_5_fn(np.asarray(mp["coefficients_imag"], dtype=np.float64).ravel(order="C")))
            w("</AIM RDM Coefficients Imag>")
        if mp.get("active_to_parent") is not None:
            w("<AIM Active-to-Parent Map>")
            w(fmt_ints_5(np.asarray(mp["active_to_parent"], dtype=np.int64)))
            w("</AIM Active-to-Parent Map>")
        w("</AIM RDM Basis Map>")
    w("</AIM RDM Basis Maps>")

    w("<AIM RDM Tensor Blocks>")
    for rec in catalog.get("tensors", []):
        w("<AIM RDM Tensor Block>")
        _tag_int("AIM RDM Record ID", rec["record_id"])
        _tag_int("AIM Bra State ID", rec["bra_state_id"])
        _tag_int("AIM Ket State ID", rec["ket_state_id"])
        _tag_int("AIM RDM Rank", rec["rank"])
        axes = rec["axes"]
        any_spin = any(ax.get("spin_component") for ax in axes)
        for ax in axes:
            _tag_txt("AIM RDM Species Axis", ax["species"])
            _tag_txt("AIM RDM Basis Axis", ax["basis_id"])
            if any_spin:
                _tag_txt("AIM RDM Spin Component Axis", ax.get("spin_component") or "")
            _tag_int("AIM RDM Axis Dimension", ax["dimension"])
        _tag_txt("AIM RDM Density Kind", rec["density_kind"])
        _tag_txt("AIM RDM Normalization", rec["normalization"])
        _tag_txt("AIM RDM Basis Scope", rec["basis_scope"])
        _tag_txt("AIM RDM Representation", rec["representation"])
        _tag_txt("AIM RDM Index Convention", rec["index_convention"])
        if rec.get("source_index_convention"):
            _tag_txt("AIM RDM Source Index Convention", rec["source_index_convention"])
        if rec.get("source_axis_permutation") is not None:
            w("<AIM RDM Source Axis Permutation>")
            w(fmt_ints_5(np.asarray(rec["source_axis_permutation"], dtype=np.int64)))
            w("</AIM RDM Source Axis Permutation>")
        _tag_txt("AIM RDM Metric Convention", rec["metric_convention"])
        if rec.get("label"):
            _tag_txt("AIM RDM Label", rec["label"])
        has_tr = int(rec["has_trace"])
        _tag_int("AIM RDM Has Trace", has_tr)
        if has_tr:
            w("<AIM RDM Trace>")
            w(f" {float(rec['trace_real']):23.15E} {float(rec['trace_imag']):23.15E}")
            w("</AIM RDM Trace>")
        has_exp_tr = int(rec["has_expected_trace"])
        _tag_int("AIM RDM Has Expected Trace", has_exp_tr)
        if has_exp_tr:
            w("<AIM RDM Expected Trace>")
            w(f" {float(rec['expected_trace_real']):23.15E} {float(rec['expected_trace_imag']):23.15E}")
            w("</AIM RDM Expected Trace>")
        _tag_txt("AIM RDM Trace Tolerance", f"{float(rec['trace_tolerance']):23.15E}")
        _tag_int("AIM RDM Trace Verified", rec["trace_verified"])
        w("<AIM RDM Real Values>")
        w(fmt_reals_5_fn(np.asarray(rec["real_values"], dtype=np.float64).ravel(order="C")))
        w("</AIM RDM Real Values>")
        if rec.get("imag_values") is not None:
            w("<AIM RDM Imag Values>")
            w(fmt_reals_5_fn(np.asarray(rec["imag_values"], dtype=np.float64).ravel(order="C")))
            w("</AIM RDM Imag Values>")
        w("</AIM RDM Tensor Block>")
    w("</AIM RDM Tensor Blocks>")

    w("<AIM RDM Coverage>")
    for cov in catalog.get("coverages", []):
        w("<AIM RDM Coverage Record>")
        _tag_int("AIM State ID", cov["state_id"])
        _tag_int("AIM RDM Rank", cov["rank"])
        _tag_txt("AIM Density Kind", cov["density_kind"])
        for sp in cov["species_by_leg"]:
            _tag_txt("AIM RDM Species Leg", sp)
        _tag_txt("AIM RDM Coverage Status", cov["status"])
        if cov.get("reason"):
            _tag_txt("AIM RDM Coverage Reason", cov["reason"])
        w("</AIM RDM Coverage Record>")
    w("</AIM RDM Coverage>")


def _parse_aim_rdm_catalog_from_sections(
    rel_map: Dict[str, str],
    block_map: Dict[str, str],
) -> Optional[Dict[str, Any]]:
    def _get_sec(tag: str) -> Optional[str]:
        return rel_map.get(tag) if tag in rel_map else block_map.get(tag)

    cat_body = _get_sec("AIM RDM State Catalog")
    if cat_body is None:
        return None

    states: List[Dict[str, Any]] = []
    for st_tag, st_body in _extract_top_tags(cat_body):
        if st_tag != "AIM State Identity Record":
            continue
        smap: Dict[str, str] = {}
        links: List[Dict[str, Any]] = []
        state_id_val: Optional[int] = None
        for tag, body in _extract_top_tags(st_body):
            if tag == "AIM RDM Block Link":
                lmap = dict(_extract_top_tags(body))
                links.append({
                    "state_id": state_id_val if state_id_val is not None else int(smap["AIM State ID"].strip()),
                    "record_id": int(lmap["AIM RDM Record ID"].strip()),
                    "rank": int(lmap["AIM RDM Rank"].strip()),
                    "wfx_ordinal": int(lmap["AIM WFX State Ordinal"].strip()),
                    "density_kind": lmap["AIM Density Kind"].strip(),
                    "storage": lmap["AIM RDM Storage"].strip(),
                })
            else:
                smap[tag] = body
                if tag == "AIM State ID":
                    state_id_val = int(body.strip())
        if state_id_val is None:
            state_id_val = int(smap["AIM State ID"].strip())
        for lnk in links:
            lnk["state_id"] = state_id_val
        has_nr = int(smap["AIM Has Native Root"].strip())
        has_mult = int(smap["AIM Has State Multiplicity"].strip())
        has_sp_proj = int(smap["AIM Has State Spin Projection"].strip())
        has_en = int(smap["AIM Has State Energy"].strip())
        has_ens_id = int(smap["AIM Has Ensemble ID"].strip())
        has_ens_mem = int(smap["AIM Has Ensemble Member"].strip())
        has_ens_wt = int(smap["AIM Has Ensemble Weight"].strip())
        st_dict: Dict[str, Any] = {
            "state_id": state_id_val,
            "producer": smap["AIM Producer"].strip() if "AIM Producer" in smap and smap["AIM Producer"].strip() else None,
            "method": smap["AIM Method"].strip() if "AIM Method" in smap and smap["AIM Method"].strip() else None,
            "has_native_root": has_nr,
            "symmetry": smap["AIM State Symmetry"].strip() if "AIM State Symmetry" in smap and smap["AIM State Symmetry"].strip() else None,
            "spin_sector": smap["AIM State Spin Sector"].strip() if "AIM State Spin Sector" in smap and smap["AIM State Spin Sector"].strip() else None,
            "has_multiplicity": has_mult,
            "has_spin_projection": has_sp_proj,
            "label": smap["AIM State Label"].strip() if "AIM State Label" in smap and smap["AIM State Label"].strip() else None,
            "has_energy": has_en,
            "has_ensemble_id": has_ens_id,
            "ensemble_label": smap["AIM Ensemble Label"].strip() if "AIM Ensemble Label" in smap and smap["AIM Ensemble Label"].strip() else None,
            "has_ensemble_member": has_ens_mem,
            "has_ensemble_weight": has_ens_wt,
            "solved": int(smap["AIM State Solved"].strip()),
            "converged": int(smap["AIM State Converged"].strip()),
            "selected": int(smap["AIM State Selected"].strip()),
            "data_status": smap["AIM State Data Status"].strip() if "AIM State Data Status" in smap and smap["AIM State Data Status"].strip() else None,
            "links": links,
        }
        if has_nr:
            st_dict["native_root"] = int(smap["AIM Native Root"].strip())
            st_dict["root_index_base"] = int(smap["AIM Native Root Index Base"].strip())
            st_dict["root_resolved"] = int(smap["AIM Native Root Resolved"].strip()) if "AIM Native Root Resolved" in smap else 1
        if has_mult:
            st_dict["multiplicity"] = int(smap["AIM State Multiplicity"].strip())
        if has_sp_proj:
            st_dict["spin_projection"] = float(smap["AIM State Spin Projection"].strip())
        if has_en:
            st_dict["energy_hartree"] = float(smap["AIM State Energy Hartree"].strip())
        if has_ens_id:
            st_dict["ensemble_id"] = int(smap["AIM Ensemble ID"].strip())
        if has_ens_mem:
            st_dict["ensemble_member"] = int(smap["AIM Ensemble Member"].strip())
        if has_ens_wt:
            st_dict["ensemble_weight"] = float(smap["AIM Ensemble Weight"].strip())
        states.append(st_dict)

    basis_roots: List[Dict[str, Any]] = []
    basis_maps: List[Dict[str, Any]] = []
    wfx_orbital_basis_id: Optional[str] = None
    maps_body = _get_sec("AIM RDM Basis Maps")
    if maps_body is not None:
        for tag, body in _extract_top_tags(maps_body):
            if tag == "AIM RDM WFX Orbital Basis ID" and body.strip():
                wfx_orbital_basis_id = body.strip()
            elif tag == "AIM RDM Basis Root":
                rmap = dict(_extract_top_tags(body))
                basis_roots.append({
                    "basis_id": rmap["AIM RDM Basis ID"].strip(),
                    "n_functions": int(rmap["AIM RDM Basis Function Count"].strip()),
                })
            elif tag == "AIM RDM Basis Map":
                mmap = dict(_extract_top_tags(body))
                n_par = int(mmap["AIM RDM Parent Function Count"].strip())
                n_fn = int(mmap["AIM RDM Function Count"].strip())
                c_re = np.fromstring(mmap["AIM RDM Coefficients Real"], sep=" ", dtype=np.float64).reshape(n_par, n_fn)
                c_im = (
                    np.fromstring(mmap["AIM RDM Coefficients Imag"], sep=" ", dtype=np.float64).reshape(n_par, n_fn)
                    if "AIM RDM Coefficients Imag" in mmap
                    else None
                )
                act_map = (
                    np.fromstring(mmap["AIM Active-to-Parent Map"], sep=" ", dtype=np.int64)
                    if "AIM Active-to-Parent Map" in mmap
                    else None
                )
                basis_maps.append({
                    "basis_id": mmap["AIM RDM Basis ID"].strip(),
                    "parent_basis_id": mmap["AIM RDM Parent Basis ID"].strip(),
                    "state_id": int(mmap["AIM State ID"].strip()) if "AIM State ID" in mmap else -1,
                    "n_parent_functions": n_par,
                    "n_functions": n_fn,
                    "coefficients_real": c_re,
                    "coefficients_imag": c_im,
                    "active_to_parent": act_map,
                })
    if wfx_orbital_basis_id is None:
        top_wob = _get_sec("AIM RDM WFX Orbital Basis ID")
        if top_wob and top_wob.strip():
            wfx_orbital_basis_id = top_wob.strip()

    tensors: List[Dict[str, Any]] = []
    tens_body = _get_sec("AIM RDM Tensor Blocks")
    if tens_body is not None:
        for blk_tag, blk_body in _extract_top_tags(tens_body):
            if blk_tag != "AIM RDM Tensor Block":
                continue
            sp_ax: List[str] = []
            ba_ax: List[str] = []
            sc_ax: List[str] = []
            dim_ax: List[int] = []
            tmap: Dict[str, str] = {}
            for tag, body in _extract_top_tags(blk_body):
                if tag == "AIM RDM Species Axis":
                    sp_ax.append(body.strip())
                elif tag == "AIM RDM Basis Axis":
                    ba_ax.append(body.strip())
                elif tag == "AIM RDM Spin Component Axis":
                    sc_ax.append(body.strip())
                elif tag == "AIM RDM Axis Dimension":
                    dim_ax.append(int(body.strip()))
                else:
                    tmap[tag] = body
            rank = int(tmap["AIM RDM Rank"].strip())
            n_axes = len(dim_ax)
            axes = []
            for ax_i in range(n_axes):
                ax_d: Dict[str, Any] = {
                    "axis_ordinal": ax_i,
                    "species": sp_ax[ax_i],
                    "basis_id": ba_ax[ax_i],
                    "dimension": dim_ax[ax_i],
                }
                if sc_ax and sc_ax[ax_i]:
                    ax_d["spin_component"] = sc_ax[ax_i]
                axes.append(ax_d)
            has_tr = int(tmap["AIM RDM Has Trace"].strip())
            tr_arr = np.fromstring(tmap["AIM RDM Trace"], sep=" ", dtype=np.float64) if has_tr else np.zeros(2, dtype=np.float64)
            tr_re = float(tr_arr[0]) if tr_arr.size >= 1 else 0.0
            tr_im = float(tr_arr[1]) if tr_arr.size >= 2 else 0.0
            has_exp_tr = int(tmap["AIM RDM Has Expected Trace"].strip())
            exp_arr = (
                np.fromstring(tmap["AIM RDM Expected Trace"], sep=" ", dtype=np.float64)
                if has_exp_tr
                else np.zeros(2, dtype=np.float64)
            )
            exp_re = float(exp_arr[0]) if exp_arr.size >= 1 else 0.0
            exp_im = float(exp_arr[1]) if exp_arr.size >= 2 else 0.0
            perm = (
                np.fromstring(tmap["AIM RDM Source Axis Permutation"], sep=" ", dtype=np.int64)
                if "AIM RDM Source Axis Permutation" in tmap
                else None
            )
            re_vals = np.fromstring(tmap["AIM RDM Real Values"], sep=" ", dtype=np.float64)
            im_vals = (
                np.fromstring(tmap["AIM RDM Imag Values"], sep=" ", dtype=np.float64)
                if "AIM RDM Imag Values" in tmap
                else None
            )
            tensors.append({
                "record_id": int(tmap["AIM RDM Record ID"].strip()),
                "bra_state_id": int(tmap["AIM Bra State ID"].strip()),
                "ket_state_id": int(tmap["AIM Ket State ID"].strip()),
                "rank": rank,
                "axes": axes,
                "dimensions": np.asarray(dim_ax, dtype=np.int64),
                "density_kind": tmap["AIM RDM Density Kind"].strip(),
                "normalization": tmap["AIM RDM Normalization"].strip(),
                "basis_scope": tmap["AIM RDM Basis Scope"].strip(),
                "representation": tmap["AIM RDM Representation"].strip(),
                "index_convention": tmap["AIM RDM Index Convention"].strip(),
                "source_index_convention": (
                    tmap["AIM RDM Source Index Convention"].strip()
                    if "AIM RDM Source Index Convention" in tmap and tmap["AIM RDM Source Index Convention"].strip()
                    else None
                ),
                "source_axis_permutation": perm,
                "metric_convention": tmap["AIM RDM Metric Convention"].strip(),
                "label": tmap["AIM RDM Label"].strip() if "AIM RDM Label" in tmap and tmap["AIM RDM Label"].strip() else None,
                "has_trace": has_tr,
                "trace_real": tr_re,
                "trace_imag": tr_im,
                "has_expected_trace": has_exp_tr,
                "expected_trace_real": exp_re,
                "expected_trace_imag": exp_im,
                "trace_tolerance": float(tmap["AIM RDM Trace Tolerance"].strip()),
                "trace_verified": int(tmap["AIM RDM Trace Verified"].strip()),
                "real_values": re_vals,
                "imag_values": im_vals,
            })

    coverages: List[Dict[str, Any]] = []
    cov_body = _get_sec("AIM RDM Coverage")
    if cov_body is not None:
        for c_tag, c_body in _extract_top_tags(cov_body):
            if c_tag != "AIM RDM Coverage Record":
                continue
            legs: List[str] = []
            cmap: Dict[str, str] = {}
            for tag, body in _extract_top_tags(c_body):
                if tag == "AIM RDM Species Leg":
                    legs.append(body.strip())
                else:
                    cmap[tag] = body
            coverages.append({
                "state_id": int(cmap["AIM State ID"].strip()),
                "rank": int(cmap["AIM RDM Rank"].strip()),
                "density_kind": cmap["AIM Density Kind"].strip(),
                "species_by_leg": legs,
                "status": cmap["AIM RDM Coverage Status"].strip(),
                "reason": (
                    cmap["AIM RDM Coverage Reason"].strip()
                    if "AIM RDM Coverage Reason" in cmap and cmap["AIM RDM Coverage Reason"].strip()
                    else None
                ),
            })

    return {
        "schema_version": 1,
        "wfx_orbital_basis_id": wfx_orbital_basis_id,
        "states": states,
        "basis_roots": basis_roots,
        "basis_maps": basis_maps,
        "tensors": tensors,
        "coverages": coverages,
    }


def _write_aim_rdm_catalog_hdf5(g_rdm: h5py.Group, catalog: Dict[str, Any]) -> None:
    g_rdm.create_dataset("schema_version", data=np.int64(int(catalog.get("schema_version", 1))))

    g_cat = g_rdm.create_group("state_catalog")
    states = catalog.get("states", [])
    g_cat.attrs["record_count"] = np.int64(len(states))
    for i, st in enumerate(states):
        gs = g_cat.create_group(f"state_{i:020d}")
        gs.create_dataset("state_id", data=np.int64(st["state_id"]))
        for k in (
            "has_native_root",
            "has_ensemble_id",
            "has_ensemble_member",
            "has_multiplicity",
            "has_spin_projection",
            "has_energy",
            "has_ensemble_weight",
            "solved",
            "converged",
            "selected",
        ):
            gs.create_dataset(k, data=np.int64(st[k]))
        for sk in ("producer", "method", "symmetry", "spin_sector", "label", "ensemble_label", "data_status"):
            if st.get(sk):
                _put_h5_str_scalar(gs, sk, st[sk])
        if st["has_native_root"]:
            gs.create_dataset("native_root", data=np.int64(st["native_root"]))
            gs.create_dataset("root_index_base", data=np.int64(st["root_index_base"]))
            gs.create_dataset("root_resolved", data=np.int64(st["root_resolved"]))
        if st["has_ensemble_id"]:
            gs.create_dataset("ensemble_id", data=np.int64(st["ensemble_id"]))
        if st["has_ensemble_member"]:
            gs.create_dataset("ensemble_member", data=np.int64(st["ensemble_member"]))
        if st["has_multiplicity"]:
            gs.create_dataset("multiplicity", data=np.int64(st["multiplicity"]))
        if st["has_spin_projection"]:
            gs.create_dataset("spin_projection", data=np.float64(st["spin_projection"]))
        if st["has_energy"]:
            gs.create_dataset("energy_hartree", data=np.float64(st["energy_hartree"]))
        if st["has_ensemble_weight"]:
            gs.create_dataset("ensemble_weight", data=np.float64(st["ensemble_weight"]))
        gl = gs.create_group("links")
        links = st.get("links", [])
        gl.attrs["record_count"] = np.int64(len(links))
        for j, lnk in enumerate(links):
            glk = gl.create_group(f"link_{j:020d}")
            glk.create_dataset("state_id", data=np.int64(lnk["state_id"]))
            glk.create_dataset("record_id", data=np.int64(lnk["record_id"]))
            glk.create_dataset("rank", data=np.int64(lnk["rank"]))
            glk.create_dataset("wfx_ordinal", data=np.int64(lnk["wfx_ordinal"]))
            _put_h5_str_scalar(glk, "density_kind", lnk["density_kind"])
            _put_h5_str_scalar(glk, "storage", lnk["storage"])

    g_roots = g_rdm.create_group("basis_roots")
    roots = catalog.get("basis_roots", [])
    g_roots.attrs["record_count"] = np.int64(len(roots))
    for i, rt in enumerate(roots):
        gr = g_roots.create_group(f"root_{i:020d}")
        _put_h5_str_scalar(gr, "basis_id", rt["basis_id"])
        gr.create_dataset("n_functions", data=np.int64(rt["n_functions"]))

    g_maps = g_rdm.create_group("basis_maps")
    maps = catalog.get("basis_maps", [])
    g_maps.attrs["record_count"] = np.int64(len(maps))
    if catalog.get("wfx_orbital_basis_id"):
        _put_h5_str_scalar(g_maps, "wfx_orbital_basis_id", catalog["wfx_orbital_basis_id"])
    for i, mp in enumerate(maps):
        gm = g_maps.create_group(f"map_{i:020d}")
        _put_h5_str_scalar(gm, "basis_id", mp["basis_id"])
        _put_h5_str_scalar(gm, "parent_basis_id", mp["parent_basis_id"])
        gm.create_dataset("state_id", data=np.int64(mp["state_id"]))
        gm.create_dataset("n_parent_functions", data=np.int64(mp["n_parent_functions"]))
        gm.create_dataset("n_functions", data=np.int64(mp["n_functions"]))
        has_im = 1 if mp.get("coefficients_imag") is not None else 0
        has_atp = 1 if mp.get("active_to_parent") is not None else 0
        gm.create_dataset("has_imag", data=np.int64(has_im))
        gm.create_dataset("has_active_to_parent", data=np.int64(has_atp))
        gm.create_dataset("coefficients_real", data=np.asarray(mp["coefficients_real"], dtype=np.float64))
        if has_im:
            gm.create_dataset("coefficients_imag", data=np.asarray(mp["coefficients_imag"], dtype=np.float64))
        if has_atp:
            gm.create_dataset("active_to_parent", data=np.asarray(mp["active_to_parent"], dtype=np.int64))

    g_tens = g_rdm.create_group("tensors")
    tensors = catalog.get("tensors", [])
    g_tens.attrs["record_count"] = np.int64(len(tensors))
    for i, rec in enumerate(tensors):
        gt = g_tens.create_group(f"record_{i:020d}")
        axes = rec["axes"]
        re_vals = np.asarray(rec["real_values"], dtype=np.float64).ravel(order="C")
        has_im = 1 if rec.get("imag_values") is not None else 0
        has_perm = 1 if rec.get("source_axis_permutation") is not None else 0
        gt.create_dataset("record_id", data=np.int64(rec["record_id"]))
        gt.create_dataset("bra_state_id", data=np.int64(rec["bra_state_id"]))
        gt.create_dataset("ket_state_id", data=np.int64(rec["ket_state_id"]))
        gt.create_dataset("rank", data=np.int64(rec["rank"]))
        gt.create_dataset("n_axes", data=np.int64(len(axes)))
        gt.create_dataset("value_count", data=np.int64(re_vals.size))
        _put_h5_str_scalar(gt, "density_kind", rec["density_kind"])
        _put_h5_str_scalar(gt, "normalization", rec["normalization"])
        _put_h5_str_scalar(gt, "basis_scope", rec["basis_scope"])
        _put_h5_str_scalar(gt, "representation", rec["representation"])
        _put_h5_str_scalar(gt, "index_convention", rec["index_convention"])
        if rec.get("source_index_convention"):
            _put_h5_str_scalar(gt, "source_index_convention", rec["source_index_convention"])
        _put_h5_str_scalar(gt, "metric_convention", rec["metric_convention"])
        if rec.get("label"):
            _put_h5_str_scalar(gt, "label", rec["label"])
        gt.create_dataset("has_source_axis_permutation", data=np.int64(has_perm))
        if has_perm:
            gt.create_dataset(
                "source_axis_permutation",
                data=np.asarray(rec["source_axis_permutation"], dtype=np.int64),
            )
        gt.create_dataset("has_imag", data=np.int64(has_im))
        gt.create_dataset("has_trace", data=np.int64(rec["has_trace"]))
        gt.create_dataset("has_expected_trace", data=np.int64(rec["has_expected_trace"]))
        gt.create_dataset("trace_verified", data=np.int64(rec["trace_verified"]))
        gt.create_dataset("trace_tolerance", data=np.float64(rec["trace_tolerance"]))
        gt.create_dataset("trace_real", data=np.float64(rec["trace_real"]))
        gt.create_dataset("trace_imag", data=np.float64(rec["trace_imag"]))
        gt.create_dataset("expected_trace_real", data=np.float64(rec["expected_trace_real"]))
        gt.create_dataset("expected_trace_imag", data=np.float64(rec["expected_trace_imag"]))
        gt.create_dataset("dimensions", data=np.asarray(rec["dimensions"], dtype=np.int64))
        gt.create_dataset("real_values", data=re_vals)
        if has_im:
            gt.create_dataset("imag_values", data=np.asarray(rec["imag_values"], dtype=np.float64).ravel(order="C"))
        for ax_i, ax in enumerate(axes):
            ga = gt.create_group(f"axis_{ax_i:020d}")
            ga.create_dataset("axis_ordinal", data=np.int64(ax["axis_ordinal"]))
            ga.create_dataset("dimension", data=np.int64(ax["dimension"]))
            _put_h5_str_scalar(ga, "species", ax["species"])
            _put_h5_str_scalar(ga, "basis_id", ax["basis_id"])
            if ax.get("spin_component"):
                _put_h5_str_scalar(ga, "spin_component", ax["spin_component"])

    g_cov = g_rdm.create_group("coverage")
    covs = catalog.get("coverages", [])
    g_cov.attrs["record_count"] = np.int64(len(covs))
    for i, cov in enumerate(covs):
        gc = g_cov.create_group(f"coverage_{i:020d}")
        legs = cov["species_by_leg"]
        gc.create_dataset("state_id", data=np.int64(cov["state_id"]))
        gc.create_dataset("rank", data=np.int64(cov["rank"]))
        gc.create_dataset("species_count", data=np.int64(len(legs)))
        _put_h5_str_scalar(gc, "density_kind", cov["density_kind"])
        _put_h5_str_scalar(gc, "status", cov["status"])
        if cov.get("reason"):
            _put_h5_str_scalar(gc, "reason", cov["reason"])
        for leg_i, sp in enumerate(legs):
            gleg = gc.create_group(f"species_leg_{leg_i:020d}")
            gleg.create_dataset("leg_ordinal", data=np.int64(leg_i))
            _put_h5_str_scalar(gleg, "species", sp)


def _read_aim_rdm_catalog_from_hdf5(g_rdm: h5py.Group) -> Optional[Dict[str, Any]]:
    if "state_catalog" not in g_rdm:
        return None
    schema_version = int(g_rdm["schema_version"][()]) if "schema_version" in g_rdm else 1

    g_cat = g_rdm["state_catalog"]
    n_states = int(g_cat.attrs.get("record_count", len(g_cat.keys())))
    states: List[Dict[str, Any]] = []
    for i in range(n_states):
        gs = g_cat[f"state_{i:020d}"]
        gl = gs["links"]
        n_links = int(gl.attrs.get("record_count", len(gl.keys())))
        links: List[Dict[str, Any]] = []
        for j in range(n_links):
            glk = gl[f"link_{j:020d}"]
            links.append({
                "state_id": int(glk["state_id"][()]),
                "record_id": int(glk["record_id"][()]),
                "rank": int(glk["rank"][()]),
                "wfx_ordinal": int(glk["wfx_ordinal"][()]),
                "density_kind": _decode_h5_str(glk["density_kind"][()]),
                "storage": _decode_h5_str(glk["storage"][()]),
            })
        has_nr = int(gs["has_native_root"][()])
        has_ens_id = int(gs["has_ensemble_id"][()])
        has_ens_mem = int(gs["has_ensemble_member"][()])
        has_mult = int(gs["has_multiplicity"][()])
        has_sp_proj = int(gs["has_spin_projection"][()])
        has_en = int(gs["has_energy"][()])
        has_ens_wt = int(gs["has_ensemble_weight"][()])
        st_d: Dict[str, Any] = {
            "state_id": int(gs["state_id"][()]),
            "producer": _decode_h5_str(gs["producer"][()]) if "producer" in gs else None,
            "method": _decode_h5_str(gs["method"][()]) if "method" in gs else None,
            "has_native_root": has_nr,
            "symmetry": _decode_h5_str(gs["symmetry"][()]) if "symmetry" in gs else None,
            "spin_sector": _decode_h5_str(gs["spin_sector"][()]) if "spin_sector" in gs else None,
            "has_multiplicity": has_mult,
            "has_spin_projection": has_sp_proj,
            "label": _decode_h5_str(gs["label"][()]) if "label" in gs else None,
            "has_energy": has_en,
            "has_ensemble_id": has_ens_id,
            "ensemble_label": _decode_h5_str(gs["ensemble_label"][()]) if "ensemble_label" in gs else None,
            "has_ensemble_member": has_ens_mem,
            "has_ensemble_weight": has_ens_wt,
            "solved": int(gs["solved"][()]),
            "converged": int(gs["converged"][()]),
            "selected": int(gs["selected"][()]),
            "data_status": _decode_h5_str(gs["data_status"][()]) if "data_status" in gs else None,
            "links": links,
        }
        if has_nr:
            st_d["native_root"] = int(gs["native_root"][()])
            st_d["root_index_base"] = int(gs["root_index_base"][()])
            st_d["root_resolved"] = int(gs["root_resolved"][()]) if "root_resolved" in gs else 1
        if has_ens_id:
            st_d["ensemble_id"] = int(gs["ensemble_id"][()])
        if has_ens_mem:
            st_d["ensemble_member"] = int(gs["ensemble_member"][()])
        if has_mult:
            st_d["multiplicity"] = int(gs["multiplicity"][()])
        if has_sp_proj:
            st_d["spin_projection"] = float(gs["spin_projection"][()])
        if has_en:
            st_d["energy_hartree"] = float(gs["energy_hartree"][()])
        if has_ens_wt:
            st_d["ensemble_weight"] = float(gs["ensemble_weight"][()])
        states.append(st_d)

    basis_roots: List[Dict[str, Any]] = []
    if "basis_roots" in g_rdm:
        g_roots = g_rdm["basis_roots"]
        n_roots = int(g_roots.attrs.get("record_count", len(g_roots.keys())))
        for i in range(n_roots):
            gr = g_roots[f"root_{i:020d}"]
            basis_roots.append({
                "basis_id": _decode_h5_str(gr["basis_id"][()]),
                "n_functions": int(gr["n_functions"][()]),
            })

    basis_maps: List[Dict[str, Any]] = []
    wfx_orbital_basis_id: Optional[str] = None
    if "basis_maps" in g_rdm:
        g_maps = g_rdm["basis_maps"]
        if "wfx_orbital_basis_id" in g_maps:
            wfx_orbital_basis_id = _decode_h5_str(g_maps["wfx_orbital_basis_id"][()])
        n_maps = int(g_maps.attrs.get("record_count", sum(1 for k in g_maps.keys() if k.startswith("map_"))))
        for i in range(n_maps):
            gm = g_maps[f"map_{i:020d}"]
            n_par = int(gm["n_parent_functions"][()])
            n_fn = int(gm["n_functions"][()])
            has_im = int(gm["has_imag"][()])
            has_atp = int(gm["has_active_to_parent"][()])
            basis_maps.append({
                "basis_id": _decode_h5_str(gm["basis_id"][()]),
                "parent_basis_id": _decode_h5_str(gm["parent_basis_id"][()]),
                "state_id": int(gm["state_id"][()]),
                "n_parent_functions": n_par,
                "n_functions": n_fn,
                "coefficients_real": np.asarray(gm["coefficients_real"][:], dtype=np.float64).reshape(n_par, n_fn),
                "coefficients_imag": (
                    np.asarray(gm["coefficients_imag"][:], dtype=np.float64).reshape(n_par, n_fn)
                    if has_im and "coefficients_imag" in gm
                    else None
                ),
                "active_to_parent": (
                    np.asarray(gm["active_to_parent"][:], dtype=np.int64)
                    if has_atp and "active_to_parent" in gm
                    else None
                ),
            })

    tensors: List[Dict[str, Any]] = []
    if "tensors" in g_rdm:
        g_tens = g_rdm["tensors"]
        n_tens = int(g_tens.attrs.get("record_count", len(g_tens.keys())))
        for i in range(n_tens):
            gt = g_tens[f"record_{i:020d}"]
            n_axes = int(gt["n_axes"][()])
            axes: List[Dict[str, Any]] = []
            for ax_i in range(n_axes):
                ga = gt[f"axis_{ax_i:020d}"]
                ax_d: Dict[str, Any] = {
                    "axis_ordinal": int(ga["axis_ordinal"][()]),
                    "dimension": int(ga["dimension"][()]),
                    "species": _decode_h5_str(ga["species"][()]),
                    "basis_id": _decode_h5_str(ga["basis_id"][()]),
                }
                if "spin_component" in ga:
                    sc_txt = _decode_h5_str(ga["spin_component"][()])
                    if sc_txt:
                        ax_d["spin_component"] = sc_txt
                axes.append(ax_d)
            has_im = int(gt["has_imag"][()])
            has_perm = int(gt["has_source_axis_permutation"][()])
            tensors.append({
                "record_id": int(gt["record_id"][()]),
                "bra_state_id": int(gt["bra_state_id"][()]),
                "ket_state_id": int(gt["ket_state_id"][()]),
                "rank": int(gt["rank"][()]),
                "axes": axes,
                "dimensions": np.asarray(gt["dimensions"][:], dtype=np.int64),
                "density_kind": _decode_h5_str(gt["density_kind"][()]),
                "normalization": _decode_h5_str(gt["normalization"][()]),
                "basis_scope": _decode_h5_str(gt["basis_scope"][()]),
                "representation": _decode_h5_str(gt["representation"][()]),
                "index_convention": _decode_h5_str(gt["index_convention"][()]),
                "source_index_convention": (
                    _decode_h5_str(gt["source_index_convention"][()])
                    if "source_index_convention" in gt
                    else None
                ),
                "source_axis_permutation": (
                    np.asarray(gt["source_axis_permutation"][:], dtype=np.int64)
                    if has_perm and "source_axis_permutation" in gt
                    else None
                ),
                "metric_convention": _decode_h5_str(gt["metric_convention"][()]),
                "label": _decode_h5_str(gt["label"][()]) if "label" in gt else None,
                "has_trace": int(gt["has_trace"][()]),
                "trace_real": float(gt["trace_real"][()]),
                "trace_imag": float(gt["trace_imag"][()]),
                "has_expected_trace": int(gt["has_expected_trace"][()]),
                "expected_trace_real": float(gt["expected_trace_real"][()]),
                "expected_trace_imag": float(gt["expected_trace_imag"][()]),
                "trace_tolerance": float(gt["trace_tolerance"][()]),
                "trace_verified": int(gt["trace_verified"][()]),
                "real_values": np.asarray(gt["real_values"][:], dtype=np.float64).ravel(order="C"),
                "imag_values": (
                    np.asarray(gt["imag_values"][:], dtype=np.float64).ravel(order="C")
                    if has_im and "imag_values" in gt
                    else None
                ),
            })

    coverages: List[Dict[str, Any]] = []
    if "coverage" in g_rdm:
        g_cov = g_rdm["coverage"]
        n_cov = int(g_cov.attrs.get("record_count", len(g_cov.keys())))
        for i in range(n_cov):
            gc = g_cov[f"coverage_{i:020d}"]
            n_legs = int(gc["species_count"][()])
            legs = [
                _decode_h5_str(gc[f"species_leg_{leg_i:020d}/species"][()])
                for leg_i in range(n_legs)
            ]
            coverages.append({
                "state_id": int(gc["state_id"][()]),
                "rank": int(gc["rank"][()]),
                "density_kind": _decode_h5_str(gc["density_kind"][()]),
                "species_by_leg": legs,
                "status": _decode_h5_str(gc["status"][()]),
                "reason": _decode_h5_str(gc["reason"][()]) if "reason" in gc else None,
            })

    return {
        "schema_version": schema_version,
        "wfx_orbital_basis_id": wfx_orbital_basis_id,
        "states": states,
        "basis_roots": basis_roots,
        "basis_maps": basis_maps,
        "tensors": tensors,
        "coverages": coverages,
    }


def _assert_aim_rdm_catalog_matches(
    wfx_cat: Dict[str, Any],
    h5_cat: Dict[str, Any],
    atol: float,
    rtol: float,
) -> None:
    if int(h5_cat.get("schema_version", -1)) != int(wfx_cat.get("schema_version", 1)):
        raise AssertionError("rdm/schema_version mismatch between .wfx and .aimh5")
    if (h5_cat.get("wfx_orbital_basis_id") or None) != (wfx_cat.get("wfx_orbital_basis_id") or None):
        raise AssertionError("rdm/basis_maps/wfx_orbital_basis_id mismatch between .wfx and .aimh5")

    ws_list, hs_list = wfx_cat["states"], h5_cat["states"]
    if len(ws_list) != len(hs_list):
        raise AssertionError(f"rdm/state_catalog count mismatch: {len(ws_list)} vs {len(hs_list)}")
    for ws, hs in zip(ws_list, hs_list):
        for k in (
            "state_id", "producer", "method", "has_native_root", "symmetry", "spin_sector",
            "has_multiplicity", "label", "has_energy", "has_ensemble_id", "ensemble_label",
            "has_ensemble_member", "has_ensemble_weight", "solved", "converged", "selected",
            "data_status",
        ):
            if ws.get(k) != hs.get(k):
                raise AssertionError(f"rdm/state_catalog state {ws.get('state_id')} field {k} mismatch")
        if ws["has_native_root"]:
            for k in ("native_root", "root_index_base", "root_resolved"):
                if ws.get(k) != hs.get(k):
                    raise AssertionError(f"rdm/state_catalog state {ws['state_id']} native root field {k} mismatch")
        if ws["has_multiplicity"] and ws["multiplicity"] != hs["multiplicity"]:
            raise AssertionError(f"rdm/state_catalog state {ws['state_id']} multiplicity mismatch")
        if ws["has_spin_projection"] and not np.isclose(ws["spin_projection"], hs["spin_projection"], atol=atol, rtol=rtol):
            raise AssertionError(f"rdm/state_catalog state {ws['state_id']} spin_projection mismatch")
        if ws["has_energy"] and not np.isclose(ws["energy_hartree"], hs["energy_hartree"], atol=atol, rtol=rtol):
            raise AssertionError(f"rdm/state_catalog state {ws['state_id']} energy_hartree mismatch")
        if ws["has_ensemble_id"] and ws["ensemble_id"] != hs["ensemble_id"]:
            raise AssertionError(f"rdm/state_catalog state {ws['state_id']} ensemble_id mismatch")
        if ws["has_ensemble_member"] and ws["ensemble_member"] != hs["ensemble_member"]:
            raise AssertionError(f"rdm/state_catalog state {ws['state_id']} ensemble_member mismatch")
        if ws["has_ensemble_weight"] and not np.isclose(ws["ensemble_weight"], hs["ensemble_weight"], atol=atol, rtol=rtol):
            raise AssertionError(f"rdm/state_catalog state {ws['state_id']} ensemble_weight mismatch")
        if ws["links"] != hs["links"]:
            raise AssertionError(f"rdm/state_catalog state {ws['state_id']} links mismatch")

    if wfx_cat["basis_roots"] != h5_cat["basis_roots"]:
        raise AssertionError("rdm/basis_roots mismatch between .wfx and .aimh5")

    wm_list, hm_list = wfx_cat["basis_maps"], h5_cat["basis_maps"]
    if len(wm_list) != len(hm_list):
        raise AssertionError(f"rdm/basis_maps count mismatch: {len(wm_list)} vs {len(hm_list)}")
    for idx_m, (wm, hm) in enumerate(zip(wm_list, hm_list)):
        for k in ("basis_id", "parent_basis_id", "state_id", "n_parent_functions", "n_functions"):
            if wm[k] != hm[k]:
                raise AssertionError(f"rdm/basis_maps[{idx_m}] field {k} mismatch")
        if not np.allclose(wm["coefficients_real"], hm["coefficients_real"], atol=atol, rtol=rtol):
            raise AssertionError(f"rdm/basis_maps[{idx_m}] coefficients_real mismatch")
        if (wm["coefficients_imag"] is None) != (hm["coefficients_imag"] is None):
            raise AssertionError(f"rdm/basis_maps[{idx_m}] coefficients_imag presence mismatch")
        if wm["coefficients_imag"] is not None and not np.allclose(wm["coefficients_imag"], hm["coefficients_imag"], atol=atol, rtol=rtol):
            raise AssertionError(f"rdm/basis_maps[{idx_m}] coefficients_imag mismatch")
        if (wm["active_to_parent"] is None) != (hm["active_to_parent"] is None):
            raise AssertionError(f"rdm/basis_maps[{idx_m}] active_to_parent presence mismatch")
        if wm["active_to_parent"] is not None and not np.array_equal(wm["active_to_parent"], hm["active_to_parent"]):
            raise AssertionError(f"rdm/basis_maps[{idx_m}] active_to_parent mismatch")

    wt_list, ht_list = wfx_cat["tensors"], h5_cat["tensors"]
    if len(wt_list) != len(ht_list):
        raise AssertionError(f"rdm/tensors count mismatch: {len(wt_list)} vs {len(ht_list)}")
    for idx_t, (wt, ht) in enumerate(zip(wt_list, ht_list)):
        for k in (
            "record_id", "bra_state_id", "ket_state_id", "rank", "axes",
            "density_kind", "normalization", "basis_scope", "representation",
            "index_convention", "source_index_convention", "metric_convention",
            "label", "has_trace", "has_expected_trace", "trace_verified",
        ):
            if wt.get(k) != ht.get(k):
                raise AssertionError(f"rdm/tensors[{idx_t}] field {k} mismatch")
        if not np.array_equal(wt["dimensions"], ht["dimensions"]):
            raise AssertionError(f"rdm/tensors[{idx_t}] dimensions mismatch")
        if (wt["source_axis_permutation"] is None) != (ht["source_axis_permutation"] is None):
            raise AssertionError(f"rdm/tensors[{idx_t}] source_axis_permutation presence mismatch")
        if wt["source_axis_permutation"] is not None and not np.array_equal(wt["source_axis_permutation"], ht["source_axis_permutation"]):
            raise AssertionError(f"rdm/tensors[{idx_t}] source_axis_permutation mismatch")
        if not np.allclose(wt["real_values"], ht["real_values"], atol=atol, rtol=rtol):
            raise AssertionError(f"rdm/tensors[{idx_t}] real_values mismatch")
        if (wt["imag_values"] is None) != (ht["imag_values"] is None):
            raise AssertionError(f"rdm/tensors[{idx_t}] imag_values presence mismatch")
        if wt["imag_values"] is not None and not np.allclose(wt["imag_values"], ht["imag_values"], atol=atol, rtol=rtol):
            raise AssertionError(f"rdm/tensors[{idx_t}] imag_values mismatch")
        if wt["has_trace"]:
            if (not np.isclose(wt["trace_real"], ht["trace_real"], atol=atol, rtol=rtol)
                    or not np.isclose(wt["trace_imag"], ht["trace_imag"], atol=atol, rtol=rtol)):
                raise AssertionError(f"rdm/tensors[{idx_t}] trace mismatch")
        if wt["has_expected_trace"]:
            if (not np.isclose(wt["expected_trace_real"], ht["expected_trace_real"], atol=atol, rtol=rtol)
                    or not np.isclose(wt["expected_trace_imag"], ht["expected_trace_imag"], atol=atol, rtol=rtol)):
                raise AssertionError(f"rdm/tensors[{idx_t}] expected_trace mismatch")

    if wfx_cat["coverages"] != h5_cat["coverages"]:
        raise AssertionError("rdm/coverage mismatch between .wfx and .aimh5")


def write_aimh5_from_wfx(
    wfx_path: Union[str, Path],
    h5_path: Union[str, Path],
    mol_id: Optional[str] = None,
    smat_l: Optional[np.ndarray] = None,
    smat_s: Optional[np.ndarray] = None,
    potnuc: Optional[float] = None,
) -> None:
    """Write a canonical 14-group AIM HDF5 (aimh5 v1.0, libver V110) container from a .wfx file."""
    text = Path(wfx_path).read_text(encoding="utf-8")
    top_blocks = _extract_top_tags(text)
    block_map = dict(top_blocks)
    neo_archive = (_parse_neo_basis_shell_archive(block_map["AIM NEO Species Basis Shell Archive"])
                   if "AIM NEO Species Basis Shell Archive" in block_map else None)

    title_str = block_map.get("Title", "DIRAC Wavefunction").strip()
    keywords_str = block_map.get("Keywords", "GTO").strip()
    model_str = block_map.get("Model", "Unknown").strip()
    n_nuc = int(block_map["Number of Nuclei"].strip())
    n_prim_l = int(block_map["Number of Primitives"].strip())
    n_occ = int(block_map["Number of Occupied Molecular Orbitals"].strip()) if "Number of Occupied Molecular Orbitals" in block_map else 0
    n_ext_mo = int(block_map["Extended MO Count"].strip()) if "Extended MO Count" in block_map else 0
    n_pert = int(block_map["Number of Perturbations"].strip()) if "Number of Perturbations" in block_map else 0
    net_chg = float(block_map["Net Charge"].strip()) if "Net Charge" in block_map else 0.0
    n_elec = float(block_map["Number of Electrons"].strip())
    n_alpha = int(block_map["Number of Alpha Electrons"].strip()) if "Number of Alpha Electrons" in block_map else 0
    n_beta = int(block_map["Number of Beta Electrons"].strip()) if "Number of Beta Electrons" in block_map else 0
    mult = int(block_map["Electronic Spin Multiplicity"].strip()) if "Electronic Spin Multiplicity" in block_map else 1
    e_tot = float(block_map["Energy = T + Vne + Vee + Vnn"].strip()) if "Energy = T + Vne + Vee + Vnn" in block_map else None
    virial = float(block_map["Virial Ratio (-V/T)"].strip()) if "Virial Ratio (-V/T)" in block_map else 2.0

    nuc_charges = np.fromstring(block_map["Nuclear Charges"], sep=" ", dtype=np.float64)
    if "Atomic Numbers" in block_map:
        atomic_nums = np.fromstring(block_map["Atomic Numbers"], sep=" ", dtype=np.float64)
    else:
        atomic_nums = np.rint(nuc_charges).astype(np.float64)
    nuc_coords = np.fromstring(block_map["Nuclear Cartesian Coordinates"], sep=" ", dtype=np.float64).reshape(n_nuc, 3)
    if "Nuclear Names" in block_map:
        nuc_names = [ln.strip() for ln in block_map["Nuclear Names"].splitlines() if ln.strip()]
    else:
        nuc_names = [f"A{i + 1}" for i in range(n_nuc)]

    p_ctr_l_1 = np.fromstring(block_map["Primitive Centers"], sep=" ", dtype=np.int32)
    p_type_l = np.fromstring(block_map["Primitive Types"], sep=" ", dtype=np.int32)
    p_exp_l = np.fromstring(block_map["Primitive Exponents"], sep=" ", dtype=np.float64)
    lmn_l = _decode_lxyz_for_prims(block_map.get("Primitive Exponents Lx Ly Lz"), p_type_l, n_prim_l)

    has_rel = "Relativistic 4c and X2C Spinor Blocks" in block_map
    rel_blocks = _extract_top_tags(block_map["Relativistic 4c and X2C Spinor Blocks"]) if has_rel else []
    rel_map = dict(rel_blocks)

    c_au = float(block_map["Speed of Light au"].strip()) if "Speed of Light au" in block_map else 137.035999084
    ham_str = "NONRELATIVISTIC"
    nuc_model = "POINT"
    nuc_gauss_exp: Optional[np.ndarray] = None
    kramers_mode = "KR"
    n_prim_s = 0
    p_ctr_s_1 = np.zeros(0, dtype=np.int32)
    p_type_s = np.zeros(0, dtype=np.int32)
    p_exp_s = np.zeros(0, dtype=np.float64)
    lmn_s = np.zeros((0, 3), dtype=np.int32)

    if has_rel:
        if "Relativistic Hamiltonian" in rel_map:
            hp = rel_map["Relativistic Hamiltonian"].split()
            ham_str = hp[0]
            if len(hp) > 1:
                c_au = float(hp[1])
        if "Nuclear Charge Distribution" in rel_map:
            nuc_model = rel_map["Nuclear Charge Distribution"].strip()
        if "Nuclear Gaussian Exponents" in rel_map:
            nuc_gauss_exp = np.fromstring(rel_map["Nuclear Gaussian Exponents"], sep=" ", dtype=np.float64)
        if "Kramers Symmetry Mode" in rel_map:
            kramers_mode = rel_map["Kramers Symmetry Mode"].strip()
        if "Small Component Primitive Count" in rel_map:
            n_prim_s = int(rel_map["Small Component Primitive Count"].strip())
        if n_prim_s > 0:
            p_ctr_s_1 = np.fromstring(rel_map["Small Component Primitive Centers"], sep=" ", dtype=np.int32)
            p_type_s = np.fromstring(rel_map["Small Component Primitive Types"], sep=" ", dtype=np.int32)
            p_exp_s = np.fromstring(rel_map["Small Component Primitive Exponents"], sep=" ", dtype=np.float64)
            lmn_s = _decode_lxyz_for_prims(
                rel_map.get("Small Component Primitive Exponents Lx Ly Lz"), p_type_s, n_prim_s
            )

    if smat_l is None:
        coords_l = nuc_coords[p_ctr_l_1 - 1] if n_prim_l > 0 else np.zeros((0, 3), dtype=np.float64)
        smat_l_arr = compute_raw_primitive_overlap(coords_l, lmn_l, p_exp_l) if n_prim_l > 0 else np.zeros((0, 0), dtype=np.float64)
    else:
        smat_l_arr = np.asarray(smat_l, dtype=np.float64)

    if n_prim_s > 0:
        if smat_s is None:
            coords_s = nuc_coords[p_ctr_s_1 - 1]
            smat_s_arr = compute_raw_primitive_overlap(coords_s, lmn_s, p_exp_s)
        else:
            smat_s_arr = np.asarray(smat_s, dtype=np.float64)
    else:
        smat_s_arr = np.zeros((0, 0), dtype=np.float64)

    vnn_val = float(potnuc) if potnuc is not None else _compute_nuclear_repulsion_energy(nuc_charges, nuc_coords)

    h5_p = Path(h5_path)
    h5_p.parent.mkdir(parents=True, exist_ok=True)
    pga_ver = block_map.get("PGA Extended WFX Version", "PGA-WFX-2.0  DIRAC" if has_rel else "").strip()
    aim_ver = (block_map.get("AIM Extended WFX Version") or block_map.get("QTAIM Extended WFX Version") or "AIM-WFX-3.0  DIRAC").strip()
    source_tag = pga_ver or aim_ver or "WFX"

    if mol_id is None:
        write_target = h5_p.with_suffix(h5_p.suffix + ".tmp")
        open_mode = "w"
    else:
        for ch in mol_id:
            if ch in ("/", "\\", "#") or ord(ch) < 0x20:
                raise ValueError(f"Invalid AIM HDF5 molecule ID: {mol_id!r}")
        write_target = h5_p
        open_mode = "a" if h5_p.is_file() else "w"

    with h5py.File(write_target, open_mode, libver=("v110", "v110")) as hf:
        if mol_id is None:
            root = hf
            _write_aimh5_molecule_attrs(root, title_str, source_tag)
        else:
            if "format" not in hf.attrs:
                hf.attrs["format"] = np.bytes_("aimh5")
                hf.attrs["format_name"] = np.bytes_("AIM HDF5")
                hf.attrs["format_version"] = np.bytes_("1.0.0")
                hf.attrs["hdf5_libver"] = np.bytes_("v110")
                hf.attrs["units"] = np.bytes_("hartree_atomic_units")
                hf.attrs["index_base"] = np.int32(0)
                hf.attrs["producer"] = np.bytes_("DIRAC")
                hf.attrs["project_title"] = np.bytes_("DIRAC AIM HDF5 Project")
            g_proj = hf.require_group("project")
            g_mols = hf.require_group("molecules")
            if mol_id in g_mols:
                del g_mols[mol_id]
            root = g_mols.create_group(mol_id)
            _write_aimh5_molecule_attrs(root, title_str, source_tag)

            existing_ids: List[str] = []
            if "molecule_ids" in g_proj:
                existing_ids = [s for s in _decode_h5_str_array(g_proj["molecule_ids"][:]) if s]
            if mol_id not in existing_ids:
                existing_ids.append(mol_id)
            _replace_str_array_dset(g_proj, "molecule_ids", existing_ids, min_len=16)
            g_proj.attrs["title"] = np.bytes_("DIRAC AIM HDF5 Project")
            g_proj.attrs["active_molecule"] = np.bytes_(mol_id)
            g_proj.attrs["molecule_count"] = np.int32(len(existing_ids))

        g_geom = root.create_group("geometry")
        g_sys = root.create_group("system")
        g_bas = root.create_group("basis")
        g_orb = root.create_group("orbitals")
        g_rdm = root.create_group("rdm")
        g_fld = root.create_group("fields")
        g_mc = root.create_group("multicomponent")
        g_int = root.create_group("integrals")
        g_approx = root.create_group("approx_density")
        g_qt = root.create_group("aim")
        g_meta = root.create_group("metadata")
        g_traj = root.create_group("trajectory")
        g_resp = root.create_group("response")
        g_pass = root.create_group("wfx_passthrough")

        # 1. /geometry
        g_geom.create_dataset("n_atoms", data=np.int32(n_nuc))
        g_geom.create_dataset("atomic_numbers", data=atomic_nums)
        g_geom.create_dataset("nuclear_charges", data=nuc_charges)
        g_geom.create_dataset("coordinates_bohr", data=nuc_coords)
        _put_h5_str_array(g_geom, "nuclear_names", nuc_names, min_len=8)
        _put_h5_str_scalar(g_geom, "nuclear_charge_model", nuc_model)
        if nuc_gauss_exp is not None:
            g_geom.create_dataset("nuclear_gaussian_exponents", data=nuc_gauss_exp)

        # 2. /system
        _put_h5_str_scalar(g_sys, "title", title_str)
        _put_h5_str_scalar(g_sys, "keywords", keywords_str)
        _put_h5_str_scalar(g_sys, "model", model_str)
        if "AIM Exchange-Correlation Functional" in block_map:
            _put_h5_str_scalar(g_sys, "xc_functional", block_map["AIM Exchange-Correlation Functional"].strip())
        if "AIM Pair Density Unavailable" in block_map:
            g_sys.create_dataset("pair_density_unavailable", data=np.int32(1))
        g_sys.create_dataset("net_charge", data=np.float64(net_chg))
        g_sys.create_dataset("n_electrons", data=np.float64(n_elec))
        g_sys.create_dataset("n_alpha_electrons", data=np.int32(n_alpha))
        g_sys.create_dataset("n_beta_electrons", data=np.int32(n_beta))
        g_sys.create_dataset("multiplicity", data=np.int32(mult))
        g_sys.create_dataset("n_perturbations", data=np.int32(n_pert))
        if e_tot is not None:
            g_sys.create_dataset("energy_hartree", data=np.float64(e_tot))
        g_sys.create_dataset("virial_ratio", data=np.float64(virial))
        four_component = n_prim_s > 0 or ham_str.startswith("4C") or ham_str == "SF-DYALL"
        spin_free = (not has_rel or ham_str.startswith("SF-") or ham_str == "LEVY-LEBLOND"
                     or ("Relativistic Hamiltonian" in rel_map and ham_str == "NONRELATIVISTIC"))
        g_sys.create_dataset("is_four_component", data=np.int32(four_component))
        g_sys.create_dataset("is_spinor", data=np.int32(has_rel))
        g_sys.create_dataset("is_spin_free", data=np.int32(spin_free))
        g_sys.create_dataset("c_au", data=np.float64(c_au))
        if has_rel:
            _put_h5_str_scalar(g_sys, "relativistic_hamiltonian", ham_str)
            _put_h5_str_scalar(g_sys, "kramers_symmetry_mode", kramers_mode)
            if "AIM Two-Electron Integral Classes" in rel_map:
                cls = np.fromstring(rel_map["AIM Two-Electron Integral Classes"], sep=" ", dtype=np.int32)
                if cls.size == 4:
                    g_sys.create_dataset("two_electron_integral_classes", data=cls)
            if "AIM Small-Small Model" in rel_map:
                _put_h5_str_scalar(g_sys, "small_small_model", rel_map["AIM Small-Small Model"].strip())
            if "AIM Small-Small Model Energy Hartree" in rel_map:
                g_sys.create_dataset("small_small_model_energy_hartree",
                                     data=np.float64(float(rel_map["AIM Small-Small Model Energy Hartree"].split()[0])))
            if "AIM Small Component Atomic Charges" in rel_map:
                q_sc = np.fromstring(rel_map["AIM Small Component Atomic Charges"], sep=" ", dtype=np.float64)
                if q_sc.size == n_nuc:
                    g_sys.create_dataset("small_component_atomic_charges", data=q_sc)
        if "AIM Native Energy Terms" in block_map:
            net_state, net_identity, net_names, net_vals = "", "", [], []
            for ln in block_map["AIM Native Energy Terms"].splitlines():
                parts = ln.split(None, 1)
                if len(parts) < 2:
                    continue
                if parts[0] == "STATE":
                    net_state = parts[1].strip()
                elif parts[0] == "IDENTITY":
                    net_identity = parts[1].strip()
                else:
                    net_names.append(parts[0])
                    net_vals.append(float(parts[1].split()[0]))
            g_net = g_sys.create_group("native_energy_terms")
            _put_h5_str_scalar(g_net, "state", net_state)
            _put_h5_str_scalar(g_net, "identity", net_identity)
            g_net.create_dataset("names", data=np.array([n.encode() for n in net_names], dtype="S32"))
            g_net.create_dataset("values_hartree", data=np.asarray(net_vals, dtype=np.float64))
        if pga_ver:
            _put_h5_str_scalar(g_sys, "pga_extended_wfx_version", pga_ver)
        if aim_ver:
            _put_h5_str_scalar(g_sys, "aim_extended_wfx_version", aim_ver)

        # 3. /basis (0-based center_index, explicit 1D lx/ly/lz)
        g_elu = g_bas.create_group("electronic_large").create_group("unrolled_primitives")
        g_elu.create_dataset("n_primitives", data=np.int32(n_prim_l))
        if n_prim_l > 0:
            g_elu.create_dataset("center_index", data=(p_ctr_l_1 - 1).astype(np.int32))
            g_elu.create_dataset("lx", data=lmn_l[:, 0].astype(np.int32))
            g_elu.create_dataset("ly", data=lmn_l[:, 1].astype(np.int32))
            g_elu.create_dataset("lz", data=lmn_l[:, 2].astype(np.int32))
            g_elu.create_dataset("exponents", data=p_exp_l.astype(np.float64))

        if n_prim_s > 0:
            g_esu = g_bas.create_group("electronic_small").create_group("unrolled_primitives")
            g_esu.create_dataset("n_primitives", data=np.int32(n_prim_s))
            g_esu.create_dataset("center_index", data=(p_ctr_s_1 - 1).astype(np.int32))
            g_esu.create_dataset("lx", data=lmn_s[:, 0].astype(np.int32))
            g_esu.create_dataset("ly", data=lmn_s[:, 1].astype(np.int32))
            g_esu.create_dataset("lz", data=lmn_s[:, 2].astype(np.int32))
            g_esu.create_dataset("exponents", data=p_exp_s.astype(np.float64))

        if neo_archive is not None:
            g_neo = g_bas.create_group("neo_species_shell_archive")
            for key in ("n_species", "n_shell_records", "n_primitives"):
                g_neo.create_dataset(key, data=np.int32(neo_archive[key][0]))
            for key in ("species_center_index", "species_index", "center_index", "angular_momentum",
                        "is_cartesian", "group_index", "coefficients_are_normalized", "primitive_offsets"):
                g_neo.create_dataset(key, data=np.asarray(neo_archive[key], dtype=np.int32))
            for key in ("species_mass_me", "species_charge", "exponents", "contraction_coefficients"):
                g_neo.create_dataset(key, data=np.asarray(neo_archive[key], dtype=np.float64))

        # 4. /orbitals
        g_orb.create_dataset("mo_count", data=np.int32(n_occ))
        if n_occ > 0:
            no_occ = np.fromstring(block_map["Molecular Orbital Occupation Numbers"], sep=" ", dtype=np.float64)
            no_ene = (
                np.fromstring(block_map["Molecular Orbital Energies"], sep=" ", dtype=np.float64)
                if "Molecular Orbital Energies" in block_map
                else np.zeros(n_occ, dtype=np.float64)
            )
            sp_types = (
                [ln.strip() for ln in block_map["Molecular Orbital Spin Types"].splitlines() if ln.strip()]
                if "Molecular Orbital Spin Types" in block_map
                else ["Alpha and Beta"] * n_occ
            )
            mo_c = _parse_mo_coef_blocks(block_map["Molecular Orbital Primitive Coefficients"], n_occ, n_prim_l)
            g_orb.create_dataset("occupations", data=no_occ)
            g_orb.create_dataset("energies_hartree", data=no_ene)
            _put_h5_str_array(g_orb, "spin_types", sp_types, min_len=16)
            g_orb.create_dataset("prim_coeffs_re", data=mo_c)
        if n_ext_mo > 0 and "Extended MO Primitive Coefficients" in block_map:
            ext_c = _parse_mo_coef_blocks(block_map["Extended MO Primitive Coefficients"], n_ext_mo, n_prim_l)
            g_orb.create_dataset("extended_mo_count", data=np.int32(n_ext_mo))
            g_orb.create_dataset("extended_prim_coeffs_re", data=ext_c)

        if has_rel:
            n_kp = int(rel_map["Kramers Pair Spinor Count"].strip())
            n_spinors = int(rel_map["Kramers Spinor Count"].strip()) if "Kramers Spinor Count" in rel_map else (2 * n_kp)
            g_orb.create_dataset("n_spinors", data=np.int32(n_spinors))
            g_orb.create_dataset("n_kramers_pairs", data=np.int32(n_kp))

            if "Kramers Spinor Quaternion Coefficients" in rel_map:
                pairs = re.findall(
                    r"<Kramers Pair>\s*(.*?)\s*</Kramers Pair>",
                    rel_map["Kramers Spinor Quaternion Coefficients"],
                    re.DOTALL,
                )
                gkq = g_orb.create_group("kramers_quaternion")
                p_idx0 = np.zeros(n_kp, dtype=np.int32)
                p_ene = np.zeros(n_kp, dtype=np.float64)
                p_occ = np.zeros(n_kp, dtype=np.float64)
                p_cls = np.zeros(n_kp, dtype=np.int32)
                ql = np.zeros((n_kp, n_prim_l, 4), dtype=np.float64)
                qs = np.zeros((n_kp, n_prim_s, 4), dtype=np.float64) if n_prim_s > 0 else None
                for pi, pblk in enumerate(pairs):
                    ht = pblk.splitlines()[0].split()
                    p_idx0[pi] = int(ht[0]) - 1
                    p_ene[pi] = _float_or_nan(ht[1])
                    p_occ[pi] = float(ht[2])
                    p_cls[pi] = int(ht[3]) if len(ht) > 3 else 0
                    sub = dict(_extract_top_tags(pblk))
                    ql[pi] = np.fromstring(sub["Large Quaternion Q0 Q1 Q2 Q3"], sep=" ", dtype=np.float64).reshape(n_prim_l, 4)
                    if n_prim_s > 0 and qs is not None:
                        qs[pi] = np.fromstring(sub["Small Quaternion Q0 Q1 Q2 Q3"], sep=" ", dtype=np.float64).reshape(n_prim_s, 4)
                gkq.create_dataset("pair_index", data=p_idx0)
                gkq.create_dataset("energies_hartree", data=p_ene)
                gkq.create_dataset("occupations", data=p_occ)
                gkq.create_dataset("shell_class", data=p_cls)
                gkq.create_dataset("large_q0123", data=ql)
                if qs is not None:
                    gkq.create_dataset("small_q0123", data=qs)

            if "Quaternion Kramers Spinor Basis" in rel_map:
                sp_body = rel_map["Quaternion Kramers Spinor Basis"]
                sp_parts = re.split(r"<Spinor Number>\s*\d+\s*</Spinor Number>", sp_body)[1:]
                n_sp_b = len(sp_parts)
                gsp = g_orb.create_group("spinor_basis")
                s_pair0 = np.zeros(n_sp_b, dtype=np.int32)
                s_bar = np.zeros(n_sp_b, dtype=np.int32)
                s_ene = np.zeros(n_sp_b, dtype=np.float64)
                s_occ = np.zeros(n_sp_b, dtype=np.float64)
                s_cls = np.zeros(n_sp_b, dtype=np.int32)
                sl = np.zeros((n_sp_b, n_prim_l, 4), dtype=np.float64)
                ss = np.zeros((n_sp_b, n_prim_s, 4), dtype=np.float64) if n_prim_s > 0 else None
                for si, sblk in enumerate(sp_parts):
                    slines = [ln for ln in sblk.splitlines() if ln.strip()]
                    ht = slines[0].split()
                    s_pair0[si] = int(ht[0]) - 1
                    s_bar[si] = int(ht[1])
                    s_ene[si] = _float_or_nan(ht[2])
                    s_occ[si] = float(ht[3])
                    s_cls[si] = int(ht[4])
                    sub = dict(_extract_top_tags(sblk))
                    sl[si] = np.fromstring(sub["Large Spinor AlphaRe AlphaIm BetaRe BetaIm"], sep=" ", dtype=np.float64).reshape(n_prim_l, 4)
                    if n_prim_s > 0 and ss is not None:
                        ss[si] = np.fromstring(sub["Small Spinor AlphaRe AlphaIm BetaRe BetaIm"], sep=" ", dtype=np.float64).reshape(n_prim_s, 4)
                gsp.create_dataset("pair_index", data=s_pair0)
                gsp.create_dataset("kramers_partner", data=s_bar)
                gsp.create_dataset("energies_hartree", data=s_ene)
                gsp.create_dataset("occupations", data=s_occ)
                gsp.create_dataset("shell_class", data=s_cls)
                gsp.create_dataset("large_alpha_beta_re_im", data=sl)
                if ss is not None:
                    gsp.create_dataset("small_alpha_beta_re_im", data=ss)

        # 5. /rdm
        if "State Ensemble Metadata" in block_map:
            slines = [ln.strip() for ln in block_map["State Ensemble Metadata"].splitlines() if ln.strip()]
            n_st = int(slines[0])
            gens = g_rdm.create_group("state_ensemble")
            gens.create_dataset("state_count", data=np.int32(n_st))
            s_idx, s_mult, s_irr, s_wt, s_ene, s_lbl = [], [], [], [], [], []
            for ln in slines[1 : 1 + n_st]:
                toks = ln.split(None, 5)
                s_idx.append(int(toks[0]) - 1)
                s_mult.append(int(toks[1]))
                s_irr.append(int(toks[2]))
                s_wt.append(float(toks[3]))
                s_ene.append(float(toks[4]))
                s_lbl.append(toks[5])
            gens.create_dataset("state_index", data=np.asarray(s_idx, dtype=np.int32))
            gens.create_dataset("multiplicity", data=np.asarray(s_mult, dtype=np.int32))
            gens.create_dataset("irrep", data=np.asarray(s_irr, dtype=np.int32))
            gens.create_dataset("weight", data=np.asarray(s_wt, dtype=np.float64))
            gens.create_dataset("energy_hartree", data=np.asarray(s_ene, dtype=np.float64))
            _put_h5_str_array(gens, "label", s_lbl, min_len=64)

        if "State Specific 1-RDMs" in block_map:
            rblocks = re.findall(r"<RDM Block>\s*(.*?)\s*</RDM Block>", block_map["State Specific 1-RDMs"], re.DOTALL)
            gss = g_rdm.create_group("state_specific_1rdm")
            dim_1 = n_ext_mo if n_ext_mo > 0 else n_occ
            gss.create_dataset("block_count", data=np.int32(len(rblocks)))
            gss.create_dataset("dimension", data=np.int32(dim_1))
            r_st, r_kind, r_mats = [], [], []
            for blk in rblocks:
                blines = [ln for ln in blk.splitlines() if ln.strip()]
                hdr = blines[0].split()
                r_st.append(int(hdr[0]) - 1)
                r_kind.append(hdr[1])
                r_mats.append(np.fromstring(" ".join(blines[1:]), sep=" ", dtype=np.float64).reshape(dim_1, dim_1))
            gss.create_dataset("state_index", data=np.asarray(r_st, dtype=np.int32))
            _put_h5_str_array(gss, "kind", r_kind, min_len=32)
            gss.create_dataset("matrices", data=np.stack(r_mats, axis=0))

        if "Active 2-RDMs" in block_map:
            body_a2 = block_map["Active 2-RDMs"]
            b_blocks = re.findall(r"<2RDM Block>\s*(.*?)\s*</2RDM Block>", body_a2, re.DOTALL)
            pre = re.split(r"<2RDM Block>", body_a2, maxsplit=1)[0]
            pre_ints = np.fromstring(pre, sep=" ", dtype=np.int32)
            n_act = int(pre_ints[0])
            act_idx0 = (pre_ints[1 : 1 + n_act] - 1).astype(np.int32)
            ga2 = g_rdm.create_group("active_2rdm")
            ga2.create_dataset("n_active", data=np.int32(n_act))
            ga2.create_dataset("active_mo_indices", data=act_idx0)
            a2_st, a2_tens = [], []
            for blk in b_blocks:
                blines = [ln for ln in blk.splitlines() if ln.strip()]
                a2_st.append(int(blines[0].strip()) - 1)
                a2_tens.append(np.fromstring(" ".join(blines[1:]), sep=" ", dtype=np.float64))
            ga2.create_dataset("block_count", data=np.int32(len(b_blocks)))
            ga2.create_dataset("state_index", data=np.asarray(a2_st, dtype=np.int32))
            ga2.create_dataset("tensors", data=np.stack(a2_tens, axis=0))

        if has_rel:
            if "KR-SA-GASSCF Convergence" in rel_map:
                clines = [ln.strip() for ln in rel_map["KR-SA-GASSCF Convergence"].splitlines() if ln.strip()]
                gconv = g_rdm.create_group("kr_sa_gasscf")
                _put_h5_str_scalar(gconv, "status", clines[0])
                _put_h5_str_scalar(gconv, "detail", " ".join(clines[1:]) if len(clines) > 1 else clines[0])
            if "GAS Subspace Specification" in rel_map:
                glines = [ln.strip() for ln in rel_map["GAS Subspace Specification"].splitlines() if ln.strip()]
                hdr = np.asarray([int(x) for x in glines[0].split()], dtype=np.int32)
                tbl = np.asarray([[int(x) for x in ln.split()] for ln in glines[1:]], dtype=np.int32)
                ggas = g_rdm.create_group("gas_subspace")
                ggas.create_dataset("header", data=hdr)
                ggas.create_dataset("table", data=tbl)
            for ptag, dname in (
                ("CCSDG Density Provenance", "ccsdg_density_provenance"),
                ("CCSDG Density Basis Order", "ccsdg_density_basis_order"),
                ("KRMC Natural Spinor Density Provenance", "krmc_natural_provenance"),
                ("KRCI GASCIP Density Provenance", "krci_gascip_provenance"),
                ("MP2 Unrelaxed Density Provenance", "mp2_unrelaxed_provenance"),
                ("X2C Picture Change Density", "x2c_picture_change_density"),
            ):
                if ptag in rel_map:
                    _put_h5_str_array(
                        g_rdm, dname, [ln.strip() for ln in rel_map[ptag].splitlines() if ln.strip()]
                    )
            if "Kramers State Specific Spinor 1-RDMs" in rel_map:
                kblks = re.findall(r"<KRDM Block>\s*(.*?)\s*</KRDM Block>", rel_map["Kramers State Specific Spinor 1-RDMs"], re.DOTALL)
                gk1 = g_rdm.create_group("kramers_1rdm")
                gk1.create_dataset("block_count", data=np.int32(len(kblks)))
                k_st, k_kind, k_dim, k_re, k_im = [], [], [], [], []
                for blk in kblks:
                    hdr = [ln for ln in blk.splitlines() if ln.strip()][0].split()
                    n_sp_r = int(hdr[2])
                    k_st.append(int(hdr[0]) - 1)
                    k_kind.append(hdr[1])
                    k_dim.append(n_sp_r)
                    sub = dict(_extract_top_tags(blk))
                    k_re.append(np.fromstring(sub["Real Part"], sep=" ", dtype=np.float64).reshape(n_sp_r, n_sp_r))
                    k_im.append(np.fromstring(sub["Imag Part"], sep=" ", dtype=np.float64).reshape(n_sp_r, n_sp_r))
                gk1.create_dataset("state_index", data=np.asarray(k_st, dtype=np.int32))
                _put_h5_str_array(gk1, "kind", k_kind, min_len=64)
                gk1.create_dataset("dimension", data=np.asarray(k_dim, dtype=np.int32))
                gk1.create_dataset("re", data=np.stack(k_re, axis=0))
                gk1.create_dataset("im", data=np.stack(k_im, axis=0))
            if "Kramers Transition Spinor 1-RDMs" in rel_map:
                tblks = re.findall(r"<KTDM Block>\s*(.*?)\s*</KTDM Block>", rel_map["Kramers Transition Spinor 1-RDMs"], re.DOTALL)
                gkt = g_rdm.create_group("kramers_transition_1rdm")
                gkt.create_dataset("block_count", data=np.int32(len(tblks)))
                t_bra, t_ket, t_re, t_im = [], [], [], []
                n_sp_t = 0
                for blk in tblks:
                    hdr = [ln for ln in blk.splitlines() if ln.strip()][0].split()
                    n_sp_t = int(hdr[2])
                    t_bra.append(int(hdr[0]) - 1)
                    t_ket.append(int(hdr[1]) - 1)
                    sub = dict(_extract_top_tags(blk))
                    t_re.append(np.fromstring(sub["Real Part"], sep=" ", dtype=np.float64).reshape(n_sp_t, n_sp_t))
                    t_im.append(np.fromstring(sub["Imag Part"], sep=" ", dtype=np.float64).reshape(n_sp_t, n_sp_t))
                gkt.create_dataset("bra_state", data=np.asarray(t_bra, dtype=np.int32))
                gkt.create_dataset("ket_state", data=np.asarray(t_ket, dtype=np.int32))
                gkt.create_dataset("dimension", data=np.int32(n_sp_t))
                gkt.create_dataset("re", data=np.stack(t_re, axis=0))
                gkt.create_dataset("im", data=np.stack(t_im, axis=0))
            if "Kramers State Specific Active 2-RDMs" in rel_map:
                k2body = rel_map["Kramers State Specific Active 2-RDMs"]
                hdr_line = [ln.strip() for ln in k2body.splitlines() if ln.strip()][0]
                hdr_ints = np.asarray([int(x) for x in hdr_line.split()], dtype=np.int32)
                map_m = re.search(r"<Active Spinor Map>\s*(.*?)\s*</Active Spinor Map>", k2body, re.DOTALL)
                amap0 = (np.fromstring(map_m.group(1), sep=" ", dtype=np.int32) - 1).astype(np.int32)
                k2blks = re.findall(r"<K2RDM Block>\s*(.*?)\s*</K2RDM Block>", k2body, re.DOTALL)
                k2_st, k2_kind, k2_re, k2_im = [], [], [], []
                n_act_k2 = int(hdr_ints[1])
                n_act4_k2 = n_act_k2 ** 4
                for blk in k2blks:
                    bhdr = [ln for ln in blk.splitlines() if ln.strip()][0].split()
                    k2_st.append(int(bhdr[0]) - 1)
                    k2_kind.append(bhdr[1])
                    sub = dict(_extract_top_tags(blk))
                    k2_re.append(np.fromstring(sub["Real Part"], sep=" ", dtype=np.float64).reshape(n_act4_k2))
                    k2_im.append(np.fromstring(sub["Imag Part"], sep=" ", dtype=np.float64).reshape(n_act4_k2))
                gk2 = g_rdm.create_group("kramers_active_2rdm")
                gk2.create_dataset("n_roots", data=np.int32(int(hdr_ints[0])))
                gk2.create_dataset("n_active", data=np.int32(n_act_k2))
                gk2.create_dataset("n_spinors", data=np.int32(int(hdr_ints[2])))
                gk2.create_dataset("active_spinor_map", data=amap0)
                gk2.create_dataset("block_count", data=np.int32(len(k2blks)))
                gk2.create_dataset("state_index", data=np.asarray(k2_st, dtype=np.int32))
                _put_h5_str_array(gk2, "kind", k2_kind, min_len=64)
                gk2.create_dataset("re", data=np.stack(k2_re, axis=0))
                gk2.create_dataset("im", data=np.stack(k2_im, axis=0))

        aim_catalog = _parse_aim_rdm_catalog_from_sections(rel_map, block_map)
        if aim_catalog is not None:
            _write_aim_rdm_catalog_hdf5(g_rdm, aim_catalog)

        # 6. /fields
        ext_ef = np.zeros(3, dtype=np.float64)
        ext_bf = np.zeros(3, dtype=np.float64)
        vec_pot = np.zeros(3, dtype=np.float64)
        if "External Electromagnetic Fields" in block_map:
            eb = np.fromstring(block_map["External Electromagnetic Fields"], sep=" ", dtype=np.float64).reshape(4, 3)
            ext_ef = eb[0]
            ext_bf = eb[2]
        g_fld.create_dataset("has_ext_field_frame", data=np.int32(0))
        g_fld.create_dataset("ext_efield_au", data=ext_ef)
        g_fld.create_dataset("ext_bfield_au", data=ext_bf)
        if "Field Gauge Origin" in block_map:
            g_fld.create_dataset(
                "gauge_origin_bohr",
                data=np.fromstring(block_map["Field Gauge Origin"], sep=" ", dtype=np.float64),
            )
        if "External Vector Potential" in block_map:
            vec_pot = np.fromstring(block_map["External Vector Potential"], sep=" ", dtype=np.float64)
            g_fld.create_dataset("vector_potential_au", data=vec_pot)
        giao = int(block_map["London GIAO Flag"].strip()) if "London GIAO Flag" in block_map else 0
        g_fld.create_dataset("london_giao", data=np.int32(giao))
        if "Frequency Dependent Electromagnetic Fields" in block_map:
            em_blocks = re.findall(
                r"<EM Mode>\s*(.*?)\s*</EM Mode>",
                block_map["Frequency Dependent Electromagnetic Fields"],
                re.DOTALL,
            )
            gem = g_fld.create_group("pulse_modes")
            nm = len(em_blocks)
            gem.create_dataset("mode_count", data=np.int32(nm))
            env = np.zeros(nm, dtype=np.int32)
            params = np.zeros((nm, 5), dtype=np.float64)
            e_re = np.zeros((nm, 3), dtype=np.float64)
            e_im = np.zeros((nm, 3), dtype=np.float64)
            b_re = np.zeros((nm, 3), dtype=np.float64)
            b_im = np.zeros((nm, 3), dtype=np.float64)
            a_re = np.zeros((nm, 3), dtype=np.float64)
            a_im = np.zeros((nm, 3), dtype=np.float64)
            for idx_m, blk in enumerate(em_blocks):
                mlines = [ln.strip() for ln in blk.splitlines() if ln.strip()]
                p0 = mlines[0].split()
                env[idx_m] = 0 if p0[0].upper() == "MONOCHROMATIC" and abs(float(p0[1])) <= 1e-14 else 1
                params[idx_m, :] = [float(x) for x in p0[1:6]]
                rows3 = [[float(x) for x in mlines[1 + r].split()[:6]] for r in range(3)]
                e_re[idx_m, :] = [rows3[r][0] for r in range(3)]
                e_im[idx_m, :] = [rows3[r][1] for r in range(3)]
                b_re[idx_m, :] = [rows3[r][2] for r in range(3)]
                b_im[idx_m, :] = [rows3[r][3] for r in range(3)]
                a_re[idx_m, :] = [rows3[r][4] for r in range(3)]
                a_im[idx_m, :] = [rows3[r][5] for r in range(3)]
            gem.create_dataset("envelope", data=env)
            gem.create_dataset("params", data=params)
            gem.create_dataset("e_re", data=e_re)
            gem.create_dataset("e_im", data=e_im)
            gem.create_dataset("b_re", data=b_re)
            gem.create_dataset("b_im", data=b_im)
            gem.create_dataset("a_re", data=a_re)
            gem.create_dataset("a_im", data=a_im)

        # 7. /multicomponent
        g_mc.create_dataset("n_species", data=np.int32(0))

        # 8. /integrals
        g_int.create_dataset("has_integrals", data=np.int32(1))
        _put_h5_str_scalar(g_int, "basis_space", "unrolled_primitives")
        g_int.create_dataset("n_basis", data=np.int32(n_prim_l))
        _put_h5_str_scalar(g_int, "eri_notation", "chemist_pq_rs")
        _put_h5_str_scalar(g_int, "provider", "DIRAC")
        g_int.create_dataset("core_energy_hartree", data=np.float64(vnn_val))
        g_i1e = g_int.create_group("one_electron")
        if n_prim_l > 0:
            g_i1e.create_dataset("overlap", data=smat_l_arr)
        g_irel = g_int.create_group("relativistic")
        if n_prim_l > 0:
            g_irel.create_dataset("overlap_large", data=smat_l_arr)
        if n_prim_s > 0:
            g_irel.create_dataset("overlap_small", data=smat_s_arr)

        # 9. /approx_density
        g_approx.create_dataset("present", data=np.int32(0))

        # 10. /aim
        _put_h5_str_scalar(g_qt, "status", "pending")
        g_qt.create_dataset("has_topology", data=np.int32(0))
        g_qt.create_dataset("has_basins", data=np.int32(0))
        g_qt.create_dataset("has_iqa", data=np.int32(0))

        # 11. /metadata
        _put_h5_str_scalar(g_meta, "producer", "DIRAC")
        _put_h5_str_scalar(g_meta, "format_version", "1.0.0")
        _put_h5_str_scalar(g_meta, "wfx_source_tag", source_tag)

        # 12. /trajectory (empty placeholder group)
        _ = g_traj

        # 13. /response
        if has_rel:
            if "Relativistic Density Invariants Summary" in rel_map:
                ginv = g_resp.create_group("density_invariants")
                for ln in rel_map["Relativistic Density Invariants Summary"].splitlines():
                    toks = ln.split()
                    if len(toks) == 2:
                        ginv.create_dataset(toks[0], data=np.float64(float(toks[1])))
            if "Relativistic Response Properties" in rel_map:
                for rsp_tag, rsp_body in _extract_top_tags(rel_map["Relativistic Response Properties"]):
                    if rsp_tag == "Magnetic Gauge Metadata":
                        gmg = g_resp.create_group("magnetic_gauge")
                        for ln in rsp_body.splitlines():
                            toks = ln.split()
                            if not toks:
                                continue
                            if toks[0] == "LONDON_GIAO":
                                gmg.create_dataset("LONDON_GIAO", data=np.int32(int(toks[1])))
                            elif toks[0] == "GAGORG":
                                gmg.create_dataset("GAGORG_SET", data=np.int32(int(toks[1])))
                                gmg.create_dataset("GAGORG", data=np.asarray([float(x) for x in toks[2:5]], dtype=np.float64))
                    elif rsp_tag == "Linear Response Frequencies":
                        flines = [ln.strip() for ln in rsp_body.splitlines() if ln.strip()]
                        f0 = flines[0].split()
                        nfr = int(f0[0])
                        gfr = g_resp.create_group("linear_response_frequencies")
                        gfr.create_dataset("frequency_count", data=np.int32(nfr))
                        gfr.create_dataset("imaginary_flag", data=np.int32(int(f0[1])))
                        gfr.create_dataset("damping", data=np.float64(float(f0[2])))
                        freqs = np.asarray([float(ln.split()[1]) for ln in flines[1 : 1 + nfr]], dtype=np.float64)
                        gfr.create_dataset("frequencies", data=freqs)
                    else:
                        sub_name = re.sub(r"[^A-Za-z0-9_]+", "_", rsp_tag.strip().lower()).strip("_")
                        _write_generic_block(g_resp, sub_name, rsp_body)

        # 14. /wfx_passthrough (store non-canonical text tags verbatim for lossless --to-wfx)
        if "State Interaction Matrix Elements" in block_map:
            _put_h5_str_scalar(g_pass, "state_interaction_matrix_elements", block_map["State Interaction Matrix Elements"])
        if has_rel and "Relativistic Response Properties" in rel_map:
            _put_h5_str_scalar(g_pass, "relativistic_response_properties_wfx", rel_map["Relativistic Response Properties"])

    if mol_id is None:
        os.replace(write_target, h5_p)


write_wfx_hdf5_mirror = write_aimh5_from_wfx


def export_aimh5_to_wfx(
    h5_path: Union[str, Path],
    wfx_path: Union[str, Path],
    mol_id: Optional[str] = None,
) -> None:
    """Reconstruct a AIM-WFX-3.0 / PGA-WFX-2.0 .wfx file from an AIM HDF5 (.aimh5 / .h5) container."""
    lines: List[str] = []
    w = lines.append

    def _emit_ints(tag: str, arr: Sequence[int]) -> None:
        w(f"<{tag}>")
        vals = [int(v) for v in arr]
        for i in range(0, len(vals), 5):
            w(" ".join(f"{v:10d}" for v in vals[i : i + 5]))
        w(f"</{tag}>")

    def _emit_lxyz(tag: str, lx: np.ndarray, ly: np.ndarray, lz: np.ndarray) -> None:
        w(f"<{tag}>")
        for a, b, c in zip(lx, ly, lz):
            w(f" {int(a)} {int(b)} {int(c)}")
        w(f"</{tag}>")

    def _emit_reals(tag: str, arr: np.ndarray) -> None:
        w(f"<{tag}>")
        w(fmt_floats_5(np.asarray(arr, dtype=np.float64).ravel()))
        w(f"</{tag}>")

    with h5py.File(h5_path, "r") as hf:
        root = _open_aimh5_mol_root_ro(hf, mol_id)
        idx_base = int(root.attrs.get("index_base", 0))
        shift = 1 if idx_base == 0 else 0

        geom = root["geometry"]
        sys_g = root["system"]
        bas = root["basis"]
        orb = root["orbitals"]
        rdm = root["rdm"]
        fld = root["fields"]
        resp = root["response"]
        pas = root["wfx_passthrough"]

        n_atoms = int(geom["n_atoms"][()])
        z_chg = np.asarray(geom["nuclear_charges"][:], dtype=np.float64)
        atnum = np.asarray(geom["atomic_numbers"][:], dtype=np.float64) if "atomic_numbers" in geom else np.rint(z_chg)
        coords = np.asarray(geom["coordinates_bohr"][:], dtype=np.float64).reshape(n_atoms, 3)
        n_names = _decode_h5_str_array(geom["nuclear_names"][:]) if "nuclear_names" in geom else [f"A{i+1}" for i in range(n_atoms)]

        elu = bas["electronic_large/unrolled_primitives"]
        n_prim_l = int(elu["n_primitives"][()])
        ctr_l_1 = np.asarray(elu["center_index"][:], dtype=np.int64) + shift
        lx_l = np.asarray(elu["lx"][:], dtype=np.int64)
        ly_l = np.asarray(elu["ly"][:], dtype=np.int64)
        lz_l = np.asarray(elu["lz"][:], dtype=np.int64)
        exp_l = np.asarray(elu["exponents"][:], dtype=np.float64)
        ptyp_l = np.asarray([LMN_TO_WFX_TYPE.get((int(a), int(b), int(c)), 1) for a, b, c in zip(lx_l, ly_l, lz_l)], dtype=np.int64)

        mo_cnt = int(orb["mo_count"][()]) if "mo_count" in orb else 0
        has_rel = (("is_spinor" in sys_g and int(sys_g["is_spinor"][()]) != 0)
                   or int(sys_g["is_four_component"][()]) != 0
                   or "spinor_basis" in orb or "kramers_quaternion" in orb)

        w("<Title>")
        w(f" {_decode_h5_str(sys_g['title'][()])}")
        w("</Title>")
        w("<Keywords>")
        w(f" {_decode_h5_str(sys_g['keywords'][()]) if 'keywords' in sys_g else 'GTO'}")
        w("</Keywords>")
        w("<Number of Nuclei>")
        w(f" {n_atoms}")
        w("</Number of Nuclei>")
        w("<Number of Primitives>")
        w(f" {n_prim_l}")
        w("</Number of Primitives>")
        if mo_cnt > 0:
            w("<Number of Occupied Molecular Orbitals>")
            w(f" {mo_cnt}")
            w("</Number of Occupied Molecular Orbitals>")
        if "n_perturbations" in sys_g:
            w("<Number of Perturbations>")
            w(f" {int(sys_g['n_perturbations'][()])}")
            w("</Number of Perturbations>")
        w("<Net Charge>")
        w(f" {float(sys_g['net_charge'][()]):22.15E}")
        w("</Net Charge>")
        w("<Number of Electrons>")
        w(f" {int(round(float(sys_g['n_electrons'][()])))}")
        w("</Number of Electrons>")
        if "n_alpha_electrons" in sys_g:
            w("<Number of Alpha Electrons>")
            w(f" {int(sys_g['n_alpha_electrons'][()])}")
            w("</Number of Alpha Electrons>")
        if "n_beta_electrons" in sys_g:
            w("<Number of Beta Electrons>")
            w(f" {int(sys_g['n_beta_electrons'][()])}")
            w("</Number of Beta Electrons>")
        if "multiplicity" in sys_g:
            w("<Electronic Spin Multiplicity>")
            w(f" {int(sys_g['multiplicity'][()])}")
            w("</Electronic Spin Multiplicity>")
        w("<Model>")
        w(f" {_decode_h5_str(sys_g['model'][()]) if 'model' in sys_g else 'Unknown'}")
        w("</Model>")
        if "xc_functional" in sys_g:
            w("<AIM Exchange-Correlation Functional>")
            w(f" {_decode_h5_str(sys_g['xc_functional'][()])}")
            w("</AIM Exchange-Correlation Functional>")
        if "pair_density_unavailable" in sys_g and int(sys_g["pair_density_unavailable"][()]) != 0:
            w("<AIM Pair Density Unavailable>")
            w(" 1")
            w("</AIM Pair Density Unavailable>")
        w("<Nuclear Names>")
        for nm in n_names:
            w(f" {nm}")
        w("</Nuclear Names>")
        _emit_ints("Atomic Numbers", [int(round(v)) for v in atnum])
        _emit_reals("Nuclear Charges", z_chg)
        w("<Nuclear Cartesian Coordinates>")
        for row in coords:
            w(f" {row[0]:22.15E} {row[1]:22.15E} {row[2]:22.15E}")
        w("</Nuclear Cartesian Coordinates>")

        _emit_ints("Primitive Centers", ctr_l_1)
        _emit_ints("Primitive Types", ptyp_l)
        _emit_reals("Primitive Exponents", exp_l)

        if mo_cnt > 0:
            _emit_reals("Molecular Orbital Occupation Numbers", orb["occupations"][:])
            if "energies_hartree" in orb:
                _emit_reals("Molecular Orbital Energies", orb["energies_hartree"][:])
            if "spin_types" in orb:
                w("<Molecular Orbital Spin Types>")
                for st in _decode_h5_str_array(orb["spin_types"][:]):
                    w(f" {st}")
                w("</Molecular Orbital Spin Types>")
            c_no = np.asarray(orb["prim_coeffs_re"][:], dtype=np.float64).reshape(mo_cnt, n_prim_l)
            w("<Molecular Orbital Primitive Coefficients>")
            for im in range(mo_cnt):
                w("<MO Number>")
                w(f" {im + 1}")
                w("</MO Number>")
                w(fmt_floats_5(c_no[im]))
            w("</Molecular Orbital Primitive Coefficients>")

        if "energy_hartree" in sys_g:
            w("<Energy = T + Vne + Vee + Vnn>")
            w(f" {float(sys_g['energy_hartree'][()]):22.15E}")
            w("</Energy = T + Vne + Vee + Vnn>")
        if "virial_ratio" in sys_g:
            w("<Virial Ratio (-V/T)>")
            w(f" {float(sys_g['virial_ratio'][()]):22.15E}")
            w("</Virial Ratio (-V/T)>")

        pga_v = _decode_h5_str(sys_g["pga_extended_wfx_version"][()]) if "pga_extended_wfx_version" in sys_g else ("PGA-WFX-2.0  DIRAC" if has_rel else "")
        aim_v = _decode_h5_str(sys_g["aim_extended_wfx_version"][()]) if "aim_extended_wfx_version" in sys_g else "AIM-WFX-3.0  DIRAC"
        if pga_v:
            w("<PGA Extended WFX Version>")
            w(f" {pga_v}")
            w("</PGA Extended WFX Version>")
        elif aim_v:
            w("<AIM Extended WFX Version>")
            w(f" {aim_v}")
            w("</AIM Extended WFX Version>")
        _emit_lxyz("Primitive Exponents Lx Ly Lz", lx_l, ly_l, lz_l)

        if "extended_mo_count" in orb and "extended_prim_coeffs_re" in orb:
            n_ext = int(orb["extended_mo_count"][()])
            c_ext = np.asarray(orb["extended_prim_coeffs_re"][:], dtype=np.float64).reshape(n_ext, n_prim_l)
            w("<Extended MO Count>")
            w(f" {n_ext}")
            w("</Extended MO Count>")
            w("<Extended MO Primitive Coefficients>")
            for im in range(n_ext):
                w("<MO Number>")
                w(f" {im + 1}")
                w("</MO Number>")
                w(fmt_floats_5(c_ext[im]))
            w("</Extended MO Primitive Coefficients>")

        if "ext_efield_au" in fld and "ext_bfield_au" in fld:
            ef = np.asarray(fld["ext_efield_au"][:], dtype=np.float64)
            bf = np.asarray(fld["ext_bfield_au"][:], dtype=np.float64)
            w("<External Electromagnetic Fields>")
            w(f" {ef[0]:22.15E} {ef[1]:22.15E} {ef[2]:22.15E}")
            w(" 0.000000000000000E+00 0.000000000000000E+00 0.000000000000000E+00")
            w(f" {bf[0]:22.15E} {bf[1]:22.15E} {bf[2]:22.15E}")
            w(" 0.000000000000000E+00 0.000000000000000E+00 0.000000000000000E+00")
            w("</External Electromagnetic Fields>")
        if "gauge_origin_bohr" in fld:
            _emit_reals("Field Gauge Origin", fld["gauge_origin_bohr"][:])
        if "vector_potential_au" in fld:
            _emit_reals("External Vector Potential", fld["vector_potential_au"][:])
        if "london_giao" in fld:
            w("<London GIAO Flag>")
            w(f" {int(fld['london_giao'][()])}")
            w("</London GIAO Flag>")

        if "state_ensemble" in rdm:
            gens = rdm["state_ensemble"]
            n_st = int(gens["state_count"][()])
            w("<State Ensemble Metadata>")
            w(f" {n_st}")
            sidx = np.asarray(gens["state_index"][:], dtype=np.int64) + shift
            smul = np.asarray(gens["multiplicity"][:], dtype=np.int64)
            sirr = np.asarray(gens["irrep"][:], dtype=np.int64)
            swt = np.asarray(gens["weight"][:], dtype=np.float64)
            sene = np.asarray(gens["energy_hartree"][:], dtype=np.float64)
            slbl = _decode_h5_str_array(gens["label"][:])
            for i in range(n_st):
                w(f" {int(sidx[i])} {int(smul[i])} {int(sirr[i])} {swt[i]:22.15E} {sene[i]:22.15E} {slbl[i]}")
            w("</State Ensemble Metadata>")

        if "state_specific_1rdm" in rdm:
            gss = rdm["state_specific_1rdm"]
            sidx = np.asarray(gss["state_index"][:], dtype=np.int64) + shift
            sknd = _decode_h5_str_array(gss["kind"][:])
            mats = np.asarray(gss["matrices"][:], dtype=np.float64)
            w("<State Specific 1-RDMs>")
            for i in range(len(sidx)):
                w("<RDM Block>")
                w(f" {int(sidx[i])}  {sknd[i]}")
                w(fmt_floats_5(mats[i].ravel()))
                w("</RDM Block>")
            w("</State Specific 1-RDMs>")

        if "state_interaction_matrix_elements" in pas:
            w("<State Interaction Matrix Elements>")
            w(_decode_h5_str(pas["state_interaction_matrix_elements"][()]))
            w("</State Interaction Matrix Elements>")

        if has_rel:
            w("<Relativistic 4c and X2C Spinor Blocks>")
            ham = _decode_h5_str(sys_g["relativistic_hamiltonian"][()]) if "relativistic_hamiltonian" in sys_g else "DIRAC-COULOMB"
            c_au = float(sys_g["c_au"][()]) if "c_au" in sys_g else 137.035999084
            w("<Relativistic Hamiltonian>")
            w(f" {ham} {c_au:22.15E}")
            w("</Relativistic Hamiltonian>")
            w("<Nuclear Charge Distribution>")
            w(f" {_decode_h5_str(geom['nuclear_charge_model'][()]) if 'nuclear_charge_model' in geom else 'POINT'}")
            w("</Nuclear Charge Distribution>")
            if "nuclear_gaussian_exponents" in geom:
                _emit_reals("Nuclear Gaussian Exponents", geom["nuclear_gaussian_exponents"][:])
            w("<Kramers Symmetry Mode>")
            w(f" {_decode_h5_str(sys_g['kramers_symmetry_mode'][()]) if 'kramers_symmetry_mode' in sys_g else 'KR'}")
            w("</Kramers Symmetry Mode>")

            n_prim_s = 0
            if "electronic_small/unrolled_primitives" in bas:
                esu = bas["electronic_small/unrolled_primitives"]
                n_prim_s = int(esu["n_primitives"][()])
            w("<Small Component Primitive Count>")
            w(f" {n_prim_s}")
            w("</Small Component Primitive Count>")
            if n_prim_s > 0:
                ctr_s_1 = np.asarray(esu["center_index"][:], dtype=np.int64) + shift
                lx_s = np.asarray(esu["lx"][:], dtype=np.int64)
                ly_s = np.asarray(esu["ly"][:], dtype=np.int64)
                lz_s = np.asarray(esu["lz"][:], dtype=np.int64)
                exp_s = np.asarray(esu["exponents"][:], dtype=np.float64)
                ptyp_s = np.asarray([LMN_TO_WFX_TYPE.get((int(a), int(b), int(c)), 1) for a, b, c in zip(lx_s, ly_s, lz_s)], dtype=np.int64)
                _emit_ints("Small Component Primitive Centers", ctr_s_1)
                _emit_ints("Small Component Primitive Types", ptyp_s)
                _emit_reals("Small Component Primitive Exponents", exp_s)
                _emit_lxyz("Small Component Primitive Exponents Lx Ly Lz", lx_s, ly_s, lz_s)

            n_sp = int(orb["n_spinors"][()]) if "n_spinors" in orb else 0
            n_kp = int(orb["n_kramers_pairs"][()]) if "n_kramers_pairs" in orb else (n_sp // 2)
            w("<Kramers Spinor Count>")
            w(f" {n_sp}")
            w("</Kramers Spinor Count>")
            w("<Kramers Pair Spinor Count>")
            w(f" {n_kp}")
            w("</Kramers Pair Spinor Count>")

            if "kramers_quaternion" in orb:
                gkq = orb["kramers_quaternion"]
                p_idx = np.asarray(gkq["pair_index"][:], dtype=np.int64) + shift
                p_ene = np.asarray(gkq["energies_hartree"][:], dtype=np.float64)
                p_occ = np.asarray(gkq["occupations"][:], dtype=np.float64)
                p_cls = np.asarray(gkq["shell_class"][:], dtype=np.int64) if "shell_class" in gkq else np.zeros(n_kp, dtype=np.int64)
                ql = np.asarray(gkq["large_q0123"][:], dtype=np.float64).reshape(n_kp, n_prim_l, 4)
                qs = np.asarray(gkq["small_q0123"][:], dtype=np.float64).reshape(n_kp, n_prim_s, 4) if (n_prim_s > 0 and "small_q0123" in gkq) else None
                w("<Kramers Spinor Quaternion Coefficients>")
                for p in range(n_kp):
                    w("<Kramers Pair>")
                    e_txt = "UNAVAILABLE" if math.isnan(p_ene[p]) else f"{p_ene[p]:22.15E}"
                    w(f" {int(p_idx[p])} {e_txt} {p_occ[p]:22.15E} {int(p_cls[p])}")
                    w("<Large Quaternion Q0 Q1 Q2 Q3>")
                    for row in ql[p]:
                        w(f" {row[0]:22.15E} {row[1]:22.15E} {row[2]:22.15E} {row[3]:22.15E}")
                    w("</Large Quaternion Q0 Q1 Q2 Q3>")
                    if qs is not None:
                        w("<Small Quaternion Q0 Q1 Q2 Q3>")
                        for row in qs[p]:
                            w(f" {row[0]:22.15E} {row[1]:22.15E} {row[2]:22.15E} {row[3]:22.15E}")
                        w("</Small Quaternion Q0 Q1 Q2 Q3>")
                    w("</Kramers Pair>")
                w("</Kramers Spinor Quaternion Coefficients>")

            if "spinor_basis" in orb:
                gsp = orb["spinor_basis"]
                s_pi = np.asarray(gsp["pair_index"][:], dtype=np.int64) + shift
                s_kp = np.asarray(gsp["kramers_partner"][:], dtype=np.int64)
                s_en = np.asarray(gsp["energies_hartree"][:], dtype=np.float64)
                s_oc = np.asarray(gsp["occupations"][:], dtype=np.float64)
                s_cl = np.asarray(gsp["shell_class"][:], dtype=np.int64)
                sl = np.asarray(gsp["large_alpha_beta_re_im"][:], dtype=np.float64).reshape(n_sp, n_prim_l, 4)
                ss = np.asarray(gsp["small_alpha_beta_re_im"][:], dtype=np.float64).reshape(n_sp, n_prim_s, 4) if (n_prim_s > 0 and "small_alpha_beta_re_im" in gsp) else None
                w("<Quaternion Kramers Spinor Basis>")
                for s in range(n_sp):
                    w("<Spinor Number>")
                    w(f" {s + 1}")
                    w("</Spinor Number>")
                    e_txt = "UNAVAILABLE" if math.isnan(s_en[s]) else f"{s_en[s]:22.15E}"
                    w(f" {int(s_pi[s])} {int(s_kp[s]):+d} {e_txt} {s_oc[s]:22.15E} {int(s_cl[s])}")
                    w("<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>")
                    for row in sl[s]:
                        w(f" {row[0]:22.15E} {row[1]:22.15E} {row[2]:22.15E} {row[3]:22.15E}")
                    w("</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>")
                    if ss is not None:
                        w("<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>")
                        for row in ss[s]:
                            w(f" {row[0]:22.15E} {row[1]:22.15E} {row[2]:22.15E} {row[3]:22.15E}")
                        w("</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>")
                w("</Quaternion Kramers Spinor Basis>")

            if "kramers_1rdm" in rdm:
                gk1 = rdm["kramers_1rdm"]
                kst = np.asarray(gk1["state_index"][:], dtype=np.int64) + shift
                kkd = _decode_h5_str_array(gk1["kind"][:])
                kdm = np.asarray(gk1["dimension"][:], dtype=np.int64)
                kre = np.asarray(gk1["re"][:], dtype=np.float64)
                kim = np.asarray(gk1["im"][:], dtype=np.float64)
                w("<Kramers State Specific Spinor 1-RDMs>")
                for b in range(len(kst)):
                    d = int(kdm[b])
                    w("<KRDM Block>")
                    w(f" {int(kst[b])}  {kkd[b]}  {d}")
                    _emit_reals("Real Part", kre[b].reshape(d, d))
                    _emit_reals("Imag Part", kim[b].reshape(d, d))
                    w("</KRDM Block>")
                w("</Kramers State Specific Spinor 1-RDMs>")

            if "kramers_transition_1rdm" in rdm:
                gkt = rdm["kramers_transition_1rdm"]
                t_bra = np.asarray(gkt["bra_state"][:], dtype=np.int64) + shift
                t_ket = np.asarray(gkt["ket_state"][:], dtype=np.int64) + shift
                d_t = int(gkt["dimension"][()])
                tre = np.asarray(gkt["re"][:], dtype=np.float64)
                tim = np.asarray(gkt["im"][:], dtype=np.float64)
                w("<Kramers Transition Spinor 1-RDMs>")
                for b in range(len(t_bra)):
                    w("<KTDM Block>")
                    w(f" {int(t_bra[b])}  {int(t_ket[b])}  {d_t}")
                    _emit_reals("Real Part", tre[b].reshape(d_t, d_t))
                    _emit_reals("Imag Part", tim[b].reshape(d_t, d_t))
                    w("</KTDM Block>")
                w("</Kramers Transition Spinor 1-RDMs>")

            if "kramers_active_2rdm" in rdm:
                gk2 = rdm["kramers_active_2rdm"]
                if "n_roots" in gk2:
                    n_rt2 = int(gk2["n_roots"][()])
                    n_act2 = int(gk2["n_active"][()])
                    n_sp2 = int(gk2["n_spinors"][()])
                else:
                    hdr2 = np.asarray(gk2["header"][:], dtype=np.int64)
                    n_rt2, n_act2, n_sp2 = int(hdr2[0]), int(hdr2[1]), int(hdr2[2])
                amap1 = np.asarray(gk2["active_spinor_map"][:], dtype=np.int64) + shift
                k2_st1 = np.asarray(gk2["state_index"][:], dtype=np.int64) + shift
                k2_kind = _decode_h5_str_array(gk2["kind"][:])
                k2_re = np.asarray(gk2["re"][:], dtype=np.float64)
                k2_im = np.asarray(gk2["im"][:], dtype=np.float64)
                w("<Kramers State Specific Active 2-RDMs>")
                w(f" {n_rt2}  {n_act2}  {n_sp2}")
                w("<Active Spinor Map>")
                w(" ".join(str(int(v)) for v in amap1))
                w("</Active Spinor Map>")
                for b in range(len(k2_st1)):
                    w("<K2RDM Block>")
                    w(f" {int(k2_st1[b])}  {k2_kind[b]}  {n_act2}")
                    _emit_reals("Real Part", k2_re[b].reshape(-1))
                    _emit_reals("Imag Part", k2_im[b].reshape(-1))
                    w("</K2RDM Block>")
                w("</Kramers State Specific Active 2-RDMs>")

            rdm_cat = _read_aim_rdm_catalog_from_hdf5(rdm)
            if rdm_cat is not None:
                _emit_aim_rdm_catalog_wfx_lines(rdm_cat, w, lambda arr: fmt_floats_5(arr))

            if "density_invariants" in resp:
                w("<Relativistic Density Invariants Summary>")
                for k, ds in resp["density_invariants"].items():
                    w(f" {k} {float(ds[()]):22.15E}")
                w("</Relativistic Density Invariants Summary>")

            w("<Relativistic Response Properties>")
            if "relativistic_response_properties_wfx" in pas:
                w(_decode_h5_str(pas["relativistic_response_properties_wfx"][()]))
            else:
                if "magnetic_gauge" in resp:
                    gmg = resp["magnetic_gauge"]
                    w("<Magnetic Gauge Metadata>")
                    if "LONDON_GIAO" in gmg:
                        w(f" LONDON_GIAO {int(gmg['LONDON_GIAO'][()])}")
                    if "GAGORG" in gmg:
                        gg = np.asarray(gmg["GAGORG"][:], dtype=np.float64)
                        gset = int(gmg["GAGORG_SET"][()]) if "GAGORG_SET" in gmg else 1
                        w(f" GAGORG {gset} {gg[0]:22.15E} {gg[1]:22.15E} {gg[2]:22.15E}")
                    w("</Magnetic Gauge Metadata>")
                if "linear_response_frequencies" in resp:
                    gfr = resp["linear_response_frequencies"]
                    nfr = int(gfr["frequency_count"][()])
                    imf = int(gfr["imaginary_flag"][()])
                    dmp = float(gfr["damping"][()])
                    frq = np.asarray(gfr["frequencies"][:], dtype=np.float64)
                    w("<Linear Response Frequencies>")
                    w(f" {nfr} {imf} {dmp:22.15E}")
                    for i, fv in enumerate(frq, start=1):
                        w(f" {i} {fv:22.15E}")
                    w("</Linear Response Frequencies>")
            w("</Relativistic Response Properties>")
            w("</Relativistic 4c and X2C Spinor Blocks>")
        else:
            rdm_cat = _read_aim_rdm_catalog_from_hdf5(rdm)
            if rdm_cat is not None:
                _emit_aim_rdm_catalog_wfx_lines(rdm_cat, w, lambda arr: fmt_floats_5(arr))

        if "neo_species_shell_archive" in bas:
            g_neo = bas["neo_species_shell_archive"]
            archive = {
                key: np.asarray(g_neo[key][:] if g_neo[key].shape else [g_neo[key][()]],
                                dtype=np.int32 if key not in ("species_mass_me", "species_charge",
                                                               "exponents", "contraction_coefficients") else np.float64)
                for key in ("n_species", "n_shell_records", "n_primitives", "species_center_index",
                            "species_mass_me", "species_charge", "species_index", "center_index",
                            "angular_momentum", "is_cartesian", "group_index",
                            "coefficients_are_normalized", "primitive_offsets", "exponents",
                            "contraction_coefficients")
            }
            if not has_rel:
                w("<AIM Extended WFX Version>")
                w(" AIM-WFX-3.0  DIRAC")
                w("</AIM Extended WFX Version>")
            _append_neo_basis_shell_archive(lines, archive)

        w("<End of WFX File>")

    out_p = Path(wfx_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text("\n".join(lines) + "\n", encoding="utf-8")


def verify_aimh5_against_wfx(
    wfx_path: Union[str, Path],
    h5_path: Union[str, Path],
    mol_id: Optional[str] = None,
    atol: float = 1e-13,
    rtol: float = 1e-13,
) -> None:
    """Assert canonical 14-group AIM HDF5 (aimh5 v1.0, libver V110) parity against a .wfx file."""
    text = Path(wfx_path).read_text(encoding="utf-8")
    top_blocks = _extract_top_tags(text)
    block_map = dict(top_blocks)
    neo_archive = (_parse_neo_basis_shell_archive(block_map["AIM NEO Species Basis Shell Archive"])
                   if "AIM NEO Species Basis Shell Archive" in block_map else None)
    parsed = parse_expanded_wfx_relativistic(str(wfx_path))

    with h5py.File(h5_path, "r") as hf:
        root = _open_aimh5_mol_root_ro(hf, mol_id)

        fmt = _decode_h5_str(root.attrs.get("format", ""))
        fmt_name = _decode_h5_str(root.attrs.get("format_name", ""))
        fmt_ver = _decode_h5_str(root.attrs.get("format_version", ""))
        lv_attr = _decode_h5_str(root.attrs.get("hdf5_libver", ""))
        idx_base = int(root.attrs.get("index_base", -1))
        if fmt != "aimh5":
            raise AssertionError(f"{h5_path}: expected format='aimh5', got {fmt!r}")
        if fmt_name != "AIM HDF5":
            raise AssertionError(f"{h5_path}: expected format_name='AIM HDF5', got {fmt_name!r}")
        if fmt_ver != "1.0.0":
            raise AssertionError(f"{h5_path}: expected format_version='1.0.0', got {fmt_ver!r}")
        if lv_attr != "v110":
            raise AssertionError(f"{h5_path}: expected hdf5_libver='v110', got {lv_attr!r}")
        if idx_base != 0:
            raise AssertionError(f"{h5_path}: expected index_base=0, got {idx_base!r}")

        missing_grps = set(AIMH5_CANONICAL_GROUPS) - set(root.keys())
        if missing_grps:
            raise AssertionError(f"{h5_path}: missing canonical AIM HDF5 groups: {sorted(missing_grps)}")

        geom = root["geometry"]
        sys_g = root["system"]
        bas = root["basis"]
        orb = root["orbitals"]
        rdm = root["rdm"]
        g_int = root["integrals"]

        if neo_archive is not None:
            if "neo_species_shell_archive" not in bas:
                raise AssertionError("AIM HDF5 is missing the NEO species shell archive")
            g_neo = bas["neo_species_shell_archive"]
            for key in ("n_species", "n_shell_records", "n_primitives"):
                if int(g_neo[key][()]) != int(neo_archive[key][0]):
                    raise AssertionError(f"basis/neo_species_shell_archive/{key} mismatch")
            for key in ("species_center_index", "species_index", "center_index", "angular_momentum",
                        "is_cartesian", "group_index", "coefficients_are_normalized", "primitive_offsets"):
                if not np.array_equal(g_neo[key][:], neo_archive[key]):
                    raise AssertionError(f"basis/neo_species_shell_archive/{key} mismatch")
            for key in ("species_mass_me", "species_charge", "exponents", "contraction_coefficients"):
                if not np.allclose(g_neo[key][:], neo_archive[key], atol=atol, rtol=rtol):
                    raise AssertionError(f"basis/neo_species_shell_archive/{key} mismatch")
        elif "neo_species_shell_archive" in bas:
            raise AssertionError("AIM HDF5 has an NEO shell archive absent from WFX")

        if int(geom["n_atoms"][()]) != int(parsed["n_nuc"]):
            raise AssertionError("geometry/n_atoms mismatch")
        if int(round(float(sys_g["n_electrons"][()]))) != int(parsed["n_elec"]):
            raise AssertionError("system/n_electrons mismatch")
        if not np.allclose(geom["coordinates_bohr"][:], parsed["nuc_coords"], atol=atol, rtol=rtol):
            raise AssertionError("geometry/coordinates_bohr mismatch")

        elu = bas["electronic_large/unrolled_primitives"]
        n_prim_l = int(elu["n_primitives"][()])
        if n_prim_l != int(parsed["n_prim_l"]):
            raise AssertionError("basis/electronic_large n_primitives mismatch")
        p_ctr_l_1 = np.fromstring(block_map["Primitive Centers"], sep=" ", dtype=np.int32)
        if not np.array_equal(np.asarray(elu["center_index"][:], dtype=np.int32), p_ctr_l_1 - 1):
            raise AssertionError("basis/electronic_large center_index (0-based) mismatch")
        p_type_l = np.fromstring(block_map["Primitive Types"], sep=" ", dtype=np.int32)
        exp_lmn_l = _decode_lxyz_for_prims(block_map.get("Primitive Exponents Lx Ly Lz"), p_type_l, n_prim_l)
        got_lmn_l = np.column_stack([elu["lx"][:], elu["ly"][:], elu["lz"][:]])
        if not np.array_equal(got_lmn_l, exp_lmn_l):
            raise AssertionError("basis/electronic_large lx/ly/lz mismatch")
        p_exp_l = np.fromstring(block_map["Primitive Exponents"], sep=" ", dtype=np.float64)
        if not np.allclose(elu["exponents"][:], p_exp_l, atol=atol, rtol=rtol):
            raise AssertionError("basis/electronic_large exponents mismatch")

        n_occ = int(orb["mo_count"][()])
        occ_no = np.fromstring(block_map["Molecular Orbital Occupation Numbers"], sep=" ", dtype=np.float64)
        if not np.allclose(orb["occupations"][:], occ_no, atol=atol, rtol=rtol):
            raise AssertionError("orbitals/occupations mismatch")
        mo_c = _parse_mo_coef_blocks(block_map["Molecular Orbital Primitive Coefficients"], n_occ, n_prim_l)
        if not np.allclose(orb["prim_coeffs_re"][:], mo_c, atol=atol, rtol=rtol):
            raise AssertionError("orbitals/prim_coeffs_re mismatch")

        if not np.isclose(float(sys_g["energy_hartree"][()]), float(block_map["Energy = T + Vne + Vee + Vnn"].strip()), atol=atol, rtol=rtol):
            raise AssertionError("system/energy_hartree mismatch")

        if _decode_h5_str(sys_g["relativistic_hamiltonian"][()]) != parsed["hamiltonian"]:
            raise AssertionError("system/relativistic_hamiltonian mismatch")
        if not np.isclose(float(sys_g["c_au"][()]), float(parsed["c_au"]), atol=atol, rtol=rtol):
            raise AssertionError("system/c_au mismatch")

        n_prim_s = int(bas["electronic_small/unrolled_primitives/n_primitives"][()]) if "electronic_small" in bas else 0
        if n_prim_s != int(parsed["n_prim_s"]):
            raise AssertionError("Small Component Primitive Count mismatch")

        gkq = orb["kramers_quaternion"]
        if not np.allclose(gkq["large_q0123"][:], parsed["q_l"], atol=atol, rtol=rtol):
            raise AssertionError("orbitals/kramers_quaternion/large_q0123 mismatch")
        if n_prim_s > 0:
            if not np.allclose(gkq["small_q0123"][:], parsed["q_s"], atol=atol, rtol=rtol):
                raise AssertionError("orbitals/kramers_quaternion/small_q0123 mismatch")
        if not np.allclose(gkq["occupations"][:], parsed["kp_occs"], atol=atol, rtol=rtol):
            raise AssertionError("orbitals/kramers_quaternion/occupations mismatch")

        if "spinor_basis" in orb and parsed.get("sp_basis_l") is not None:
            sl_h5 = orb["spinor_basis/large_alpha_beta_re_im"][:]
            sl_c = sl_h5[:, :, 0] + 1j * sl_h5[:, :, 1]
            sl_b = sl_h5[:, :, 2] + 1j * sl_h5[:, :, 3]
            if not np.allclose(np.stack([sl_c, sl_b], axis=-1), parsed["sp_basis_l"], atol=atol, rtol=rtol):
                raise AssertionError("orbitals/spinor_basis/large_alpha_beta_re_im mismatch")

        if "kramers_1rdm" in rdm and parsed.get("krdm_blocks"):
            gk1 = rdm["kramers_1rdm"]
            re_arr = gk1["re"][:]
            im_arr = gk1["im"][:]
            for idx_b, blk in enumerate(parsed["krdm_blocks"]):
                if not np.allclose(re_arr[idx_b] + 1j * im_arr[idx_b], blk["rdm"], atol=atol, rtol=rtol):
                    raise AssertionError(f"rdm/kramers_1rdm block {idx_b} mismatch between .wfx and .aimh5")

        if parsed.get("k2rdm_blocks") or "kramers_active_2rdm" in rdm:
            if not (parsed.get("k2rdm_blocks") and "kramers_active_2rdm" in rdm):
                raise AssertionError("rdm/kramers_active_2rdm presence mismatch between .wfx and .aimh5")
            gk2 = rdm["kramers_active_2rdm"]
            k2_re_arr = np.asarray(gk2["re"][:], dtype=np.float64)
            k2_im_arr = np.asarray(gk2["im"][:], dtype=np.float64)
            if not np.array_equal(
                np.asarray(gk2["active_spinor_map"][:], dtype=np.int64),
                np.asarray(parsed["k2rdm_map"], dtype=np.int64) - 1,
            ):
                raise AssertionError("rdm/kramers_active_2rdm active_spinor_map mismatch")
            for idx_b, blk in enumerate(parsed["k2rdm_blocks"]):
                n_a = blk["gamma"].shape[0]
                if "n_active" in gk2 and int(gk2["n_active"][()]) != n_a:
                    raise AssertionError("rdm/kramers_active_2rdm n_active mismatch")
                got_g = (k2_re_arr[idx_b] + 1j * k2_im_arr[idx_b]).reshape(blk["gamma"].shape)
                if not np.allclose(got_g, blk["gamma"], atol=atol, rtol=rtol):
                    raise AssertionError(f"rdm/kramers_active_2rdm block {idx_b} mismatch between .wfx and .aimh5")

        rel_map_v = (
            dict(_extract_top_tags(block_map["Relativistic 4c and X2C Spinor Blocks"]))
            if "Relativistic 4c and X2C Spinor Blocks" in block_map
            else {}
        )
        wfx_cat = _parse_aim_rdm_catalog_from_sections(rel_map_v, block_map)
        if wfx_cat is not None:
            if "schema_version" not in rdm or int(rdm["schema_version"][()]) != 1:
                raise AssertionError(f"{h5_path}: missing or invalid /rdm/schema_version")
            h5_cat = _read_aim_rdm_catalog_from_hdf5(rdm)
            if h5_cat is None:
                raise AssertionError(f"{h5_path}: missing /rdm/state_catalog for cataloged WFX")
            _assert_aim_rdm_catalog_matches(wfx_cat, h5_cat, atol, rtol)

        if int(g_int["has_integrals"][()]) == 1 and "one_electron/overlap" in g_int:
            s_ov = g_int["one_electron/overlap"][:]
            if s_ov.shape != (n_prim_l, n_prim_l) or not np.allclose(s_ov, s_ov.T, atol=atol, rtol=rtol):
                raise AssertionError("integrals/one_electron/overlap shape or symmetry mismatch")


verify_wfx_hdf5_mirror = verify_aimh5_against_wfx


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Convert DIRAC CHECKPOINT.h5 + DIRAC.OUT to PGA-WFX-2.0 Expanded .wfx and canonical AIM HDF5 (.aimh5 / .h5)"
    )
    parser.add_argument("--h5", required=False, default=None, help="Path to CHECKPOINT.h5 / <job>.h5")
    parser.add_argument("--wfx", required=False, default=None, help="Output (or with --to-wfx) Expanded .wfx path")
    parser.add_argument("--aimh5", "--wfx-h5", dest="aimh5", default=None, help="Canonical AIM HDF5 container path (<job>.aimh5 / .h5)")
    parser.add_argument("--molecule", default=None, help="Optional molecule ID (/molecules/<mol_id>) inside a multi-molecule AIM HDF5 file")
    parser.add_argument("--to-aimh5", "--mirror-wfx", dest="to_aimh5", default=None, help="Convert an existing .wfx file directly to --aimh5")
    parser.add_argument("--to-wfx", dest="to_wfx", default=None, help="Export an existing AIM HDF5 file (or --molecule) to --wfx")
    parser.add_argument("--out", default=None, help="Optional DIRAC .out file for response/NMR/PV")
    parser.add_argument("--meta", default=None, help="Optional PGA_WFX_META.txt from scratch")
    parser.add_argument("--section", default="scf",
                        help="Wavefunction section in HDF5, krmc-natural, krci-gascip, mp2-unrelaxed, or ccsdg")
    parser.add_argument("--state-root", type=int, default=None,
                        help="Original KRCI GASCIP root number (required for --section krci-gascip)")
    parser.add_argument("--state-symmetry", type=int, default=None,
                        help="Original DIRAC symmetry index (required for --section krci-gascip)")
    parser.add_argument("--summary-json", default=None, help="Optional path to write JSON summary")
    parser.add_argument("--neo-shell-archive", action="store_true",
                        help="NEO states: also write the <AIM NEO Species Basis Shell Archive> block (aim cannot load a "
                             "file that carries it until its inner tag names no longer repeat standard ones)")
    parser.add_argument("--quiet", action="store_true", help="Suppress stdout summary")
    args = parser.parse_args()

    if args.to_aimh5:
        if not args.aimh5:
            parser.error("--to-aimh5 requires --aimh5")
        write_aimh5_from_wfx(args.to_aimh5, args.aimh5, mol_id=args.molecule)
        verify_aimh5_against_wfx(args.to_aimh5, args.aimh5, mol_id=args.molecule)
        if not args.quiet:
            tgt = f"{args.aimh5}#{args.molecule}" if args.molecule else args.aimh5
            print(f"  [AIM HDF5] Converted {args.to_aimh5} -> {tgt}")
        return 0

    if args.to_wfx:
        if not args.wfx:
            parser.error("--to-wfx requires --wfx")
        export_aimh5_to_wfx(args.to_wfx, args.wfx, mol_id=args.molecule)
        if not args.quiet:
            src = f"{args.to_wfx}#{args.molecule}" if args.molecule else args.to_wfx
            print(f"  [AIM HDF5] Exported {src} -> {args.wfx}")
        return 0

    if not args.h5 or not args.wfx:
        parser.error("--h5 and --wfx are required unless --to-aimh5 or --to-wfx is given")

    summary = convert_dirac_to_expanded_wfx(
        h5_path=args.h5,
        wfx_path=args.wfx,
        out_path=args.out,
        meta_path=args.meta,
        section=args.section,
        summary_json_path=args.summary_json,
        state_root=args.state_root,
        state_symmetry=args.state_symmetry,
        wfx_h5_path=args.aimh5,
        neo_shell_archive=args.neo_shell_archive,
    )
    if not args.quiet:
        print(
            f"  [PGA-WFX-2.0] Wrote {summary['wfx_path']} "
            f"({summary['hamiltonian']}, L/S prims={summary['n_prim_large']}/{summary['n_prim_small']}, "
            f"int(psi^+psi)={summary['integrated_psi_dag_psi']:.12f}, "
            f"|err_Ne|={summary['electron_count_error']:.2e})"
        )
        if summary.get("dropped_output_properties"):
            print(
                "  [PGA-WFX-2.0] KR-SA-GASSCF: not written (from a non-KRMC property pass, not the "
                "state-averaged density): " + ", ".join(summary["dropped_output_properties"])
            )
    sg_sum = summary.get("kr_sagasscf") or {}
    if sg_sum.get("converged") is False:
        # also with --quiet: an unconverged wave function must not pass unnoticed
        print(
            "  [PGA-WFX-2.0] WARNING: KR-SA-GASSCF NOT CONVERGED (" + str(sg_sum.get("convergence", "")) + "); "
            + str(summary["wfx_path"]) + " is labelled NOT CONVERGED",
            file=sys.stderr,
        )
    krci_sum = summary.get("krci_gascip_density") or {}
    if krci_sum.get("state_converged") is False:
        print(
            "  [PGA-WFX-2.0] WARNING: KRCI GASCIP state is NOT CONVERGED (symmetry "
            + str(krci_sum.get("state_symmetry")) + ", root " + str(krci_sum.get("state_root")) + "); "
            + str(summary["wfx_path"]) + " is labelled NOT CONVERGED",
            file=sys.stderr,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())

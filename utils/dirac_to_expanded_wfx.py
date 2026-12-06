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
from typing import Any, Dict, List, Optional, Tuple

import h5py
import numpy as np


# ---------------------------------------------------------------------------
# Standard WFX Primitive Type Table (1..35, S..G)
# ---------------------------------------------------------------------------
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

LMN_TO_WFX_TYPE: Dict[Tuple[int, int, int], int] = {
    lmn: idx for idx, lmn in WFX_TYPE_TO_LMN.items()
}

ATOMIC_SYMBOLS = {
    1: "H", 2: "He", 3: "Li", 4: "Be", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 10: "Ne",
    11: "Na", 12: "Mg", 13: "Al", 14: "Si", 15: "P", 16: "S", 17: "Cl", 18: "Ar",
    19: "K", 20: "Ca", 26: "Fe", 29: "Cu", 30: "Zn", 35: "Br", 36: "Kr", 47: "Ag",
    53: "I", 54: "Xe", 78: "Pt", 79: "Au", 80: "Hg", 82: "Pb", 83: "Bi", 86: "Rn", 92: "U",
}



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
            if key in ("HAMILTONIAN", "MODEL", "QTAIM_DENSITY") and len(parts) >= 2:
                meta[key] = parts[1]
            elif key in ("C_AU", "XTANG", "TOTERG", "POTNUC") and len(parts) >= 2:
                meta[key] = float(parts[1].replace("D", "E"))
            elif key in ("MC", "NZC1", "DOCART", "NOSMLV", "KRMCSCF_NATORB", "NOPEN", "NUCDEP") and len(parts) >= 2:
                meta[key] = int(parts[1])
            elif key in ("EFIELD", "BFIELD") and len(parts) >= 4:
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

    return info


def parse_inp_lines_for_ham_and_fields(inp_lines: List[str]) -> Tuple[str, str, List[float], List[float]]:
    """Fallback parser for /input/dirac_inp stored inside CHECKPOINT.h5."""
    ham = "4C-DC"
    model = "4C-DHF"
    efield = [0.0, 0.0, 0.0]
    bfield = [0.0, 0.0, 0.0]
    clean = [ln.strip() for ln in inp_lines if not ln.strip().startswith(("!", "#"))]
    joined = "\n".join(clean).upper()
    if ".LEVY-L" in joined or ".NONREL" in joined:
        ham = "LEVY-LEBLOND"
        model = "LEVY-LEBLOND-KRMCSCF" if ".KRMCSC" in joined else "LEVY-LEBLOND-RHF"
    elif ".X2C" in joined or ".BSS" in joined:
        ham = "SF-X2C" if ".SPINFR" in joined else "2C-X2C"
        model = "X2C-KRMCSCF" if ".KRMCSC" in joined else "X2C-SCF"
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
# Basis Unfolding (C1 Shells -> Unnormalized Cartesian Primitives 1..35)
# ---------------------------------------------------------------------------
def unfold_c1_basis_group(
    h5_group: h5py.Group, atom_coords_bohr: np.ndarray
) -> Dict[str, Any]:
    """
    Unfolds a C1 AO basis HDF5 group (/input/aobasis/1 or 3 for Large, 2 or 4 for Small)
    into unique unnormalized Cartesian primitives (1..35) and builds P (N_prim x N_ao).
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
        shell_atom_idx[ish] = best + 1

    prim_list: List[Tuple[int, int, int, int, int, float, np.ndarray]] = []
    prim_key_map: Dict[Tuple[int, int, int], int] = {}

    exp_off = 0
    coef_off = 0
    shell_records = []
    for ish in range(n_shells):
        np_i = int(n_prim_sh[ish])
        nc_i = int(n_cont_sh[ish])
        l_i = int(l_vals[ish])
        if l_i > 4:
            raise ValueError(f"Shell angular momentum l={l_i} exceeds WFX G-shell limit (types 1..35).")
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
                exp_key = int(round(math.log(max(alpha, 1e-30)) * 1e9))
                key = (atom_id, wtype, exp_key)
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
                    exp_key = int(round(math.log(max(alpha, 1e-30)) * 1e9))
                    pidx = prim_key_map[(atom_id, wtype, exp_key)]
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


def fmt_floats_5(vals: np.ndarray) -> str:
    lines = []
    flat = np.asarray(vals, dtype=np.float64).ravel()
    for i in range(0, len(flat), 5):
        chunk = flat[i : i + 5]
        lines.append(" " + " ".join(f"{float(v):22.15E}" for v in chunk))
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
def convert_dirac_to_expanded_wfx(
    h5_path: str,
    wfx_path: str,
    out_path: Optional[str] = None,
    meta_path: Optional[str] = None,
    section: str = "scf",
    summary_json_path: Optional[str] = None,
) -> Dict[str, Any]:
    meta = parse_pga_meta(meta_path)
    out_info = parse_dirac_output(out_path)

    with h5py.File(h5_path, "r") as f:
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

        maxopr = int(f["result/symmetry/maxopr"][0]) if "result/symmetry/maxopr" in f else 0
        has_c1_basis_l = "input/aobasis/3/n_ao" in f
        has_c1_basis_s = "input/aobasis/4/n_ao" in f
        grp_l_path = "input/aobasis/3" if (maxopr > 0 and has_c1_basis_l) else "input/aobasis/1"
        grp_s_path = "input/aobasis/4" if (maxopr > 0 and has_c1_basis_s) else "input/aobasis/2"

        # Determine exact nuclear coordinates in Bohr & nuclear charges/names
        if "ATOMS" in meta:
            atoms_meta = meta["ATOMS"]
            n_nuc = len(atoms_meta)
            nuc_charges = np.array([a["charge"] for a in atoms_meta], dtype=np.float64)
            nuc_coords = np.array([a["xyz_bohr"] for a in atoms_meta], dtype=np.float64)
            nuc_names = [a["name"] for a in atoms_meta]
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
            geom_bohr = np.asarray(f["input/molecule/geometry"][:], dtype=np.float64).reshape(n_nuc, 3) / xtang
            # Snap each atom to exact 16-digit Bohr shell center when within 1e-4 Bohr
            sh_centers = np.asarray(f[f"{grp_l_path}/center"][:], dtype=np.float64).reshape(-1, 3)
            for ia in range(n_nuc):
                dists = np.linalg.norm(sh_centers - geom_bohr[ia], axis=1)
                if len(dists) > 0 and float(np.min(dists)) < 1.0e-4:
                    geom_bohr[ia] = sh_centers[int(np.argmin(dists))]
            nuc_coords = geom_bohr

        # Select wave function group
        wf_root = f"result/wavefunctions/{section}"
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

        tot_energy = float(f[f"{wf_root}/energy"][0])
        if "krmcscf" in out_info["energies"] and "KRMCSCF" in model_str:
            tot_energy = out_info["energies"]["krmcscf"]

        # Unfold Large-component basis
        prim_l = unfold_c1_basis_group(f[grp_l_path], nuc_coords)
        nao_l = prim_l["n_ao"]

        # Check whether wave function is 4-component (with physical Small component) vs 2c/Levy-Leblond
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

        # Infer C1 AO count and quaternion rank (1, 2, or 4) from raw_orb length
        nao_s_h5 = int(f[f"{grp_s_path}/n_ao"][0]) if f"{grp_s_path}/n_ao" in f else 0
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
            "X2C" in ham_str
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
        if "result/krmcscf_sagasscf/active" in f:
            sg = f["result/krmcscf_sagasscf"]
            n_gas_sg = int(sg["n_gas"][0])
            n_sp_sg = int(sg["n_spinors"][0])
            n_rt_sg = int(sg["n_roots"][0])
            n_ktdm_sg = int(sg["n_ktdm"][0])
            n_si_sg = int(sg["n_si"][0])
            has_zvec_sg = bool(int(sg["has_zvec"][0]) == 1)
            sa_energy_sg = float(sg["sa_energy"][0])
            tot_energy = sa_energy_sg
            if "KRMCSCF" in model_str:
                model_str = model_str.replace("KRMCSCF", "KR-SA-GASSCF")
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

    # After KR-SA-GASSCF the DHF/HF/DFT pass of the property module describes the SCF wave function (the
    # driver leaves /result/wavefunctions/scf untouched; DIRAC prints a NOTE there): its dipole,
    # excitations, polarizabilities, shieldings and PV energy are not properties of the state-averaged
    # density of this file. Keep only a dipole from a KRMC property pass, whose density is the
    # state-averaged one (MCDENS), and leave the other output-parsed blocks out.
    dropped_out_props: List[str] = []
    if sagas_data is not None:
        dip_krmc = out_info.get("dipole_au_by_wf", {}).get("KRMC")
        if out_info.get("dipole_au") is not None and dip_krmc is None:
            dropped_out_props.append("dipole_au")
        for key_p in ("excitations", "polarizabilities", "nmr_shieldings"):
            if out_info.get(key_p):
                dropped_out_props.append(key_p)
        if out_info.get("epv_au") is not None:
            dropped_out_props.append("epv_au")
        out_info = dict(out_info, dipole_au=dip_krmc, excitations=[], polarizabilities=[],
                        nmr_shieldings=[], epv_au=None)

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
    else:
        dbar_sp = np.diag(np.repeat(0.5 * occ_elec, 2)).astype(np.complex128)
        d_ao_l = np.einsum("p,apq,bpq->ab", occ_elec, c_elec[:nao_l, :, :], c_elec[:nao_l, :, :], optimize=True)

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
    no_occ = np.maximum(0.0, no_evals[order])
    c_no_ao = x_orth @ no_vecs[:, order]
    f_cov = s_sym @ f_ao_l @ s_sym
    no_ene = np.einsum("am,ab,bm->m", c_no_ao, f_cov, c_no_ao, optimize=True)
    c_no_prim = p_l @ c_no_ao

    # Verify scalar NO orthonormality <phi_m | phi_n> = delta_mn
    no_gram = c_no_prim.T @ s_prim_l @ c_no_prim
    max_no_ortho_err = float(np.max(np.abs(no_gram - np.eye(n_mo_scalar)))) if n_mo_scalar > 0 else 0.0

    occ_no_mask = no_occ > 1.0e-12
    n_occ_no = int(np.sum(occ_no_mask))
    if n_occ_no == 0 and n_mo_scalar > 0:
        n_occ_no = 1
        occ_no_mask[0] = True
    occ_no_indices = np.where(occ_no_mask)[0]

    tot_z = float(np.sum(nuc_charges))
    n_elec_float = float(np.sum(occ_elec))
    n_elec_int = int(round(n_elec_float))
    net_charge = tot_z - n_elec_float
    nopen = int(meta.get("NOPEN", int(np.sum((occ_elec > 0.01) & (occ_elec < 1.99)))))
    mult_2s1 = max(1, nopen + 1)
    n_alpha = (n_elec_int + (mult_2s1 - 1)) // 2
    n_beta = n_elec_int - n_alpha
    npert = 3 if (max(abs(x) for x in efield) > 1e-14 or max(abs(x) for x in bfield) > 1e-14) else 0

    # Assemble WFX document
    out_lines: List[str] = []
    w = out_lines.append

    sa_not_conv = sagas_data is not None and sagas_data.get("converged") is False
    w("<Title>")
    w(f" DIRAC {model_str} ({ham_str}) PGA-WFX-2.0 Expanded Wavefunction" + (" NOT CONVERGED" if sa_not_conv else ""))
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

    w("<Nuclear Names>")
    for nm in nuc_names:
        w(f" {nm}")
    w("</Nuclear Names>")
    w("<Atomic Numbers>")
    for z in nuc_charges:
        w(f" {int(round(z))}")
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
    w(fmt_floats_5(prim_l["exponents"]))
    w("</Primitive Exponents>")

    w("<Molecular Orbital Occupation Numbers>")
    w(fmt_floats_5(no_occ[occ_no_indices]))
    w("</Molecular Orbital Occupation Numbers>")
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
    w(f" {0.0:22.15E} {0.0:22.15E} {0.0:22.15E} {0.0:22.15E} {0.0:22.15E} {0.0:22.15E}")
    w("</External Electromagnetic Fields>")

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
    else:
        n_states = 1 + len(exc_list)
        w("<State Ensemble Metadata>")
        w(f" {n_states}")
        w(f" 1  {mult_2s1}  1  {1.0:22.15E}  {tot_energy:22.15E}  {model_str}_GS")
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
    w("<Relativistic 4c and X2C Spinor Blocks>")
    w("<Relativistic Hamiltonian>")
    w(f" {ham_str}  {c_au:22.15E}")
    w("</Relativistic Hamiltonian>")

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
        w(fmt_floats_5(prim_s["exponents"]))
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
        w(f" {p + 1}  {eig_elec[p]:22.15E}  {occ_elec[p]:22.15E}  {int(shid_elec[p])}")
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
        else np.maximum(0, shid_elec)
    )
    w("<Quaternion Kramers Spinor Basis>")
    for s_idx in range(n_spinors):
        kp_0 = s_idx // 2
        kbar_sign = 1 if (s_idx % 2 == 0) else -1
        occ_sp = float(np.real(dbar_sp[s_idx, s_idx]))
        w("<Spinor Number>")
        w(f" {s_idx + 1}")
        w("</Spinor Number>")
        w(
            f" {kp_0 + 1}  {kbar_sign:+d}  {eig_elec[kp_0]:22.15E}  "
            f"{occ_sp:22.15E}  {int(kp_igas_arr[kp_0])}"
        )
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

    # <Kramers State Specific Spinor 1-RDMs> & <Kramers Transition Spinor 1-RDMs>
    if sagas_data is not None:
        w("<Kramers State Specific Spinor 1-RDMs>")
        for r_idx in range(sagas_data["n_roots"]):
            ku = sagas_data["krdm_unrel"][r_idx]
            w("<KRDM Block>")
            w(f" {r_idx + 1}  CI_UNRELAXED  {n_spinors}")
            w("<Real Part>")
            w(fmt_floats_5(np.real(ku).ravel(order="C")))
            w("</Real Part>")
            w("<Imag Part>")
            w(fmt_floats_5(np.imag(ku).ravel(order="C")))
            w("</Imag Part>")
            w("</KRDM Block>")
            if sagas_data["has_zvec"]:
                kr = sagas_data["krdm_rel"][r_idx]
                w("<KRDM Block>")
                w(f" {r_idx + 1}  ZVEC_RELAXED  {n_spinors}")
                w("<Real Part>")
                w(fmt_floats_5(np.real(kr).ravel(order="C")))
                w("</Real Part>")
                w("<Imag Part>")
                w(fmt_floats_5(np.imag(kr).ravel(order="C")))
                w("</Imag Part>")
                w("</KRDM Block>")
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

    nuc_field_shift = -float(np.dot(nuc_charges, nuc_coords @ np.asarray(efield)))
    summary = {
        "wfx_path": os.path.abspath(wfx_path),
        "hamiltonian": ham_str,
        "model": model_str,
        "c_au": c_au,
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
        "occupied_kramers_energies_au": [
            float(eig_elec[p]) for p in range(n_kp) if occ_elec[p] > 1e-8
        ],
        "first_virtual_kramers_energies_au": [
            float(eig_elec[p]) for p in range(n_kp) if occ_elec[p] <= 1e-8
        ][:6],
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
        kp_energies[p] = float(first_line[1])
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

    unrel_krdms = [b for b in wfx_data.get("krdm_blocks", []) if b["kind"] == "CI_UNRELAXED"]
    sp_l_bas = wfx_data.get("sp_basis_l")
    sp_s_bas = wfx_data.get("sp_basis_s")
    st_w = wfx_data.get("state_weights", np.zeros(0))

    if unrel_krdms and sp_l_bas is not None and len(st_w) == len(unrel_krdms):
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


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Convert DIRAC CHECKPOINT.h5 + DIRAC.OUT to PGA-WFX-2.0 Expanded .wfx"
    )
    parser.add_argument("--h5", required=True, help="Path to CHECKPOINT.h5 / <job>.h5")
    parser.add_argument("--wfx", required=True, help="Output Expanded .wfx path")
    parser.add_argument("--out", default=None, help="Optional DIRAC .out file for response/NMR/PV")
    parser.add_argument("--meta", default=None, help="Optional PGA_WFX_META.txt from scratch")
    parser.add_argument("--section", default="scf", help="Wavefunction section in HDF5 [default: scf]")
    parser.add_argument("--summary-json", default=None, help="Optional path to write JSON summary")
    parser.add_argument("--quiet", action="store_true", help="Suppress stdout summary")
    args = parser.parse_args()

    summary = convert_dirac_to_expanded_wfx(
        h5_path=args.h5,
        wfx_path=args.wfx,
        out_path=args.out,
        meta_path=args.meta,
        section=args.section,
        summary_json_path=args.summary_json,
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
    return 0


if __name__ == "__main__":
    sys.exit(main())

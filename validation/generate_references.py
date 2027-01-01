#!/usr/bin/env python3
"""Generate external reference JSON files for validation/matrix.toml using PySCF and Psi4.

Must be executed on Linux / WSL / GitHub Actions where PySCF (and optionally Psi4) are installed.
Never fabricates or hardcodes reference values; writes validation/reference/<id>.json and
validation/VERSIONS.txt directly from program outputs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import TYPE_CHECKING, Any

try:
    import tomllib  # Python 3.11+
except ImportError:  # pragma: no cover
    import tomli as tomllib  # type: ignore

if TYPE_CHECKING:
    import numpy as np
    from pyscf import gto

_THIS_DIR = Path(__file__).resolve().parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

from bse_to_pyscf import (  # noqa: E402
    load_bse_for_pyscf as _load_bse_for_pyscf_impl,
    pyscf_ecp_to_param_table,
)

np: Any = None
pyscf: Any = None
cc: Any = None
dft: Any = None
gto: Any = None
hessian: Any = None
mp: Any = None
scf: Any = None
berny_solver: Any = None
psi4: Any = None
HAS_PSI4 = False


_GRIMME_D2_C6_JNM6 = (
    0.14, 0.08, 1.61, 1.61, 3.13, 1.75, 1.23, 0.70, 0.75, 0.63,
    5.71, 5.71, 10.79, 9.23, 7.84, 5.57, 5.07, 4.61,
    10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80, 10.80,
    16.99, 17.10, 16.37, 12.64, 12.47, 12.01,
    24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67, 24.67,
    37.32, 38.71, 38.44, 31.74, 31.50, 29.99,
)
_GRIMME_D2_R0_SCALED_ANG = (
    1.001, 1.012, 0.825, 1.408, 1.485, 1.452, 1.397, 1.342, 1.287, 1.243,
    1.144, 1.364, 1.639, 1.716, 1.705, 1.683, 1.639, 1.595,
    1.485, 1.474, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562, 1.562,
    1.650, 1.727, 1.760, 1.771, 1.749, 1.727,
    1.628, 1.606, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639, 1.639,
    1.672, 1.804, 1.881, 1.892, 1.892, 1.881,
)
_SYMBOL_TO_Z = {
    "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Ne": 10,
    "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ar": 18,
    "K": 19, "Ca": 20, "Sc": 21, "Ti": 22, "V": 23, "Cr": 24, "Mn": 25, "Fe": 26,
    "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Ga": 31, "Ge": 32, "As": 33, "Se": 34,
    "Br": 35, "Kr": 36, "Rb": 37, "Sr": 38, "Y": 39, "Zr": 40, "Nb": 41, "Mo": 42,
    "Tc": 43, "Ru": 44, "Rh": 45, "Pd": 46, "Ag": 47, "Cd": 48, "In": 49, "Sn": 50,
    "Sb": 51, "Te": 52, "I": 53, "Xe": 54,
}


def compute_wb97xd_d2_chg_ha(atoms: list[Any]) -> float:
    """Independent pure-Python Chai & Head-Gordon (2008) wB97X-D dispersion energy (Eh).

    Uses Grimme (2006) Table 1 C6/R0 values and CODATA 2018 conversion constants
    (1 Eh = 2625499.6394798254 J/mol, a0 = 0.529177210903 A).
    """
    bohr_to_ang = 0.529177210903
    ang_to_bohr = 1.0 / bohr_to_ang
    c6_to_au = (1.0 / 2625499.6394798254) * ((10.0 / bohr_to_ang) ** 6)
    s6 = 1.0
    a_damp = 6.0
    energy = 0.0
    n = len(atoms)
    for i in range(n):
        sym_i = str(atoms[i][0])
        if sym_i.upper() in ("X", "GH"):
            continue
        zi = _SYMBOL_TO_Z[sym_i]
        xi, yi, zi_c = (float(atoms[i][k]) * ang_to_bohr for k in (1, 2, 3))
        c6_i = _GRIMME_D2_C6_JNM6[zi - 1] * c6_to_au
        r0_i = _GRIMME_D2_R0_SCALED_ANG[zi - 1] * ang_to_bohr
        for j in range(i + 1, n):
            sym_j = str(atoms[j][0])
            if sym_j.upper() in ("X", "GH"):
                continue
            zj = _SYMBOL_TO_Z[sym_j]
            xj, yj, zj_c = (float(atoms[j][k]) * ang_to_bohr for k in (1, 2, 3))
            dx = xj - xi
            dy = yj - yi
            dz = zj_c - zi_c
            r2 = dx * dx + dy * dy + dz * dz
            if r2 < 1.0e-24:
                continue
            r = math.sqrt(r2)
            r6 = r2 * r2 * r2
            c6_ij = math.sqrt(c6_i * (_GRIMME_D2_C6_JNM6[zj - 1] * c6_to_au))
            rr = r0_i + _GRIMME_D2_R0_SCALED_ANG[zj - 1] * ang_to_bohr
            x12 = (r / rr) ** 12
            f = x12 / (x12 + a_damp)
            energy -= s6 * c6_ij / r6 * f
    return energy


def _import_qc_deps() -> None:
    global np, pyscf, cc, dft, gto, hessian, mp, scf, berny_solver, psi4, HAS_PSI4
    import numpy as _np
    import pyscf as _pyscf
    from pyscf import cc as _cc, dft as _dft, gto as _gto, hessian as _hessian, mp as _mp, scf as _scf
    from pyscf.geomopt import berny_solver as _berny_solver

    np = _np
    pyscf = _pyscf
    cc = _cc
    dft = _dft
    gto = _gto
    hessian = _hessian
    mp = _mp
    scf = _scf
    berny_solver = _berny_solver

    try:
        import psi4 as _psi4  # type: ignore

        psi4 = _psi4
        HAS_PSI4 = True
    except ImportError:
        psi4 = None
        HAS_PSI4 = False

ROOT = Path(__file__).resolve().parent.parent
VALIDATION_DIR = ROOT / "validation"
REF_DIR = VALIDATION_DIR / "reference"
BSE_DIR = ROOT / "crates" / "basis-sets" / "data"
OPENQC_BIN = ROOT / "target" / "release" / ("openqc.exe" if os.name == "nt" else "openqc")
BOHR_TO_ANGSTROM = 0.529177210903
DEBYE_TO_AU = 1.0 / 2.541746473

BSE_BASIS_FILE = {
    "STO-3G": "sto-3g.json",
    "3-21G": "3-21g.json",
    "4-31G": "4-31g.json",
    "6-31G": "6-31g.json",
    "6-31G(d)": "6-31gd.json",
    "6-31G(d,p)": "6-31gdp.json",
    "6-31+G(d)": "6-31+gd.json",
    "6-31+G(d,p)": "6-31+gdp.json",
    "6-31++G(d,p)": "6-31++gdp.json",
    "6-311G": "6-311g.json",
    "6-311G(d)": "6-311gd.json",
    "6-311G(d,p)": "6-311gdp.json",
    "6-311+G(d,p)": "6-311+gdp.json",
    "6-311++G(d,p)": "6-311++gdp.json",
    "6-311G(2df,2pd)": "6-311g_2df_2pd.json",
    "cc-pVDZ": "cc-pvdz.json",
    "aug-cc-pVDZ": "aug-cc-pvdz.json",
    "cc-pVTZ": "cc-pvtz.json",
    "aug-cc-pVTZ": "aug-cc-pvtz.json",
    "def2-SVP": "def2-svp.json",
    "def2-SVPD": "def2-svpd.json",
    "def2-TZVP": "def2-tzvp.json",
    "def2-TZVPP": "def2-tzvpp.json",
    "def2-TZVPD": "def2-tzvpd.json",
    "LANL2DZ": "lanl2dz.json",
}

PYSCF_XC_MAP = {
    "SVWN5": "lda,vwn",
    "PBE": "pbe,pbe",
    "BLYP": "b88,lyp",
    "B3LYP": "b3lyp",
    "UB3LYP": "b3lyp",
    "PBE0": "pbe0",
    "TPSS": "tpss",
    "M06-2X": "m062x",
    "wB97X-D": "wb97xd",
    "SCAN": "mgga_x_scan,mgga_c_scan",
    "r2SCAN": "mgga_x_r2scan,mgga_c_r2scan",
    "CAM-B3LYP": "hyb_gga_xc_cam_b3lyp",
    "wB97X": "hyb_gga_xc_wb97x",
    "revPBE": "gga_x_pbe_r,gga_c_pbe",
    "M06-L": "mgga_x_m06_l,mgga_c_m06_l",
}


def load_bse_for_pyscf(basis_name: str, symbols: list[str]) -> tuple[dict, dict]:
    return _load_bse_for_pyscf_impl(basis_name, symbols, BSE_DIR, BSE_BASIS_FILE)


def build_pyscf_mol(
    mol_spec: dict,
    basis_name: str,
    convention: str,
    ecp_channels: tuple[int, ...] | None = None,
) -> gto.Mole:
    atoms = mol_spec["atoms"]
    symbols = [a[0] for a in atoms]
    basis_dict, ecp_dict = load_bse_for_pyscf(basis_name, symbols)
    if ecp_dict and ecp_channels is not None:
        ecp_dict = {
            sym: [nelec, [blk for blk in blocks if int(blk[0]) in ecp_channels]]
            for sym, (nelec, blocks) in ecp_dict.items()
        }
    atom_str = "; ".join(f"{s} {x:.15f} {y:.15f} {z:.15f}" for s, x, y, z in atoms)
    kwargs = dict(
        atom=atom_str,
        basis=basis_dict,
        charge=int(mol_spec["charge"]),
        spin=int(mol_spec["multiplicity"]) - 1,
        unit="Angstrom",
        cart=(convention == "cartesian"),
        verbose=0,
    )
    if ecp_dict:
        kwargs["ecp"] = ecp_dict
    return gto.M(**kwargs)


def run_psi4_energy(mol_spec: dict, basis_name: str, method: str, convention: str) -> float | None:
    if not HAS_PSI4 or method not in ("RHF", "UHF", "ROHF", "MP2", "UMP2", "CCSD", "CCSD(T)"):
        return None
    if basis_name not in ("STO-3G", "6-31G(d)", "6-31+G(d)", "def2-SVP"):
        return None
    psi4.core.clean()
    psi4.set_memory("512 MB")
    atoms = mol_spec["atoms"]
    geom_lines = [f"{int(mol_spec['charge'])} {int(mol_spec['multiplicity'])}"]
    for s, x, y, z in atoms:
        geom_lines.append(f"{s} {x:.15f} {y:.15f} {z:.15f}")
    geom_lines.append("symmetry c1")
    psi4.geometry("\n".join(geom_lines))
    ref_map = {"RHF": "rhf", "UHF": "uhf", "ROHF": "rohf", "MP2": "rhf", "UMP2": "uhf", "CCSD": "rhf", "CCSD(T)": "rhf"}
    psi4.set_options({
        "basis": basis_name.lower(),
        "reference": ref_map[method],
        "puream": convention == "spherical",
        "e_convergence": 1e-11,
        "d_convergence": 1e-10,
        "freeze_core": False,
        "scf_type": "pk",
        "mp2_type": "conv",
        "cc_type": "conv",
    })
    target = {"RHF": "scf", "UHF": "scf", "ROHF": "scf", "MP2": "mp2", "UMP2": "mp2", "CCSD": "ccsd", "CCSD(T)": "ccsd(t)"}[method]
    return float(psi4.energy(target))


def export_openqc_grid(
    mol_spec: dict, basis_name: str, method: str, grid_kw: str = "UltraFine"
) -> tuple[np.ndarray, np.ndarray] | None:
    if not OPENQC_BIN.exists():
        return None
    with tempfile.TemporaryDirectory() as td:
        gjf = Path(td) / "grid.gjf"
        grid_json = Path(td) / "grid.json"
        lines = [
            f"#P {method}/{basis_name} Int=Grid={grid_kw}",
            "",
            "grid_export",
            "",
            f"{mol_spec['charge']} {mol_spec['multiplicity']}",
        ]
        for s, x, y, z in mol_spec["atoms"]:
            lines.append(f"{s} {x:.12f} {y:.12f} {z:.12f}")
        lines.append("")
        gjf.write_text("\n".join(lines), encoding="utf-8")
        proc = subprocess.run(
            [str(OPENQC_BIN), "run", str(gjf), "--export-grid", str(grid_json)],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0 or not grid_json.exists():
            return None
        data = json.loads(grid_json.read_text(encoding="utf-8"))
        return np.array(data["coords_bohr"], dtype=float), np.array(data["weights"], dtype=float)


def export_openqc_xc_grid(
    mol_spec: dict, basis_name: str, method: str, grid_kw: str = "UltraFine"
) -> dict[str, Any] | None:
    if not OPENQC_BIN.exists():
        return None
    with tempfile.TemporaryDirectory() as td:
        gjf = Path(td) / "xc_grid.gjf"
        xc_json = Path(td) / "xc_grid.json"
        lines = [
            f"#P {method}/{basis_name} Int=Grid={grid_kw}",
            "",
            "xc_grid_export",
            "",
            f"{mol_spec['charge']} {mol_spec['multiplicity']}",
        ]
        for s, x, y, z in mol_spec["atoms"]:
            lines.append(f"{s} {x:.12f} {y:.12f} {z:.12f}")
        lines.append("")
        gjf.write_text("\n".join(lines), encoding="utf-8")
        proc = subprocess.run(
            [str(OPENQC_BIN), "run", str(gjf), "--export-xc-grid", str(xc_json)],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0 or not xc_json.exists():
            return None
        return json.loads(xc_json.read_text(encoding="utf-8"))


def evaluate_libxc_on_points(
    xc_code: str,
    ra: np.ndarray,
    rb: np.ndarray,
    gaa: np.ndarray,
    gab: np.ndarray,
    gbb: np.ndarray,
    ta: np.ndarray,
    tb: np.ndarray,
    is_meta: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]:
    from pyscf.dft import libxc as pyscf_libxc

    n = len(ra)
    xctype = pyscf_libxc.xc_type(xc_code)
    if xctype == "LDA":
        rho_in = (ra, rb)
        exc, vxc, _, _ = pyscf_libxc.eval_xc(xc_code, rho_in, spin=1, deriv=1)
        vrho = np.asarray(vxc[0], dtype=float)
        vsigma = np.zeros((n, 3), dtype=float)
        return np.asarray(exc, dtype=float), vrho, vsigma, None

    gx_a = np.sqrt(np.maximum(gaa, 0.0))
    gy_a = np.zeros(n)
    gz_a = np.zeros(n)
    gx_b = np.where(gx_a > 1e-18, gab / np.maximum(gx_a, 1e-18), 0.0)
    gy_b = np.sqrt(np.maximum(gbb - gx_b * gx_b, 0.0))
    gz_b = np.zeros(n)
    if xctype == "MGGA" or is_meta:
        lapl = np.zeros(n)
        rho_in = (
            np.vstack([ra, gx_a, gy_a, gz_a, lapl, ta]),
            np.vstack([rb, gx_b, gy_b, gz_b, lapl, tb]),
        )
    else:
        rho_in = (
            np.vstack([ra, gx_a, gy_a, gz_a]),
            np.vstack([rb, gx_b, gy_b, gz_b]),
        )
    exc, vxc, _, _ = pyscf_libxc.eval_xc(xc_code, rho_in, spin=1, deriv=1)
    vrho = np.asarray(vxc[0], dtype=float)
    vsigma = np.asarray(vxc[1], dtype=float)
    vtau = np.asarray(vxc[3], dtype=float) if (len(vxc) > 3 and vxc[3] is not None) else None
    return np.asarray(exc, dtype=float), vrho, vsigma, vtau


def generate_xc_point_tables(script_sha256: str, psi4_ver: str) -> None:
    rng = np.random.default_rng(20261214)
    n = 300
    # Span low densities (1e-12..1e-6) and valence/core densities (1e-6..1e2)
    ra = np.concatenate([
        10.0 ** rng.uniform(-12.0, -6.0, size=60),
        10.0 ** rng.uniform(-6.0, 2.0, size=240),
    ])
    rb = ra * rng.uniform(0.2, 1.5, size=n)
    sa_mag = 10.0 ** rng.uniform(-10.0, 2.0, size=n)
    sb_mag = 10.0 ** rng.uniform(-10.0, 2.0, size=n)
    gaa = sa_mag * sa_mag
    gbb = sb_mag * sb_mag
    cos_ab = rng.uniform(-0.95, 0.95, size=n)
    gab = cos_ab * sa_mag * sb_mag
    # Enforce tau strictly above the von Weizsacker bound |grad rho|^2 / (8 * rho)
    tau_vw_a = gaa / (8.0 * np.maximum(ra, 1e-18))
    tau_vw_b = gbb / (8.0 * np.maximum(rb, 1e-18))
    ta = tau_vw_a * rng.uniform(1.05, 5.0, size=n) + 10.0 ** rng.uniform(-8.0, 1.0, size=n)
    tb = tau_vw_b * rng.uniform(1.05, 5.0, size=n) + 10.0 ** rng.uniform(-8.0, 1.0, size=n)

    specs = [
        ("b3lyp", "b3lyp", False),
        ("tpss", "tpss", True),
        ("tpss_x", "mgga_x_tpss", True),
        ("tpss_c", "mgga_c_tpss", True),
        ("wb97xd", "wb97xd", False),
        ("lda_x", "lda_x", False),
        ("lda_c_pw", "lda_c_pw", False),
        ("lda_c_pw_mod", "lda_c_pw_mod", False),
    ]
    for fname, xc_code, is_meta in specs:
        exc_pp, vrho, vsigma, vtau = evaluate_libxc_on_points(
            xc_code, ra, rb, gaa, gab, gbb, ta, tb, is_meta
        )
        e_xc = (ra + rb) * exc_pp
        points = []
        for i in range(n):
            pt = {
                "ra": float(ra[i]),
                "rb": float(rb[i]),
                "gamma_aa": float(gaa[i]),
                "gamma_ab": float(gab[i]),
                "gamma_bb": float(gbb[i]),
                "tau_a": float(ta[i]),
                "tau_b": float(tb[i]),
                "exc_per_particle": float(exc_pp[i]),
                "e_xc": float(e_xc[i]),
                "v_rho_alpha": float(vrho[i, 0]),
                "v_rho_beta": float(vrho[i, 1]),
                "v_gamma_aa": float(vsigma[i, 0]),
                "v_gamma_ab": float(vsigma[i, 1]),
                "v_gamma_bb": float(vsigma[i, 2]),
                "v_tau_alpha": float(vtau[i, 0]) if vtau is not None else 0.0,
                "v_tau_beta": float(vtau[i, 1]) if vtau is not None else 0.0,
            }
            points.append(pt)
        payload = {
            "functional": fname,
            "xc_code": xc_code,
            "n_points": n,
            "seed": 20261214,
            "pyscf_version": pyscf.__version__,
            "psi4_version": psi4_ver,
            "host_os": platform.platform(),
            "script_sha256": script_sha256,
            "points": points,
        }
        (REF_DIR / f"xc_points_{fname}.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
        print(f"Generated XC point table: xc_points_{fname}.json ({n} points)")

    generate_wb97xd_1d_scans(script_sha256, psi4_ver)


def generate_wb97xd_1d_scans(script_sha256: str, psi4_ver: str) -> None:
    scans_spec: list[tuple[str, np.ndarray, np.ndarray]] = []
    rho_grid = np.logspace(-6.0, 3.0, 50)
    scans_spec.append(("gamma_0_rho_1e-6_1e3", rho_grid, np.zeros_like(rho_grid)))
    gamma_grid = np.logspace(-8.0, 4.0, 40)
    for rho_fixed in (1e-3, 1e-1, 1.0, 10.0):
        scans_spec.append(
            (f"rho_{rho_fixed:g}_gamma_1e-8_1e4", np.full_like(gamma_grid, rho_fixed), gamma_grid)
        )

    scans_out = []
    for label, rho_arr, gam_arr in scans_spec:
        ra = 0.5 * rho_arr
        rb = 0.5 * rho_arr
        gaa = 0.25 * gam_arr
        gab = 0.25 * gam_arr
        gbb = 0.25 * gam_arr
        zeros = np.zeros_like(ra)
        exc_pp, vrho, vsigma, _ = evaluate_libxc_on_points(
            "wb97xd", ra, rb, gaa, gab, gbb, zeros, zeros, False
        )
        e_xc = rho_arr * exc_pp
        pts = []
        for i in range(len(rho_arr)):
            pts.append({
                "ra": float(ra[i]),
                "rb": float(rb[i]),
                "gamma_aa": float(gaa[i]),
                "gamma_ab": float(gab[i]),
                "gamma_bb": float(gbb[i]),
                "exc_per_particle": float(exc_pp[i]),
                "e_xc": float(e_xc[i]),
                "v_rho_alpha": float(vrho[i, 0]),
                "v_rho_beta": float(vrho[i, 1]),
                "v_gamma_aa": float(vsigma[i, 0]),
                "v_gamma_ab": float(vsigma[i, 1]),
                "v_gamma_bb": float(vsigma[i, 2]),
            })
        scans_out.append({"label": label, "n_points": len(pts), "points": pts})

    payload = {
        "functional": "wb97xd",
        "xc_code": "wb97xd",
        "pyscf_version": pyscf.__version__,
        "psi4_version": psi4_ver,
        "host_os": platform.platform(),
        "script_sha256": script_sha256,
        "scans": scans_out,
    }
    (REF_DIR / "xc_scan_wb97xd.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Generated wB97X-D 1-D scans: xc_scan_wb97xd.json ({len(scans_out)} scans)")


def list_rows(matrix: dict[str, Any]) -> int:
    for idx, row in enumerate(matrix["row"], start=1):
        print(
            f"{idx:2d}. {row['id']} | {row['method']} | {row['basis']} ({row['convention']}) | "
            f"{row['molecule']} | {row['property']} | speed={row['speed']} | "
            f"grid={row['grid_kind']}/{row['grid_response']} | ref={row['reference_program']}"
        )
    print(f"Total rows: {len(matrix['row'])}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate validation reference JSON files.")
    parser.add_argument(
        "--list-rows",
        action="store_true",
        help="List all jobs from validation/matrix.toml without importing PySCF/Psi4/NumPy.",
    )
    parser.add_argument(
        "--only-missing",
        action="store_true",
        help="Skip XC point tables and any row whose reference JSON already exists.",
    )
    args = parser.parse_args(argv)

    matrix = tomllib.loads((VALIDATION_DIR / "matrix.toml").read_text(encoding="utf-8"))
    if args.list_rows:
        return list_rows(matrix)

    _import_qc_deps()
    REF_DIR.mkdir(parents=True, exist_ok=True)
    script_bytes = Path(__file__).read_bytes()
    script_sha256 = hashlib.sha256(script_bytes).hexdigest()

    molecules = tomllib.loads((VALIDATION_DIR / "molecules.toml").read_text(encoding="utf-8"))["molecules"]

    psi4_ver = getattr(psi4, "__version__", "not installed") if HAS_PSI4 else "not installed"
    from pyscf.dft import libxc as pyscf_libxc

    libxc_ver = getattr(pyscf_libxc, "__version__", "unknown")
    pyscf_build_info = getattr(pyscf, "__file__", "unknown")
    conda_proc = subprocess.run(["conda", "list", "--export"], capture_output=True, text=True)
    conda_export = conda_proc.stdout.strip() if conda_proc.returncode == 0 else "conda not available"
    runner_image_os = os.environ.get("ImageOS", "unknown")
    runner_image_version = os.environ.get("ImageVersion", "unknown")
    versions_txt = (
        f"pyscf={pyscf.__version__}\n"
        f"pyscf_path={pyscf_build_info}\n"
        f"libxc={libxc_ver}\n"
        f"numpy={np.__version__}\n"
        f"psi4={psi4_ver}\n"
        f"python={sys.version.split()[0]}\n"
        f"host_os={platform.platform()}\n"
        f"runner_image_os={runner_image_os}\n"
        f"runner_image_version={runner_image_version}\n"
        f"script_sha256={script_sha256}\n"
        f"\n# conda list --export\n{conda_export}\n"
    )
    (VALIDATION_DIR / "VERSIONS.txt").write_text(versions_txt, encoding="utf-8")

    if not args.only_missing:
        generate_xc_point_tables(script_sha256, psi4_ver)

    opt_h2o_cache: dict | None = None
    for row in matrix["row"]:
        rid = row["id"]
        if args.only_missing and (REF_DIR / f"{rid}.json").exists():
            continue
        mol_key = row["molecule"]
        if mol_key == "h2o_opt_pyscf":
            if opt_h2o_cache is None:
                pmol0 = build_pyscf_mol(molecules["h2o"], row["basis"], row["convention"])
                mf0 = scf.RHF(pmol0)
                mf0.verbose = 0
                mf0.conv_tol = 1e-12
                opt_mol = berny_solver.optimize(mf0)
                coords_ang = opt_mol.atom_coords(unit="Angstrom")
                opt_h2o_cache = {
                    "charge": 0,
                    "multiplicity": 1,
                    "atoms": [[opt_mol.atom_symbol(i), float(c[0]), float(c[1]), float(c[2])] for i, c in enumerate(coords_ang)],
                }
            mol_spec = opt_h2o_cache
        else:
            mol_spec = molecules[mol_key]

        ecp_channels_map = {
            "ecp_local": (-1,),
            "ecp_local_s": (-1, 0),
            "ecp_local_sp": (-1, 0, 1),
        }
        ecp_channels = ecp_channels_map.get(row["grid_kind"])
        pmol = build_pyscf_mol(
            mol_spec, row["basis"], row["convention"], ecp_channels=ecp_channels
        )
        method = row["method"]
        prop = row["property"]
        grid_kind = row["grid_kind"]
        mult = int(mol_spec["multiplicity"])

        is_dft = False
        custom_ref_prog = row.get("reference_program")
        if custom_ref_prog in (
            "PySCF-TD",
            "PySCF-CASSCF",
            "PySCF-geomeTRIC",
            "PySCF-Thermo",
            "Psi4-wB97XD",
        ):
            mf = None
        elif method == "RHF":
            mf = scf.RHF(pmol)
        elif method == "UHF":
            mf = scf.UHF(pmol)
        elif method == "ROHF":
            mf = scf.ROHF(pmol)
        elif method in ("MP2", "UMP2", "CCSD", "CCSD(T)"):
            mf = scf.UHF(pmol) if method == "UMP2" else scf.RHF(pmol)
        else:
            is_dft = True
            mf = dft.UKS(pmol) if (method.startswith("U") or mult > 1) else dft.RKS(pmol)
            mf.xc = PYSCF_XC_MAP[method]
            if grid_kind in ("same_grid", "coarse_same_grid"):
                grid_kw = "Coarse" if grid_kind == "coarse_same_grid" else "UltraFine"
                exported = export_openqc_grid(mol_spec, row["basis"], method, grid_kw=grid_kw)
                if exported is not None:
                    mf.grids.coords, mf.grids.weights = exported
                else:
                    mf.grids.atom_grid = (99, 590)
                    mf.grids.prune = None
            else:
                mf.grids.atom_grid = (99, 590)
                mf.grids.prune = None

        if prop in ("ecp_diag", "ecp_params"):
            ecp_parameters = []
            for ia in range(pmol.natm):
                sym = pmol.atom_symbol(ia)
                if sym not in pmol._ecp:
                    sym = pmol.atom_pure_symbol(ia)
                if sym not in pmol._ecp:
                    continue
                nelec_core, blocks = pmol._ecp[sym]
                ecp_parameters.append(pyscf_ecp_to_param_table(nelec_core, blocks, atom_index=ia))
            if prop == "ecp_params":
                pyscf_builtin_table = None
                builtin_diff: float | None = None
                builtin_note = "unavailable"
                try:
                    pmol_bi = gto.M(
                        atom="I 0 0 0",
                        basis="lanl2dz",
                        ecp="lanl2dz",
                        spin=1,
                        cart=True,
                        verbose=0,
                    )
                    if "I" in pmol_bi._ecp:
                        bi_nelec, bi_blocks = pmol_bi._ecp["I"]
                        pyscf_builtin_table = [pyscf_ecp_to_param_table(bi_nelec, bi_blocks, atom_index=0)]
                        bse_tbl = ecp_parameters[0]
                        bi_tbl = pyscf_builtin_table[0]
                        if (
                            bse_tbl["n_core_electrons"] == bi_tbl["n_core_electrons"]
                            and len(bse_tbl["channels"]) == len(bi_tbl["channels"])
                        ):
                            max_d = 0.0
                            shape_ok = True
                            for c_b, c_i in zip(bse_tbl["channels"], bi_tbl["channels"]):
                                if c_b["angular_momentum"] != c_i["angular_momentum"] or len(c_b["terms"]) != len(c_i["terms"]):
                                    shape_ok = False
                                    break
                                for t_b, t_i in zip(c_b["terms"], c_i["terms"]):
                                    if t_b["r_power"] != t_i["r_power"]:
                                        shape_ok = False
                                        break
                                    max_d = max(
                                        max_d,
                                        abs(t_b["exponent"] - t_i["exponent"]),
                                        abs(t_b["coefficient"] - t_i["coefficient"]),
                                    )
                            if shape_ok:
                                builtin_diff = max_d
                                builtin_note = f"matched_shape; max_abs_diff={max_d:.3e}"
                            else:
                                builtin_note = "channel/term shape mismatch vs BSE"
                        else:
                            builtin_note = "n_core_electrons/channel count mismatch vs BSE"
                except Exception as exc:
                    builtin_note = f"error: {exc}"
                payload = {
                    "id": rid,
                    "property": prop,
                    "reference_value": {"ecp_parameters": ecp_parameters},
                    "pyscf_builtin_table": pyscf_builtin_table,
                    "builtin_vs_bse_max_abs_diff": builtin_diff,
                    "builtin_vs_bse_note": builtin_note,
                    "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                    "psi4_version": psi4_ver,
                    "host_os": platform.platform(),
                    "script_sha256": script_sha256,
                }
                (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
                print(f"Generated ECP params reference: {rid} ({builtin_note})")
                continue
            s_mat = pmol.intor("int1e_ovlp")
            t_mat = pmol.intor("int1e_kin")
            v_ne_mat = pmol.intor("int1e_nuc")
            v_ecp_mat = pmol.intor("ECPscalar") if pmol.has_ecp() else np.zeros_like(s_mat)
            evals_s, evecs_s = np.linalg.eigh(s_mat)
            x_orth = evecs_s / np.sqrt(evals_s)
            h_no_ecp = t_mat + v_ne_mat
            h_with_ecp = h_no_ecp + v_ecp_mat
            eig_h0 = np.linalg.eigvalsh(x_orth.T @ h_no_ecp @ x_orth)
            eig_h1 = np.linalg.eigvalsh(x_orth.T @ h_with_ecp @ x_orth)
            am_labels = ["S", "P", "D", "F", "G"]
            basis_counts: dict[str, int] = {}
            ao_loc = pmol.ao_loc_nr()
            ao_by_l: dict[int, list[int]] = {}
            for sh in range(pmol.nbas):
                l_val = int(pmol.bas_angular(sh))
                lbl = am_labels[l_val] if l_val < len(am_labels) else f"L{l_val}"
                n_fn = (2 * l_val + 1) if not pmol.cart else (l_val + 1) * (l_val + 2) // 2
                basis_counts[lbl] = basis_counts.get(lbl, 0) + n_fn * int(pmol.bas_nctr(sh))
                ao_by_l.setdefault(l_val, []).extend(range(int(ao_loc[sh]), int(ao_loc[sh + 1])))
            v_ecp_per_l_eigenvalues: dict[str, list[float]] = {}
            for l_val, idxs in sorted(ao_by_l.items()):
                lbl = am_labels[l_val] if l_val < len(am_labels) else f"L{l_val}"
                s_sub = s_mat[np.ix_(idxs, idxs)]
                v_sub = v_ecp_mat[np.ix_(idxs, idxs)]
                ev_s, vec_s = np.linalg.eigh(s_sub)
                x_l = vec_s / np.sqrt(ev_s)
                eig_vl = np.linalg.eigvalsh(x_l.T @ v_sub @ x_l)
                v_ecp_per_l_eigenvalues[lbl] = [float(v) for v in eig_vl]
            core_removed = [float(pmol.atom_nelec_core(ia)) for ia in range(pmol.natm)]
            ref_val = {
                "n_electrons": int(pmol.nelectron),
                "core_charge_removed_per_atom": core_removed,
                "basis_counts_per_am": basis_counts,
                "s_eigenvalues": [float(v) for v in evals_s],
                "h_no_ecp_eigenvalues": [float(v) for v in eig_h0],
                "h_with_ecp_eigenvalues": [float(v) for v in eig_h1],
                "v_ecp_per_l_eigenvalues": v_ecp_per_l_eigenvalues,
                "ecp_parameters": ecp_parameters,
            }
            extra: dict[str, object] = {}
            extra["overlap_s"] = s_mat.tolist()
            extra["kinetic_t"] = t_mat.tolist()
            extra["nuclear_v_ne"] = v_ne_mat.tolist()
            extra["ecp_v_ecp"] = v_ecp_mat.tolist()
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": ref_val,
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "psi4_version": psi4_ver,
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
                **extra,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated ECP diag reference: {rid} (nelec={pmol.nelectron}, nbas={pmol.nao_nr()})")
            continue

        if prop in ("dispersion_ha", "dispersion_grad_max_ha_bohr") and row.get("reference_program") == "dftd4-python":
            from dftd4.interface import DampingParam, DispersionModel

            z_map = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "F": 9, "Cl": 17, "Na": 11}
            numbers = np.asarray([z_map[a[0]] for a in mol_spec["atoms"]], dtype=np.int32)
            positions_bohr = np.asarray([a[1:] for a in mol_spec["atoms"]], dtype=float) / BOHR_TO_ANGSTROM
            method_l = method.lower()
            use_atm = row["feature"] != "D4_2B"
            param = DampingParam(method=method_l, atm=use_atm)
            model = DispersionModel(numbers, positions_bohr, charge=float(mol_spec["charge"]))
            res = model.get_dispersion(param, grad=True)
            if prop == "dispersion_grad_max_ha_bohr":
                ref_val = res["gradient"].tolist()
            else:
                ref_val = float(res["energy"])
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": ref_val,
                "dispersion_gradient_ha_bohr": res["gradient"].tolist(),
                "dispersion_energy_ha": float(res["energy"]),
                "damping": row["feature"],
                "atm": use_atm,
                "charge": int(mol_spec["charge"]),
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "psi4_version": psi4_ver,
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated D4 reference: {rid} -> {prop}")
            continue

        if prop in ("dispersion_ha", "dispersion_grad_max_ha_bohr"):
            from dftd3.interface import (
                DispersionModel,
                RationalDampingParam,
                ZeroDampingParam,
            )

            z_map = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "F": 9, "Cl": 17, "Na": 11}
            numbers = np.asarray([z_map[a[0]] for a in mol_spec["atoms"]], dtype=np.int32)
            positions_bohr = np.asarray([a[1:] for a in mol_spec["atoms"]], dtype=float) / BOHR_TO_ANGSTROM
            method_l = method.lower()
            use_atm = row["feature"] == "D3BJ_ATM"
            if row["feature"] == "D3ZERO":
                param = ZeroDampingParam(method=method_l, atm=use_atm)
            else:
                param = RationalDampingParam(method=method_l, atm=use_atm)
            model = DispersionModel(numbers, positions_bohr)
            res = model.get_dispersion(param, grad=True)
            if prop == "dispersion_grad_max_ha_bohr":
                ref_val = res["gradient"].tolist()
            else:
                ref_val = float(res["energy"])
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": ref_val,
                "dispersion_gradient_ha_bohr": res["gradient"].tolist(),
                "dispersion_energy_ha": float(res["energy"]),
                "damping": row["feature"],
                "atm": use_atm,
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "psi4_version": psi4_ver,
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated D3 reference: {rid} -> {prop}")
            continue

        if row.get("reference_program") == "PySCF-TD":
            from pyscf import tdscf

            nstates = int(row.get("n_states", 5))
            if method.startswith("CIS"):
                mf = scf.RHF(pmol)
                mf.conv_tol = 1e-12
                mf.kernel()
                assert mf.converged, f"PySCF RHF failed for {rid}"
                td = tdscf.TDA(mf)
            else:
                xc_base = method.split()[0]
                is_tda = "TDA" in method
                mf = dft.RKS(pmol)
                mf.xc = PYSCF_XC_MAP[xc_base]
                mf.grids.atom_grid = (99, 590)
                mf.grids.prune = None
                mf.grids.becke_scheme = dft.gen_grid.original_becke
                mf.conv_tol = 1e-12
                mf.kernel()
                assert mf.converged, f"PySCF RKS failed for {rid}"
                td = tdscf.TDA(mf) if is_tda else tdscf.TDDFT(mf)
            td.nstates = nstates
            td.singlet = True
            e_exc, _ = td.kernel()
            osc = td.oscillator_strength(gauge="length")
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": [float(x) for x in e_exc[:nstates]],
                "oscillator_strengths": [float(x) for x in osc[:nstates]],
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "psi4_version": psi4_ver,
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated TD reference: {rid} (nstates={nstates})")
            continue

        if row.get("reference_program") == "PySCF-CASSCF":
            import re

            from pyscf import mcscf

            m_cas = re.match(r"CASSCF\((\d+)\s*,\s*(\d+)\)", method, re.IGNORECASE)
            nelecas = int(row["nelecas"]) if "nelecas" in row else (int(m_cas.group(1)) if m_cas else 4)
            ncas = int(row["ncas"]) if "ncas" in row else (int(m_cas.group(2)) if m_cas else 4)
            mf = scf.RHF(pmol)
            mf.conv_tol = 1e-12
            mf.kernel()
            assert mf.converged, f"PySCF RHF failed for {rid}"
            mc = mcscf.CASSCF(mf, ncas, nelecas)
            mc.conv_tol = 1e-10
            e_cas = float(mc.kernel()[0])
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": e_cas,
                "ncas": ncas,
                "nelecas": nelecas,
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "psi4_version": psi4_ver,
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated CASSCF({nelecas},{ncas}) reference: {rid} -> {e_cas:.10f}")
            continue

        if row.get("reference_program") == "PySCF-geomeTRIC":
            from pyscf.geomopt.geometric_solver import optimize

            is_tight = row.get("feature") == "Opt=Tight" or rid == "c2h6_hf_sto3g_opt_geom"
            mf = scf.RHF(pmol)
            mf.conv_tol = 1e-12
            if is_tight:
                # geomeTRIC GAU_TIGHT convergence set (atomic units):
                # energy=1e-6, grms=1e-5, gmax=1.5e-5, drms=4e-5, dmax=6e-5
                geom_params = {"convergence_set": "GAU_TIGHT"}
                conv_meta = {
                    "convergence_set": "GAU_TIGHT",
                    "convergence_criteria_au": {
                        "energy": 1.0e-6,
                        "grms": 1.0e-5,
                        "gmax": 1.5e-5,
                        "drms": 4.0e-5,
                        "dmax": 6.0e-5,
                    },
                }
            else:
                geom_params = {}
                conv_meta = {"convergence_set": "default"}
            mol_eq = optimize(mf, maxsteps=100, **geom_params)
            mf_eq = scf.RHF(mol_eq)
            mf_eq.conv_tol = 1e-12
            e_opt = float(mf_eq.kernel())
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": e_opt,
                "optimized_coords_ang": (mol_eq.atom_coords(unit="Angstrom")).tolist(),
                **conv_meta,
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "psi4_version": psi4_ver,
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated geomeTRIC opt reference ({conv_meta['convergence_set']}): {rid} -> {e_opt:.10f}")
            continue

        if row.get("reference_program") == "PySCF-Thermo":
            from pyscf.hessian import thermo

            if prop == "ts_imag_freq_cm1":
                with tempfile.TemporaryDirectory() as td:
                    gjf_p = Path(td) / "ts.gjf"
                    out_dir = Path(td) / "out"
                    out_dir.mkdir()
                    conv_kw = "5D 7F" if row["convention"] == "spherical" else "6D 10F"
                    lines = [
                        f"#P {method}/{row['basis']} Opt=TS {conv_kw}",
                        "",
                        rid,
                        "",
                        f"{mol_spec['charge']} {mol_spec['multiplicity']}",
                    ]
                    for sym, x, y, z in mol_spec["atoms"]:
                        lines.append(f"{sym} {x:.12f} {y:.12f} {z:.12f}")
                    lines.append("")
                    gjf_p.write_text("\n".join(lines) + "\n", encoding="utf-8")
                    proc = subprocess.run(
                        [
                            str(OPENQC_BIN),
                            "run",
                            str(gjf_p),
                            "--log",
                            str(out_dir / "ts.log"),
                            "--json",
                        ],
                        capture_output=True,
                        text=True,
                        check=True,
                    )
                    res_json = json.loads(proc.stdout)
                    final_atoms = res_json["final_molecule"]["atoms"]
                    ts_mol_spec = {
                        "charge": mol_spec["charge"],
                        "multiplicity": mol_spec["multiplicity"],
                        "atoms": [
                            [
                                a["element"]["symbol"],
                                float(a["position_bohr"][0]) * BOHR_TO_ANGSTROM,
                                float(a["position_bohr"][1]) * BOHR_TO_ANGSTROM,
                                float(a["position_bohr"][2]) * BOHR_TO_ANGSTROM,
                            ]
                            for a in final_atoms
                        ],
                    }
                pmol_eval = build_pyscf_mol(ts_mol_spec, row["basis"], row["convention"])
                mf = scf.RHF(pmol_eval)
                mf.conv_tol = 1e-12
                mf.kernel()
                h = mf.Hessian().kernel()
                freq_info = thermo.harmonic_analysis(mf.mol, h)
                freq_cm1 = [
                    float(np.real(x)) if np.isreal(x) else -float(abs(x))
                    for x in freq_info["freq_wavenumber"]
                ]
                imag_modes = [f for f in freq_cm1 if f < 0.0]
                payload = {
                    "id": rid,
                    "property": prop,
                    "reference_value": float(imag_modes[0]) if len(imag_modes) == 1 else None,
                    "n_imag": len(imag_modes),
                    "freq_wavenumber_cm1": freq_cm1,
                    "ts_geometry_source": "openqc_opt_ts",
                    "ts_coords_ang": [a[1:] for a in ts_mol_spec["atoms"]],
                    "pyscf_version": pyscf.__version__,
                    "pyscf_nao": int(pmol_eval.nao),
                    "psi4_version": psi4_ver,
                    "host_os": platform.platform(),
                    "script_sha256": script_sha256,
                }
                (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
                print(f"Generated TS reference: {rid} -> n_imag={len(imag_modes)}, imag={imag_modes}")
                continue

            mf = scf.RHF(pmol)
            mf.conv_tol = 1e-12
            mf.kernel()
            h = mf.Hessian().kernel()
            freq_info = thermo.harmonic_analysis(mf.mol, h)
            th = thermo.thermo(mf, freq_info["freq_au"], temperature=298.15, pressure=101325.0)
            freq_cm1 = [
                float(np.real(x)) if np.isreal(x) else -float(abs(x))
                for x in freq_info["freq_wavenumber"]
            ]
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": float(th["ZPE"][0]),
                "thermal_energy_ha": float(th["E_tot"][0]),
                "entropy_ha_per_k": float(th["S_tot"][0]),
                "freq_wavenumber_cm1": freq_cm1,
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "psi4_version": psi4_ver,
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated Thermo reference: {rid} -> ZPE={th['ZPE'][0]:.10f}")
            continue

        if row.get("reference_program") == "PySCF-Molden":
            from pyscf.tools import molden as pyscf_molden
            mf = scf.RHF(pmol)
            mf.conv_tol = 1e-12
            mf.kernel()
            with tempfile.TemporaryDirectory() as td:
                mp = Path(td) / f"{rid}.molden"
                pyscf_molden.from_scf(mf, str(mp))
                mol_ld, mo_e_ld, _mo_c_ld, _mo_occ_ld, _ir_ld, _sp_ld = pyscf_molden.load(str(mp))
                payload = {
                    "id": rid,
                    "property": prop,
                    "reference_value": [float(x) for x in mo_e_ld],
                    "pyscf_nao": int(mol_ld.nao),
                    "pyscf_version": pyscf.__version__,
                    "host_os": platform.platform(),
                    "script_sha256": script_sha256,
                }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated Molden reference: {rid} (nao={payload['pyscf_nao']})")
            continue

        if row.get("reference_program") == "Python-D2-CHG":
            # Independent pure-Python Chai & Head-Gordon (2008) D2-CHG evaluator using
            # Grimme (2006) Table 1 C6/R0 values (cross-checked zero-diff against Psi4 and
            # NWChem) and exact CODATA 2018 conversion constants.
            e_disp = compute_wb97xd_d2_chg_ha(mol_spec["atoms"])
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": e_disp,
                "reference_program": "Python-D2-CHG",
                "constants": "CODATA-2018 (1 Eh = 2625499.6394798254 J/mol, a0 = 0.529177210903 A)",
                "pyscf_version": "independent-python-d2chg",
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated independent Python D2-CHG reference: {rid} -> {e_disp:.15f}")
            continue

        if row.get("reference_program") == "Psi4-wB97XD":
            if not HAS_PSI4:
                print(f"SKIP {rid}: Psi4 not installed")
                continue
            def _run_psi4_wb97xd(n_rad: int, n_sph: int) -> tuple[float, float, dict]:
                psi4.core.clean()
                atom_lines = [f"{mol_spec['charge']} {mol_spec['multiplicity']}"]
                for sym, x, y, z in mol_spec["atoms"]:
                    atom_lines.append(f"{sym} {x:.12f} {y:.12f} {z:.12f}")
                atom_lines.append("symmetry c1")
                atom_lines.append("no_reorient")
                atom_lines.append("no_com")
                psi4.geometry("\n".join(atom_lines))
                ref_kind = "uks" if int(mol_spec["multiplicity"]) > 1 else "rks"
                opts = {
                    "basis": row["basis"],
                    "puream": row["convention"] == "spherical",
                    "reference": ref_kind,
                    "e_convergence": 1e-11,
                    "d_convergence": 1e-10,
                    "dft_radial_points": n_rad,
                    "dft_spherical_points": n_sph,
                    "dft_pruning_scheme": "none",
                }
                psi4.set_options(opts)
                e_t = float(psi4.energy("wb97x-d"))
                e_d = float(psi4.variable("DISPERSION CORRECTION ENERGY"))
                meta = {
                    "dft_radial_points": n_rad,
                    "dft_spherical_points": n_sph,
                    "dft_pruning_scheme": "none",
                    "dft_radial_scheme": str(psi4.core.get_global_option("DFT_RADIAL_SCHEME")),
                    "dft_spherical_scheme": str(psi4.core.get_global_option("DFT_SPHERICAL_SCHEME")),
                    "dft_nuclear_scheme": str(psi4.core.get_global_option("DFT_NUCLEAR_SCHEME")),
                }
                return e_t, e_d, meta

            if prop == "wb97xd_dispersion_ha":
                e_tot, e_disp, scheme_meta = _run_psi4_wb97xd(99, 590)
                payload = {
                    "id": rid,
                    "property": prop,
                    "reference_value": e_disp,
                    "psi4_total_energy_ha": e_tot,
                    "psi4_xc_only_energy_ha": e_tot - e_disp,
                    "psi4_grid": scheme_meta,
                    "psi4_version": psi4_ver,
                    "pyscf_version": pyscf.__version__,
                    "pyscf_nao": int(pmol.nao),
                    "host_os": platform.platform(),
                    "script_sha256": script_sha256,
                }
                (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
                print(f"Generated Psi4 wB97X-D dispersion reference: {rid} -> {e_disp:.12f}")
                continue

            # Three-grid convergence study with pruning off: (75,302), (99,590), (150,974)
            grid_study: dict[str, dict] = {}
            e_tot = 0.0
            e_disp = 0.0
            scheme_meta_99: dict = {}
            for n_rad, n_sph in [(75, 302), (99, 590), (150, 974)]:
                et, ed, sm = _run_psi4_wb97xd(n_rad, n_sph)
                grid_study[f"{n_rad}x{n_sph}"] = {
                    "total_energy_ha": et,
                    "dispersion_energy_ha": ed,
                    "xc_only_energy_ha": et - ed,
                    **sm,
                }
                if (n_rad, n_sph) == (99, 590):
                    e_tot, e_disp, scheme_meta_99 = et, ed, sm
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": e_tot,
                "psi4_dispersion_energy_ha": e_disp,
                "psi4_xc_only_energy_ha": e_tot - e_disp,
                "psi4_grid": scheme_meta_99,
                "grid_study": grid_study,
                "psi4_version": psi4_ver,
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated Psi4 wB97X-D total-energy reference (+3-grid study): {rid} -> {e_tot:.12f}")
            continue

        if row.get("reference_program") == "PySCF-DF":
            feat = row["feature"]
            is_dft = method not in ("RHF", "UHF", "ROHF", "MP2", "UMP2")
            aux_name = "def2-svp-rifit" if feat == "RI-MP2" else "def2-universal-jkfit"
            symbols = [a[0] for a in mol_spec["atoms"]]
            aux_dict, _ = _load_bse_for_pyscf_impl(
                aux_name,
                symbols,
                BSE_DIR / "auxiliary",
                {aux_name: f"{aux_name}.json"},
            )
            if feat == "RI-MP2":
                mf = scf.RHF(pmol)
                mf.conv_tol = 1e-12
                mf.conv_tol_grad = 1e-9
                mf.direct_scf_tol = 1e-14
                mf.kernel()
                assert mf.converged, f"PySCF RHF failed for DF-MP2 row {rid}"
                mp2_obj = mp.MP2(mf).density_fit(auxbasis=aux_dict)
                mp2_obj.kernel()
                ref_val = float(mf.e_tot + mp2_obj.e_corr)
                extra = {
                    "auxbasis": aux_name,
                    "df_mode": feat,
                    "hf_energy_ha": float(mf.e_tot),
                    "mp2_corr_energy_ha": float(mp2_obj.e_corr),
                }
            elif is_dft:
                mf = dft.RKS(pmol).density_fit(auxbasis=aux_dict)
                mf.xc = PYSCF_XC_MAP[method]
                if grid_kind in ("same_grid", "coarse_same_grid"):
                    grid_kw = "Coarse" if grid_kind == "coarse_same_grid" else "UltraFine"
                    exported = export_openqc_grid(mol_spec, row["basis"], method, grid_kw=grid_kw)
                    if exported is not None:
                        mf.grids.coords, mf.grids.weights = exported
                    else:
                        mf.grids.atom_grid = (99, 590)
                        mf.grids.prune = None
                        mf.grids.becke_scheme = dft.gen_grid.original_becke
                        mf.grids.build()
                else:
                    mf.grids.atom_grid = (99, 590)
                    mf.grids.prune = None
                    mf.grids.becke_scheme = dft.gen_grid.original_becke
                    mf.grids.build()
                mf.conv_tol = 1e-12
                mf.conv_tol_grad = 1e-9
                mf.direct_scf_tol = 1e-14
                ref_val = float(mf.kernel())
                assert mf.converged, f"PySCF DF-RKS failed for {rid}"
                extra = {
                    "auxbasis": aux_name,
                    "df_mode": feat,
                    "pyscf_grid": {"atom_grid": [99, 590], "prune": None, "becke_scheme": "original_becke"},
                }
            else:
                mf = scf.RHF(pmol).density_fit(auxbasis=aux_dict)
                mf.conv_tol = 1e-12
                mf.conv_tol_grad = 1e-9
                mf.direct_scf_tol = 1e-14
                ref_val = float(mf.kernel())
                assert mf.converged, f"PySCF DF-RHF failed for {rid}"
                extra = {"auxbasis": aux_name, "df_mode": feat}
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": ref_val,
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "psi4_version": psi4_ver,
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
                **extra,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated DF reference: {rid} -> {ref_val}")
            continue

        if row.get("reference_program") == "PySCF-PCM":
            from pyscf import solvent as pyscf_solvent

            solvent_name = "Chloroform" if rid.endswith("_chloroform") else "Water"
            eps = 4.7113 if solvent_name == "Chloroform" else 78.3553
            pcm_method_map = {"CPCM": "C-PCM", "IEFPCM": "IEF-PCM", "COSMO": "COSMO"}
            pcm_method = pcm_method_map[row["feature"]]
            # Query OpenQC's exact cavity radii so PySCF uses identical radii
            with tempfile.TemporaryDirectory() as td:
                gjf_p = Path(td) / "cav.gjf"
                out_p = Path(td) / "cav.json"
                conv_kw = "5D 7F" if row["convention"] == "spherical" else "6D 10F"
                lines = [
                    f"#P {method}/{row['basis']} SCRF=({row['feature']},Solvent={solvent_name}) {conv_kw}",
                    "",
                    rid,
                    "",
                    f"{mol_spec['charge']} {mol_spec['multiplicity']}",
                ]
                for sym, x, y, z in mol_spec["atoms"]:
                    lines.append(f"{sym} {x:.12f} {y:.12f} {z:.12f}")
                lines.append("")
                gjf_p.write_text("\n".join(lines) + "\n", encoding="utf-8")
                subprocess.run(
                    [str(OPENQC_BIN), "run", "--export-cavity", str(out_p), str(gjf_p)],
                    check=True,
                )
                cav = json.loads(out_p.read_text(encoding="utf-8"))
            radii_by_sym = {
                a["symbol"]: float(a["radius_bohr"]) * BOHR_TO_ANGSTROM for a in cav["atoms"]
            }
            # Gas-phase baseline energy
            mf_gas = dft.RKS(pmol) if is_dft else scf.RHF(pmol)
            if is_dft:
                mf_gas.xc = PYSCF_XC_MAP[method]
                mf_gas.grids.atom_grid = (99, 590)
                mf_gas.grids.prune = None
            mf_gas.chkfile = None
            mf_gas.conv_tol = float(row["scf_tol"])
            e_gas = float(mf_gas.kernel())
            # Convergence study over Lebedev orders matching OpenQC point counts (110, 194, 302, 590)
            # PySCF lebedev_order takes the angular degree, not the number of points.
            lebedev_degree_for_pts = {110: 17, 194: 23, 302: 29, 590: 41}
            orders = [110, 194, 302, 590]
            grid_study: dict[str, object] = {}
            e_finest = e_gas
            dip_finest = None
            base_radii = getattr(
                pyscf_solvent.pcm,
                "modified_Bondi",
                None,
            )
            if base_radii is None:
                from pyscf.data import radii as pyscf_radii

                base_radii = 1.2 * pyscf_radii.VDW
            for ng in orders:
                mf_s = (dft.RKS(pmol) if is_dft else scf.RHF(pmol)).PCM()
                if is_dft:
                    mf_s.xc = PYSCF_XC_MAP[method]
                    mf_s.grids.atom_grid = (99, 590)
                    mf_s.grids.prune = None
                mf_s.with_solvent.method = pcm_method
                mf_s.with_solvent.eps = eps
                mf_s.with_solvent.lebedev_order = lebedev_degree_for_pts[ng]
                # PySCF radii_table is in Bohr (matching OpenQC's radius_bohr directly)
                r_tab = np.array(base_radii, dtype=float, copy=True)
                for a in cav["atoms"]:
                    r_tab[int(a["atomic_number"])] = float(a["radius_bohr"])
                mf_s.with_solvent.radii_table = r_tab
                mf_s.chkfile = None
                mf_s.conv_tol = float(row["scf_tol"])
                e_solv = float(mf_s.kernel())
                dip_au = float(np.linalg.norm(mf_s.dip_moment(unit="Debye", verbose=0))) * DEBYE_TO_AU
                grid_study[str(ng)] = {
                    "total_energy_ha": e_solv,
                    "polarization_energy_ha": e_solv - e_gas,
                    "dipole_au": dip_au,
                }
                e_finest = e_solv
                dip_finest = dip_au
            payload = {
                "id": rid,
                "property": prop,
                "reference_value": e_finest,
                "gas_energy_ha": e_gas,
                "polarization_energy_ha": e_finest - e_gas,
                "dipole_au": dip_finest,
                "cavity": cav,
                "grid_study": grid_study,
                "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
                "psi4_version": psi4_ver,
                "host_os": platform.platform(),
                "script_sha256": script_sha256,
            }
            (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            print(f"Generated PCM reference: {rid} -> {e_finest} (E_pol={e_finest - e_gas:.8f})")
            continue

        mf.chkfile = None
        mf.conv_tol = float(row["scf_tol"])
        mf.conv_tol_grad = 1e-9
        e_scf = float(mf.kernel())

        extra: dict[str, object] = {}
        if is_dft and hasattr(mf, "scf_summary"):
            s = mf.scf_summary
            extra["scf_summary"] = {
                "e1": float(s.get("e1", 0.0)),
                "coul": float(s.get("coul", 0.0)),
                "exc": float(s.get("exc", 0.0)),
                "nuc": float(s.get("nuc", float(pmol.energy_nuc()))),
                "e_disp": float(s.get("disp", 0.0)),
            }
            if grid_kind == "coarse_same_grid":
                mf_def = dft.RKS(pmol)
                mf_def.xc = PYSCF_XC_MAP[method]
                mf_def.grids.atom_grid = (99, 590)
                mf_def.grids.prune = None
                mf_def.chkfile = None
                mf_def.conv_tol = float(row["scf_tol"])
                mf_def.conv_tol_grad = 1e-9
                extra["pyscf_default_grid_energy_ha"] = float(mf_def.kernel())
            if grid_kind in ("same_grid", "coarse_same_grid"):
                grid_kw = "Coarse" if grid_kind == "coarse_same_grid" else "UltraFine"
                xc_exp = export_openqc_xc_grid(mol_spec, row["basis"], method, grid_kw=grid_kw)
                if xc_exp is not None:
                    w = np.asarray(xc_exp["weights"], dtype=float)
                    ra_v = np.asarray(xc_exp["rho_a"], dtype=float)
                    rb_v = np.asarray(xc_exp["rho_b"], dtype=float)
                    gaa_v = np.asarray(xc_exp["gamma_aa"], dtype=float)
                    gab_v = np.asarray(xc_exp["gamma_ab"], dtype=float)
                    gbb_v = np.asarray(xc_exp["gamma_bb"], dtype=float)
                    ta_v = np.asarray(xc_exp["tau_a"], dtype=float)
                    tb_v = np.asarray(xc_exp["tau_b"], dtype=float)
                    is_meta = method in ("TPSS", "M06-2X")
                    exc_libxc, _, _, _ = evaluate_libxc_on_points(
                        PYSCF_XC_MAP[method], ra_v, rb_v, gaa_v, gab_v, gbb_v, ta_v, tb_v, is_meta
                    )
                    libxc_exc_tot = float(np.sum(w * (ra_v + rb_v) * exc_libxc))
                    openqc_exc_tot = float(xc_exp["xc_energy_ha"])
                    extra["real_density_xc_check"] = {
                        "n_points": int(xc_exp["n_points"]),
                        "openqc_xc_energy_ha": openqc_exc_tot,
                        "libxc_xc_energy_ha": libxc_exc_tot,
                        "abs_diff_ha": abs(openqc_exc_tot - libxc_exc_tot),
                        "openqc_nuclear_repulsion_ha": float(xc_exp["nuclear_repulsion_ha"]),
                        "openqc_total_energy_ha": float(xc_exp["total_energy_ha"]),
                    }

        if prop == "energy_ha":
            if method in ("MP2", "UMP2"):
                mp_res = mp.UMP2(mf) if method == "UMP2" else mp.MP2(mf)
                mp_res.kernel()
                ref_val: object = float(mp_res.e_tot)
            elif method == "CCSD":
                cc_res = cc.CCSD(mf)
                cc_res.conv_tol = 1e-10
                cc_res.kernel()
                ref_val = float(cc_res.e_tot)
            elif method == "CCSD(T)":
                cc_res = cc.CCSD(mf)
                cc_res.conv_tol = 1e-10
                cc_res.kernel()
                e_t = float(cc_res.ccsd_t())
                ref_val = float(cc_res.e_tot + e_t)
            else:
                ref_val = e_scf
            if row["feature"] in ("D3BJ", "D3ZERO", "D3BJ_ATM"):
                from dftd3.interface import (
                    DispersionModel,
                    RationalDampingParam,
                    ZeroDampingParam,
                )

                z_map = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "F": 9, "Cl": 17, "Na": 11}
                numbers = np.asarray([z_map[a[0]] for a in mol_spec["atoms"]], dtype=np.int32)
                positions_bohr = (
                    np.asarray([a[1:] for a in mol_spec["atoms"]], dtype=float) / BOHR_TO_ANGSTROM
                )
                use_atm = row["feature"] == "D3BJ_ATM"
                param = (
                    ZeroDampingParam(method=method.lower(), atm=use_atm)
                    if row["feature"] == "D3ZERO"
                    else RationalDampingParam(method=method.lower(), atm=use_atm)
                )
                d3_e = float(DispersionModel(numbers, positions_bohr).get_dispersion(param, grad=False)["energy"])
                extra["dft_energy_ha"] = float(ref_val)
                extra["dispersion_energy_ha"] = d3_e
                ref_val = float(ref_val) + d3_e
            psi4_e = run_psi4_energy(mol_spec, row["basis"], method, row["convention"])
            if psi4_e is not None:
                extra["psi4_energy_ha"] = psi4_e
                extra["pyscf_psi4_diff_ha"] = abs(float(ref_val) - psi4_e)
                assert abs(float(ref_val) - psi4_e) <= 1e-8, f"PySCF vs Psi4 mismatch on {rid}: {abs(float(ref_val) - psi4_e)}"
        elif prop == "gradient_max_ha_bohr":
            g_mod = mf.nuc_grad_method()
            if hasattr(g_mod, "grid_response"):
                g_mod.grid_response = row["grid_response"] == "matched"
            grad = g_mod.kernel()
            if row["feature"] in ("D3BJ", "D3ZERO", "D3BJ_ATM"):
                from dftd3.interface import (
                    DispersionModel,
                    RationalDampingParam,
                    ZeroDampingParam,
                )

                z_map = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "F": 9, "Cl": 17, "Na": 11}
                numbers = np.asarray([z_map[a[0]] for a in mol_spec["atoms"]], dtype=np.int32)
                positions_bohr = (
                    np.asarray([a[1:] for a in mol_spec["atoms"]], dtype=float) / BOHR_TO_ANGSTROM
                )
                use_atm = row["feature"] == "D3BJ_ATM"
                param = (
                    ZeroDampingParam(method=method.lower(), atm=use_atm)
                    if row["feature"] == "D3ZERO"
                    else RationalDampingParam(method=method.lower(), atm=use_atm)
                )
                d3_res = DispersionModel(numbers, positions_bohr).get_dispersion(param, grad=True)
                extra["dft_gradient_ha_bohr"] = grad.tolist()
                extra["dispersion_gradient_ha_bohr"] = d3_res["gradient"].tolist()
                grad = grad + d3_res["gradient"]
            ref_val = float(np.max(np.abs(grad)))
            extra["gradient_ha_bohr"] = grad.tolist()
        elif prop == "dipole_au":
            dip_debye = float(np.linalg.norm(mf.dip_moment(unit="Debye", verbose=0)))
            ref_val = dip_debye * DEBYE_TO_AU
        elif prop == "freq_cm1":
            from pyscf.hessian import thermo as pyscf_thermo

            hess = mf.Hessian().kernel()
            freq_info = pyscf_thermo.harmonic_analysis(pmol, hess)
            ref_val = [float(f) for f in freq_info["freq_wavenumber"]]
            extra["optimized_molecule"] = mol_spec
        elif prop == "nmr_iso_ppm":
            from pyscf.prop import nmr as pyscf_nmr
            from pyscf.prop.nmr import rhf as pyscf_nmr_rhf
            from pyscf.prop.nmr import rks as pyscf_nmr_rks

            is_dft = method in PYSCF_XC_MAP
            if is_dft:
                # Match OpenQC DFT GIAO validation settings: unpruned (99,590), original Becke weights.
                mf.grids.atom_grid = (99, 590)
                mf.grids.prune = None
                mf.grids.becke_scheme = dft.gen_grid.original_becke
                mf.grids.build()
                nmr_obj = pyscf_nmr_rks.NMR(mf)
            else:
                nmr_obj = pyscf_nmr.RHF(mf)
            nmr_obj.verbose = 0
            orig_cphf_solve = pyscf_nmr_rhf.cphf.solve
            orig_rks_cphf_solve = getattr(pyscf_nmr_rks, "cphf", None)
            orig_rks_solve = orig_rks_cphf_solve.solve if orig_rks_cphf_solve is not None else None

            def _cphf_solve_pad3(fvind, mo_energy, mo_occ, h1, s1=None, *args, **kwargs):
                nmo = int(mo_energy.shape[0])
                nocc = int(np.count_nonzero(mo_occ > 0))
                block_size = nmo * nocc

                def _fvind_pad3(mo1):
                    arr = np.asarray(mo1)
                    if arr.size % block_size != 0:
                        return fvind(mo1)
                    nvec = arr.size // block_size
                    if 0 < nvec < 3:
                        padded = np.zeros((3, block_size), dtype=arr.dtype)
                        padded[:nvec] = arr.reshape(nvec, block_size)
                        out = np.asarray(fvind(padded.reshape(3, nmo, nocc)))
                        return out.reshape(3, block_size)[:nvec].reshape(arr.shape)
                    return fvind(mo1)

                return orig_cphf_solve(_fvind_pad3, mo_energy, mo_occ, h1, s1, *args, **kwargs)

            # Work around pyscf/properties#7: get_vxc_giao passes a blksize that may not be
            # a multiple of numint.BLKSIZE, tripping `assert blksize % BLKSIZE == 0` in PySCF 2.15+.
            orig_block_loop = None
            pyscf_numint = None
            if is_dft:
                from pyscf.dft import numint as pyscf_numint

                blk_align = int(getattr(pyscf_numint, "BLKSIZE", getattr(dft.gen_grid, "BLKSIZE", 56)))
                orig_block_loop = pyscf_numint.NumInt.block_loop

                def _block_loop_aligned(
                    self_ni,
                    mol_arg,
                    grids_arg,
                    nao=None,
                    deriv=0,
                    max_memory=2000,
                    non0tab=None,
                    blksize=None,
                    buf=None,
                    *args,
                    **kwargs,
                ):
                    if blksize is not None and int(blksize) % blk_align != 0:
                        blksize = max(blk_align, (int(blksize) // blk_align) * blk_align)
                    return orig_block_loop(
                        self_ni,
                        mol_arg,
                        grids_arg,
                        nao,
                        deriv,
                        max_memory,
                        non0tab,
                        blksize,
                        buf,
                        *args,
                        **kwargs,
                    )

                pyscf_numint.NumInt.block_loop = _block_loop_aligned

            pyscf_nmr_rhf.cphf.solve = _cphf_solve_pad3
            if orig_rks_cphf_solve is not None:
                orig_rks_cphf_solve.solve = _cphf_solve_pad3
            try:
                tensors = np.asarray(nmr_obj.kernel(), dtype=float)
            finally:
                pyscf_nmr_rhf.cphf.solve = orig_cphf_solve
                if orig_rks_cphf_solve is not None and orig_rks_solve is not None:
                    orig_rks_cphf_solve.solve = orig_rks_solve
                if pyscf_numint is not None and orig_block_loop is not None:
                    pyscf_numint.NumInt.block_loop = orig_block_loop
            iso = np.einsum("aii->a", tensors) / 3.0
            sym_t = 0.5 * (tensors + np.swapaxes(tensors, 1, 2))
            eigs = np.linalg.eigvalsh(sym_t)
            ref_val = [float(v) for v in iso]
            extra["tensors_ppm"] = tensors.tolist()
            extra["eigenvalues_ppm"] = eigs.tolist()
            extra["is_giao"] = True
            if is_dft:
                extra["pyscf_grid"] = {"atom_grid": [99, 590], "prune": None, "becke_scheme": "original_becke"}
            # Export separate diamagnetic and paramagnetic contributions for diagnostics.
            # In pyscf-properties, `para` has signature `para(mo10=..., mo_coeff=..., mo_occ=...)`
            # and may return either a single `(natm, 3, 3)` array or a tuple `(para_vir, para_occ)`
            # / `(msc_para, para_vir, para_occ)`.
            # Note: the GIAO dia/para split is convention-dependent; only total tensors are validated.
            if hasattr(nmr_obj, "dia") and hasattr(nmr_obj, "para"):
                dia_t = np.asarray(nmr_obj.dia(), dtype=float)
                para_ret = nmr_obj.para(
                    mo10=nmr_obj.mo10, mo_coeff=mf.mo_coeff, mo_occ=mf.mo_occ
                )
                if isinstance(para_ret, tuple):
                    parts = [np.asarray(x, dtype=float) for x in para_ret]
                    if len(parts) >= 2 and np.allclose(
                        dia_t + parts[0] + parts[1], tensors, atol=1e-6
                    ):
                        para_t = parts[0] + parts[1]
                    else:
                        para_t = parts[0]
                else:
                    para_t = np.asarray(para_ret, dtype=float)
                extra["diamagnetic_tensors_ppm"] = dia_t.tolist()
                extra["paramagnetic_tensors_ppm"] = para_t.tolist()
                extra["diamagnetic_ppm"] = [float(v) for v in np.einsum("aii->a", dia_t) / 3.0]
                extra["paramagnetic_ppm"] = [float(v) for v in np.einsum("aii->a", para_t) / 3.0]
        else:
            raise ValueError(f"Unsupported property: {prop}")

        payload = {
            "id": rid,
            "property": prop,
            "reference_value": ref_val,
            "pyscf_version": pyscf.__version__,
                "pyscf_nao": int(pmol.nao),
            "psi4_version": psi4_ver,
            "host_os": platform.platform(),
            "script_sha256": script_sha256,
            **extra,
        }
        (REF_DIR / f"{rid}.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
        print(f"Generated reference: {rid} -> {ref_val}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

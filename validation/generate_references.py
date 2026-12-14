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
    "6-31+G(d)": "6-31+gd.json",
    "6-311G": "6-311g.json",
    "def2-SVP": "def2-svp.json",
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
}


def load_bse_for_pyscf(basis_name: str, symbols: list[str]) -> tuple[dict, dict]:
    bfile = BSE_DIR / BSE_BASIS_FILE[basis_name]
    raw = json.loads(bfile.read_text(encoding="utf-8"))
    z_map = {"H": "1", "C": "6", "N": "7", "O": "8", "I": "53"}
    basis_dict: dict[str, object] = {}
    ecp_dict: dict[str, object] = {}
    for sym in sorted(set(symbols)):
        el = raw["elements"][z_map[sym]]
        shells = []
        for sh in el["electron_shells"]:
            exps = [float(x) for x in sh["exponents"]]
            ams = sh["angular_momentum"]
            coeffs = [[float(v) for v in row] for row in sh["coefficients"]]
            if len(ams) == 1:
                am = ams[0]
                for row in coeffs:
                    shells.append([am] + [[e, c] for e, c in zip(exps, row)])
            else:
                for am, row in zip(ams, coeffs):
                    shells.append([am] + [[e, c] for e, c in zip(exps, row)])
        basis_dict[sym] = shells
        if el.get("ecp_potentials"):
            ecp_terms = []
            for pot in el["ecp_potentials"]:
                am = pot["angular_momentum"][0]
                r_exps = pot["r_exponents"]
                g_exps = [float(x) for x in pot["gaussian_exponents"]]
                coeffs = [float(x) for x in pot["coefficients"][0]]
                by_r: dict[int, list[list[float]]] = {}
                for re, ge, c in zip(r_exps, g_exps, coeffs):
                    by_r.setdefault(int(re), []).append([ge, c])
                max_r = max(by_r) if by_r else 0
                ecp_terms.append([am, [by_r.get(r, []) for r in range(max_r + 1)]])
            ecp_dict[sym] = [int(el["ecp_electrons"]), ecp_terms]
    return basis_dict, ecp_dict


def build_pyscf_mol(mol_spec: dict, basis_name: str, convention: str) -> gto.Mole:
    atoms = mol_spec["atoms"]
    symbols = [a[0] for a in atoms]
    basis_dict, ecp_dict = load_bse_for_pyscf(basis_name, symbols)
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
    if not HAS_PSI4 or method not in ("RHF", "UHF", "ROHF", "MP2", "UMP2", "CCSD"):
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
    ref_map = {"RHF": "rhf", "UHF": "uhf", "ROHF": "rohf", "MP2": "rhf", "UMP2": "uhf", "CCSD": "rhf"}
    psi4.set_options({
        "basis": basis_name.lower(),
        "reference": ref_map[method],
        "puream": convention == "spherical",
        "e_convergence": 1e-11,
        "d_convergence": 1e-10,
        "freeze_core": False,
        "scf_type": "pk",
    })
    target = {"RHF": "scf", "UHF": "scf", "ROHF": "scf", "MP2": "mp2", "UMP2": "mp2", "CCSD": "ccsd"}[method]
    return float(psi4.energy(target))


def export_openqc_grid(mol_spec: dict, basis_name: str, method: str) -> tuple[np.ndarray, np.ndarray] | None:
    if not OPENQC_BIN.exists():
        return None
    with tempfile.TemporaryDirectory() as td:
        gjf = Path(td) / "grid.gjf"
        grid_json = Path(td) / "grid.json"
        lines = [f"#P {method}/{basis_name} Int=Grid=UltraFine", "", "grid_export", "", f"{mol_spec['charge']} {mol_spec['multiplicity']}"]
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
    runner_image_os = os.environ.get("ImageOS", "unknown")
    runner_image_version = os.environ.get("ImageVersion", "unknown")
    versions_txt = (
        f"pyscf={pyscf.__version__}\n"
        f"numpy={np.__version__}\n"
        f"psi4={psi4_ver}\n"
        f"python={sys.version.split()[0]}\n"
        f"host_os={platform.platform()}\n"
        f"runner_image_os={runner_image_os}\n"
        f"runner_image_version={runner_image_version}\n"
        f"script_sha256={script_sha256}\n"
    )
    (VALIDATION_DIR / "VERSIONS.txt").write_text(versions_txt, encoding="utf-8")

    opt_h2o_cache: dict | None = None
    for row in matrix["row"]:
        rid = row["id"]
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

        pmol = build_pyscf_mol(mol_spec, row["basis"], row["convention"])
        method = row["method"]
        prop = row["property"]
        grid_kind = row["grid_kind"]
        mult = int(mol_spec["multiplicity"])

        if method == "RHF":
            mf = scf.RHF(pmol)
        elif method == "UHF":
            mf = scf.UHF(pmol)
        elif method == "ROHF":
            mf = scf.ROHF(pmol)
        elif method in ("MP2", "UMP2", "CCSD"):
            mf = scf.UHF(pmol) if method == "UMP2" else scf.RHF(pmol)
        else:
            mf = dft.UKS(pmol) if (method.startswith("U") or mult > 1) else dft.RKS(pmol)
            mf.xc = PYSCF_XC_MAP[method]
            if grid_kind == "same_grid":
                exported = export_openqc_grid(mol_spec, row["basis"], method)
                if exported is not None:
                    mf.grids.coords, mf.grids.weights = exported
                else:
                    mf.grids.atom_grid = (99, 590)
                    mf.grids.prune = None
            else:
                mf.grids.atom_grid = (99, 590)
                mf.grids.prune = None

        mf.chkfile = None
        mf.conv_tol = float(row["scf_tol"])
        mf.conv_tol_grad = 1e-9
        e_scf = float(mf.kernel())

        extra: dict[str, object] = {}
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
            else:
                ref_val = e_scf
                psi4_e = run_psi4_energy(mol_spec, row["basis"], method, row["convention"])
                if psi4_e is not None:
                    extra["psi4_energy_ha"] = psi4_e
                    extra["pyscf_psi4_diff_ha"] = abs(e_scf - psi4_e)
                    assert abs(e_scf - psi4_e) <= 1e-8, f"PySCF vs Psi4 mismatch on {rid}: {abs(e_scf - psi4_e)}"
        elif prop == "gradient_max_ha_bohr":
            g_mod = mf.nuc_grad_method()
            if row["grid_response"] == "matched" and hasattr(g_mod, "grid_response"):
                g_mod.grid_response = True
            grad = g_mod.kernel()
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
        else:
            raise ValueError(f"Unsupported property: {prop}")

        payload = {
            "id": rid,
            "property": prop,
            "reference_value": ref_val,
            "pyscf_version": pyscf.__version__,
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

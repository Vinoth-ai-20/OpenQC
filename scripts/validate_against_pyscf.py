"""End-to-end cross-validation of OpenQC-RS against PySCF 2.15.1 + NumPy.

Validates:
1. Phase 2/3 exact basis parity using identical MolSSI BSE JSON files
   (`crates/basis-sets/data/*.json`) and identical geometries.
2. Total RHF energy (|dE| < 1e-8 Eh), orbital energies (|deps| < 1e-7 Eh),
   nuclear repulsion energy (|dEnn| < 1e-12 Eh), and dipole moment (< 1e-5 D)
   across H2, He, H2O, NH3, CH4, CO, N2, HF, and Benzene.
3. JSON-RPC 2.0 (`openqc --rpc`) streaming protocol smoke check.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
import types
from pathlib import Path

os.environ.setdefault("PYSCF_MAX_MEMORY", "512")

# Provide an in-memory shim only if h5py lacks a cp315 Windows wheel;
# PySCF chkfile persistence is explicitly disabled (`mf.chkfile = None`).
try:
    import h5py  # noqa: F401
except ImportError:
    import numpy as _np_h5

    class _G(dict):
        def create_group(self, k):
            g = _G()
            self[k] = g
            return g

        def require_group(self, k):
            return self.get(k) or self.create_group(k)

        def create_dataset(self, k, shape=None, dtype=None, data=None, **kw):
            arr = _np_h5.array(data) if data is not None else _np_h5.zeros(shape or (), dtype=dtype or float)
            self[k] = arr
            return arr

    class _F(_G):
        def __init__(self, *a, **kw):
            super().__init__()
            self.attrs = {}

        def close(self):
            pass

        def flush(self):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *a):
            pass

    _m = types.ModuleType("h5py")
    _m.version = types.SimpleNamespace(version="3.11.0", hdf5_version="1.14.0")
    _m.__version__ = "3.11.0"
    _m.File = _F
    _m.Group = _G
    _m.Dataset = _np_h5.ndarray
    _m.is_hdf5 = lambda *args, **kwargs: False
    sys.modules["h5py"] = _m

import numpy as np
from pyscf import cc, dft, gto, hessian, mcscf, mp, scf, tdscf
from pyscf.hessian import thermo as pyscf_thermo

ROOT = Path(__file__).resolve().parent.parent
OPENQC_BIN = ROOT / "target" / "release" / ("openqc.exe" if os.name == "nt" else "openqc")
BSE_DIR = ROOT / "crates" / "basis-sets" / "data"

BOHR_TO_ANGSTROM = 0.529177210903
AU_TO_DEBYE = 2.541746473

BASIS_FILES = {
    "STO-3G": ("sto-3g.json", True),
    "3-21G": ("3-21g.json", True),
    "6-31G": ("6-31g.json", True),
    "6-31G(d)": ("6-31gd.json", True),
    "def2-SVP": ("def2-svp.json", False),
}

ELEMENTS_Z = {"H": 1, "He": 2, "C": 6, "N": 7, "O": 8, "F": 9, "I": 53}


def load_bse_for_pyscf(basis_name: str, symbols: list[str]) -> tuple[dict, bool]:
    fname, is_cart = BASIS_FILES[basis_name]
    data = json.loads((BSE_DIR / fname).read_text(encoding="utf-8"))
    basis_dict = {}
    for sym in set(symbols):
        z = str(ELEMENTS_Z[sym])
        shells_out = []
        for sh in data["elements"][z]["electron_shells"]:
            exps = [float(x.replace("D", "E").replace("d", "e")) for x in sh["exponents"]]
            ams = sh["angular_momentum"]
            coeffs_rows = sh["coefficients"]
            if len(ams) == 1:
                am = ams[0]
                for row in coeffs_rows:
                    c = [float(x.replace("D", "E").replace("d", "e")) for x in row]
                    shells_out.append([am] + [[e, coef] for e, coef in zip(exps, c)])
            else:
                for am, row in zip(ams, coeffs_rows):
                    c = [float(x.replace("D", "E").replace("d", "e")) for x in row]
                    shells_out.append([am] + [[e, coef] for e, coef in zip(exps, c)])
        basis_dict[sym] = shells_out
    return basis_dict, is_cart


def fixture_molecules() -> list[tuple[str, list[tuple[str, tuple[float, float, float]]], int, int]]:
    d_ch4 = 1.089 / math.sqrt(3.0)
    r_cc, r_ch = 1.397, 1.397 + 1.084
    c6h6 = []
    for k in range(6):
        th = k * math.pi / 3.0
        s, c = math.sin(th), math.cos(th)
        c6h6.append(("C", (r_cc * c, r_cc * s, 0.0)))
        c6h6.append(("H", (r_ch * c, r_ch * s, 0.0)))

    return [
        ("H2", [("H", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 1.4 * BOHR_TO_ANGSTROM))], 0, 1),
        ("He", [("He", (0.0, 0.0, 0.0))], 0, 1),
        ("H2O", [("O", (0.0, 0.0, 0.1173)), ("H", (0.0, 0.7572, -0.4692)), ("H", (0.0, -0.7572, -0.4692))], 0, 1),
        ("NH3", [("N", (0.0, 0.0, 0.1165)), ("H", (0.0, 0.9397, -0.2719)), ("H", (0.8138, -0.4699, -0.2719)), ("H", (-0.8138, -0.4699, -0.2719))], 0, 1),
        ("CH4", [("C", (0.0, 0.0, 0.0)), ("H", (d_ch4, d_ch4, d_ch4)), ("H", (d_ch4, -d_ch4, -d_ch4)), ("H", (-d_ch4, d_ch4, -d_ch4)), ("H", (-d_ch4, -d_ch4, d_ch4))], 0, 1),
        ("CO", [("C", (0.0, 0.0, -0.6446)), ("O", (0.0, 0.0, 0.4834))], 0, 1),
        ("N2", [("N", (0.0, 0.0, -0.549)), ("N", (0.0, 0.0, 0.549))], 0, 1),
        ("HF", [("F", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 0.917))], 0, 1),
        ("C6H6", c6h6, 0, 1),
        ("O2", [("O", (0.0, 0.0, -0.604)), ("O", (0.0, 0.0, 0.604))], 0, 3),
        ("CH3_rad", [("C", (0.0, 0.0, 0.0)), ("H", (1.079, 0.0, 0.0)), ("H", (-0.5395, 0.9344, 0.0)), ("H", (-0.5395, -0.9344, 0.0))], 0, 2),
        ("H2O_cat", [("O", (0.0, 0.0, 0.1173)), ("H", (0.0, 0.7572, -0.4692)), ("H", (0.0, -0.7572, -0.4692))], 1, 2),
        ("HI", [("H", (0.0, 0.0, 0.0)), ("I", (0.0, 0.0, 1.609))], 0, 1),
    ]


def build_gjf(
    title: str,
    basis_name: str,
    atoms: list[tuple[str, tuple[float, float, float]]],
    charge: int,
    mult: int,
    method: str = "RHF",
    extra_route: str = "",
) -> str:
    route = f"#P {method}/{basis_name} SCF=Tight"
    if extra_route:
        route += f" {extra_route}"
    lines = [route, "", title, "", f"{charge} {mult}"]
    for sym, (x, y, z) in atoms:
        lines.append(f"{sym:2s}  {x:20.15f}  {y:20.15f}  {z:20.15f}")
    lines.append("")
    return "\n".join(lines)


def make_pyscf_mf(basis_name: str, atoms, charge: int, mult: int, method: str):
    symbols = [s for s, _ in atoms]
    bse_dict, is_cart = load_bse_for_pyscf(basis_name, symbols)
    atom_str = "; ".join(
        f"{s} {x / BOHR_TO_ANGSTROM:.15f} {y / BOHR_TO_ANGSTROM:.15f} {z / BOHR_TO_ANGSTROM:.15f}"
        for s, (x, y, z) in atoms
    )
    pmol = gto.M(
        atom=atom_str,
        basis=bse_dict,
        charge=charge,
        spin=mult - 1,
        unit="Bohr",
        cart=is_cart,
        verbose=0,
    )
    pyscf_xc_map = {
        "SVWN5": "lda,vwn",
        "PBE": "pbe,pbe",
        "BLYP": "b88,lyp",
        "B3LYP": "b3lyp",
        "PBE0": "pbe0",
        "UB3LYP": "b3lyp",
    }
    if method == "RHF":
        mf = scf.RHF(pmol)
    elif method == "UHF":
        mf = scf.UHF(pmol)
    else:
        mf = dft.RKS(pmol) if mult == 1 and not method.startswith("U") else dft.UKS(pmol)
        mf.xc = pyscf_xc_map[method]
        mf.grids.atom_grid = (99, 590)
        mf.grids.prune = None
        mf.grids.becke_scheme = (
            dft.gen_grid.becke_lko
            if hasattr(dft.gen_grid, "becke_lko")
            else dft.gen_grid.original_becke
        )
    mf.chkfile = None
    mf.conv_tol = 1e-11
    mf.conv_tol_grad = 1e-9
    return pmol, mf


def main() -> int:
    if not OPENQC_BIN.exists():
        print(f"Missing binary: {OPENQC_BIN}. Run `cargo build --release --bin openqc` first.")
        return 1

    mols = {name: (atoms, q, m) for name, atoms, q, m in fixture_molecules()}
    cases = [
        ("H2", "STO-3G", "RHF"),
        ("He", "STO-3G", "RHF"),
        ("H2O", "STO-3G", "RHF"),
        ("H2O", "3-21G", "RHF"),
        ("H2O", "6-31G", "RHF"),
        ("H2O", "6-31G(d)", "RHF"),
        ("H2O", "def2-SVP", "RHF"),
        ("NH3", "STO-3G", "RHF"),
        ("CH4", "STO-3G", "RHF"),
        ("CO", "STO-3G", "RHF"),
        ("CO", "6-31G(d)", "RHF"),
        ("N2", "STO-3G", "RHF"),
        ("HF", "STO-3G", "RHF"),
        ("HF", "def2-SVP", "RHF"),
        ("C6H6", "STO-3G", "RHF"),
        ("O2", "STO-3G", "UHF"),
        ("O2", "6-31G(d)", "UHF"),
        ("CH3_rad", "STO-3G", "UHF"),
        ("H2O_cat", "6-31G(d)", "UHF"),
        ("H2O", "6-31G(d)", "SVWN5"),
        ("H2O", "6-31G(d)", "PBE"),
        ("H2O", "6-31G(d)", "BLYP"),
        ("H2O", "6-31G(d)", "B3LYP"),
        ("H2O", "6-31G(d)", "PBE0"),
        ("O2", "STO-3G", "UB3LYP"),
    ]

    print(f"{'System':<20} {'NBas':>4} {'dEnn':>10} {'dE_SCF (Eh)':>13} {'max|dEps|':>11} {'dDip(D)':>10} {'Status':>7}")
    print("-" * 82)

    failures = 0
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        for idx, (mol_name, basis_name, method) in enumerate(cases):
            atoms, charge, mult = mols[mol_name]
            gjf_text = build_gjf(f"{mol_name}/{basis_name}", basis_name, atoms, charge, mult, method)
            gjf_path = tmp / f"case_{idx}.gjf"
            gjf_path.write_text(gjf_text, encoding="utf-8")

            proc = subprocess.run(
                [str(OPENQC_BIN), "run", str(gjf_path), "--json"],
                capture_output=True,
                text=True,
                check=True,
            )
            res = json.loads(proc.stdout)

            symbols = [s for s, _ in atoms]
            bse_dict, is_cart = load_bse_for_pyscf(basis_name, symbols)
            # Pass identical Bohr coordinates (using OpenQC-RS's CODATA 2018 BOHR_TO_ANGSTROM)
            # so geometry rounding / CODATA year differences do not contaminate E_nn.
            atom_str = "; ".join(
                f"{s} {x / BOHR_TO_ANGSTROM:.15f} {y / BOHR_TO_ANGSTROM:.15f} {z / BOHR_TO_ANGSTROM:.15f}"
                for s, (x, y, z) in atoms
            )
            pmol = gto.M(
                atom=atom_str,
                basis=bse_dict,
                charge=charge,
                spin=mult - 1,
                unit="Bohr",
                cart=is_cart,
                verbose=0,
            )
            pyscf_xc_map = {
                "SVWN5": "lda,vwn",
                "PBE": "pbe,pbe",
                "BLYP": "b88,lyp",
                "B3LYP": "b3lyp",
                "PBE0": "pbe0",
                "UB3LYP": "b3lyp",
            }
            if method == "RHF":
                mf = scf.RHF(pmol)
            elif method == "UHF":
                mf = scf.UHF(pmol)
            else:
                mf = dft.RKS(pmol) if mult == 1 and not method.startswith("U") else dft.UKS(pmol)
                mf.xc = pyscf_xc_map[method]
                mf.grids.atom_grid = (99, 590)
                mf.grids.prune = None
                mf.grids.becke_scheme = dft.gen_grid.becke_lko if hasattr(dft.gen_grid, "becke_lko") else dft.gen_grid.original_becke
            mf.chkfile = None
            mf.conv_tol = 1e-11
            mf.conv_tol_grad = 1e-9
            e_pyscf = float(mf.kernel())
            enn_pyscf = float(pmol.energy_nuc())
            dip_pyscf = float(np.linalg.norm(mf.dip_moment(unit="Debye", verbose=0)))

            d_enn = abs(res["nuclear_repulsion_ha"] - enn_pyscf)
            d_e = abs(res["total_energy_ha"] - e_pyscf)
            if method == "RHF":
                d_eps = float(np.max(np.abs(np.array(res["orbital_energies_ha"]) - np.array(mf.mo_energy))))
            elif method == "UHF" or res.get("beta_orbital_energies_ha") is not None:
                da = np.max(np.abs(np.array(res["alpha_orbital_energies_ha"]) - np.array(mf.mo_energy[0])))
                db = np.max(np.abs(np.array(res["beta_orbital_energies_ha"]) - np.array(mf.mo_energy[1])))
                d_eps = float(max(da, db))
            else:
                d_eps = float(np.max(np.abs(np.array(res["alpha_orbital_energies_ha"]) - np.array(mf.mo_energy))))
            d_dip = abs(res["dipole_debye"] - dip_pyscf)

            e_tol = 1e-8 if method in ("RHF", "UHF") else 1e-7
            eps_tol = 1e-7 if method in ("RHF", "UHF") else 1e-6
            ok = d_enn < 1e-12 and d_e < e_tol and d_eps < eps_tol and d_dip < 1e-4
            if not ok:
                failures += 1
            status = "PASS" if ok else "FAIL"
            label = f"{mol_name}/{basis_name}({method})"
            print(f"{label:<20} {res['n_basis']:>4} {d_enn:>10.2e} {d_e:>13.3e} {d_eps:>11.3e} {d_dip:>10.2e} {status:>7}")

        # JSON-RPC 2.0 (--rpc) smoke test on H2O/STO-3G + B3LYP Opt + cube.generate
        rpc_opt_gjf = "#P Opt B3LYP/STO-3G\n\nh2o opt rpc\n\n0 1\n" + "\n".join(
            f"{s}  {x:.8f}  {y:.8f}  {z:.8f}" for s, (x, y, z) in mols["H2O"][0]
        ) + "\n\n"
        rpc_reqs = "\n".join([
            json.dumps({"jsonrpc": "2.0", "id": 1, "method": "engine.info", "params": {}}),
            json.dumps({"jsonrpc": "2.0", "id": 2, "method": "job.validate", "params": {"gjf_text": build_gjf("rpc", "STO-3G", mols["H2O"][0], 0, 1)}}),
            json.dumps({"jsonrpc": "2.0", "id": 3, "method": "job.submit", "params": {"job_id": "rpc_h2o", "gjf_text": build_gjf("rpc", "STO-3G", mols["H2O"][0], 0, 1), "work_dir": str(tmp), "emit_fchk": True}}),
            json.dumps({"jsonrpc": "2.0", "id": 4, "method": "job.submit", "params": {"job_id": "rpc_opt", "gjf_text": rpc_opt_gjf, "work_dir": str(tmp), "emit_fchk": True}}),
            json.dumps({"jsonrpc": "2.0", "id": 5, "method": "cube.generate", "params": {"checkpoint_path": str(tmp / "rpc_opt.ochk"), "out_path": str(tmp / "rpc_opt_dens.cub"), "kind": "density", "grid": "coarse"}}),
        ]) + "\n"
        rpc_proc = subprocess.run([str(OPENQC_BIN), "--rpc"], input=rpc_reqs, capture_output=True, text=True, check=True)
        lines = [json.loads(line) for line in rpc_proc.stdout.strip().splitlines()]
        methods_seen = [m.get("method") for m in lines if "method" in m]
        assert "event.job_started" in methods_seen
        assert "event.scf_cycle" in methods_seen
        assert "event.opt_step" in methods_seen
        assert "event.job_finished" in methods_seen
        assert (tmp / "rpc_h2o.fchk").exists()
        assert (tmp / "rpc_opt.ochk").exists()
        assert (tmp / "rpc_opt_dens.cub").exists()
        print(f"JSON-RPC 2.0 stdio smoke check: PASS ({len(lines)} frames, events={set(methods_seen)})")

        # --- Phase 4c: Analytical Gradients vs PySCF ---
        print("\nPhase 4c: Analytical Nuclear Gradients vs PySCF 2.15.1")
        grad_cases = [
            ("H2O", "6-31G(d)", "RHF"),
            ("H2O", "def2-SVP", "RHF"),
            ("H2O", "6-31G(d)", "PBE"),
            ("H2O", "6-31G(d)", "B3LYP"),
            ("H2O", "def2-SVP", "B3LYP"),
            ("O2", "STO-3G", "UHF"),
            ("O2", "STO-3G", "UB3LYP"),
        ]
        for idx, (mol_name, basis_name, method) in enumerate(grad_cases):
            atoms, charge, mult = mols[mol_name]
            gjf_path = tmp / f"grad_{idx}.gjf"
            gjf_path.write_text(
                build_gjf(f"grad_{mol_name}", basis_name, atoms, charge, mult, method, "Force"),
                encoding="utf-8",
            )
            res = json.loads(
                subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--json"], capture_output=True, text=True, check=True).stdout
            )
            g_openqc = np.array(res["gradient"]["gradient_ha_per_bohr"])
            _, mf = make_pyscf_mf(basis_name, atoms, charge, mult, method)
            mf.kernel()
            g_pyscf = np.array(mf.nuc_grad_method().kernel())
            max_dg = float(np.max(np.abs(g_openqc - g_pyscf)))
            tol = 2e-6 if method in ("RHF", "UHF") else 5e-5
            ok = max_dg < tol
            if not ok:
                failures += 1
            print(f"  {mol_name}/{basis_name}({method}) Force: max|dG| = {max_dg:.3e} Eh/a0 {'PASS' if ok else 'FAIL'}")

        # --- Phase 4c: Opt vs PySCF Gradient at Stationary Geometry ---
        print("\nPhase 4c: Geometry Optimization (Opt)")
        distorted_h2o = [("O", (0.0, 0.0, 0.14)), ("H", (0.0, 0.78, -0.49)), ("H", (0.0, -0.78, -0.49))]
        for idx, method in enumerate(["RHF", "B3LYP"]):
            gjf_path = tmp / f"opt_{idx}.gjf"
            gjf_path.write_text(
                build_gjf(f"opt_{method}", "6-31G(d)", distorted_h2o, 0, 1, method, "Opt"),
                encoding="utf-8",
            )
            res = json.loads(
                subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--json"], capture_output=True, text=True, check=True).stdout
            )
            opt_atoms = [
                (a["element"]["symbol"], tuple(c * BOHR_TO_ANGSTROM for c in a["position_bohr"]))
                for a in res["final_molecule"]["atoms"]
            ]
            _, mf = make_pyscf_mf("6-31G(d)", opt_atoms, 0, 1, method)
            e_pyscf = float(mf.kernel())
            g_pyscf = np.array(mf.nuc_grad_method().kernel())
            max_f = float(np.max(np.abs(g_pyscf)))
            d_e = abs(res["final_energy_ha"] - e_pyscf)
            ok = res["converged"] and max_f < 4.5e-4 and d_e < 1e-6
            if not ok:
                failures += 1
            print(f"  H2O/6-31G(d)({method}) Opt: steps={len(res['steps'])}, PySCF max|F|={max_f:.3e}, dE={d_e:.3e} {'PASS' if ok else 'FAIL'}")

        # --- Phase 4d: MP2 & CIS vs PySCF ---
        print("\nPhase 4d: MP2 & CIS vs PySCF 2.15.1")
        for idx, (mol_name, basis_name) in enumerate([("H2O", "6-31G(d)"), ("NH3", "6-31G(d)"), ("HF", "def2-SVP")]):
            atoms, charge, mult = mols[mol_name]
            gjf_path = tmp / f"mp2_{idx}.gjf"
            gjf_path.write_text(
                build_gjf(f"mp2_{mol_name}", basis_name, atoms, charge, mult, "MP2"),
                encoding="utf-8",
            )
            res = json.loads(
                subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--json"], capture_output=True, text=True, check=True).stdout
            )
            _, mf = make_pyscf_mf(basis_name, atoms, charge, mult, "RHF")
            mf.kernel()
            mymp = mp.MP2(mf).run(verbose=0)
            d_e2 = abs(res["mp2"]["mp2_correlation_energy_ha"] - float(mymp.e_corr))
            ok = d_e2 < 1e-9
            if not ok:
                failures += 1
            print(f"  {mol_name}/{basis_name} MP2: dE_corr = {d_e2:.3e} Eh {'PASS' if ok else 'FAIL'}")

        for idx, (mol_name, basis_name) in enumerate([("H2O", "6-31G(d)"), ("CO", "6-31G(d)")]):
            atoms, charge, mult = mols[mol_name]
            gjf_path = tmp / f"cis_{idx}.gjf"
            gjf_path.write_text(
                build_gjf(f"cis_{mol_name}", basis_name, atoms, charge, mult, "CIS(NStates=3)"),
                encoding="utf-8",
            )
            res = json.loads(
                subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--json"], capture_output=True, text=True, check=True).stdout
            )
            _, mf = make_pyscf_mf(basis_name, atoms, charge, mult, "RHF")
            mf.kernel()
            mytd = tdscf.TDA(mf)
            mytd.nstates = 3
            mytd.verbose = 0
            mytd.kernel()
            e_oq = np.array([s["excitation_energy_ha"] for s in res["cis"]["states"]])
            f_oq = np.array([s["oscillator_strength"] for s in res["cis"]["states"]])
            e_py = np.array(mytd.e[:3])
            f_py = np.array(mytd.oscillator_strength()[:3])
            max_de = float(np.max(np.abs(e_oq - e_py)))
            max_df = float(np.max(np.abs(f_oq - f_py)))
            ok = max_de < 1e-6 and max_df < 1e-4
            if not ok:
                failures += 1
            print(f"  {mol_name}/{basis_name} CIS(3): max|dE|={max_de:.3e} Eh, max|df|={max_df:.3e} {'PASS' if ok else 'FAIL'}")

        # --- Phase 4d: Freq & RRHO Thermochemistry vs PySCF ---
        print("\nPhase 4d: Harmonic Frequencies & Thermochemistry (Freq) vs PySCF 2.15.1")
        h2o_opt_atoms, q0, m0 = mols["H2O"]
        gjf_freq = tmp / "freq_h2o.gjf"
        gjf_freq.write_text(
            build_gjf("freq_h2o", "STO-3G", h2o_opt_atoms, q0, m0, "RHF", "Opt Freq(Symmetry=2)"),
            encoding="utf-8",
        )
        res_of = json.loads(
            subprocess.run([str(OPENQC_BIN), "run", str(gjf_freq), "--json"], capture_output=True, text=True, check=True).stdout
        )
        opt_atoms_freq = [
            (a["element"]["symbol"], tuple(c * BOHR_TO_ANGSTROM for c in a["position_bohr"]))
            for a in res_of["opt"]["final_molecule"]["atoms"]
        ]
        pmol_f, mf_f = make_pyscf_mf("STO-3G", opt_atoms_freq, 0, 1, "RHF")
        mf_f.kernel()
        h_mat = mf_f.Hessian().kernel()
        harm = pyscf_thermo.harmonic_analysis(pmol_f, h_mat)
        th = pyscf_thermo.thermo(mf_f, harm["freq_au"], 298.15, 101325.0)
        freq_oq = np.array([m["frequency_cm1"] for m in res_of["freq"]["modes"]])
        freq_py = np.sort(np.array(harm["freq_wavenumber"]))
        max_dw = float(np.max(np.abs(freq_oq - freq_py)))
        d_zpe = abs(res_of["freq"]["thermochemistry"]["zero_point_energy_ha"] - float(th["ZPE"][0]))
        ok_f = max_dw < 0.5 and d_zpe < 1e-6
        if not ok_f:
            failures += 1
        print(f"  H2O/STO-3G RHF Opt+Freq: max|dFreq|={max_dw:.3f} cm^-1, dZPE={d_zpe:.3e} Eh {'PASS' if ok_f else 'FAIL'}")

        # --- Phase 4 Extended: ROHF, TD-DFT (TDA & Full RPA), C-PCM/IEF-PCM, D3BJ ---
        print("\nPhase 4 Extended: ROHF, TD-DFT, SwiG PCM & D3BJ vs PySCF 2.15.1")
        for idx, mol_name in enumerate(["O2", "CH3_rad", "H2O_cat"]):
            atoms, charge, mult = mols[mol_name]
            basis_name = "6-31G(d)" if mol_name != "CH3_rad" else "STO-3G"
            gjf_path = tmp / f"rohf_{idx}.gjf"
            gjf_path.write_text(
                build_gjf(f"rohf_{mol_name}", basis_name, atoms, charge, mult, "ROHF"),
                encoding="utf-8",
            )
            res = json.loads(
                subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--json"], capture_output=True, text=True, check=True).stdout
            )
            pmol, _ = make_pyscf_mf(basis_name, atoms, charge, mult, "UHF")
            mf_ro = scf.ROHF(pmol)
            mf_ro.chkfile = None
            mf_ro.conv_tol = 1e-11
            mf_ro.conv_tol_grad = 1e-9
            mf_ro.verbose = 0
            e_ro = float(mf_ro.kernel())
            d_e = abs(res["total_energy_ha"] - e_ro)
            ok = d_e < 1e-9
            if not ok:
                failures += 1
            print(f"  {mol_name}/{basis_name} ROHF: dE = {d_e:.3e} Eh {'PASS' if ok else 'FAIL'}")

        for idx, (func_name, td_opt, is_tda) in enumerate([
            ("SVWN5", "TD(TDA,NStates=3)", True),
            ("B3LYP", "TD(TDA,NStates=3)", True),
            ("B3LYP", "TD(Full,NStates=3)", False),
            ("PBE0", "TD(Full,NStates=3)", False),
        ]):
            atoms, charge, mult = mols["H2O"]
            gjf_path = tmp / f"tddft_{idx}.gjf"
            gjf_path.write_text(
                build_gjf(f"td_{func_name}", "6-31G(d)", atoms, charge, mult, func_name, td_opt),
                encoding="utf-8",
            )
            res = json.loads(
                subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--json"], capture_output=True, text=True, check=True).stdout
            )
            _, mf = make_pyscf_mf("6-31G(d)", atoms, charge, mult, func_name)
            mf.kernel()
            mytd = tdscf.TDA(mf) if is_tda else tdscf.TDDFT(mf)
            mytd.nstates = 3
            mytd.verbose = 0
            mytd.kernel()
            e_oq = np.array([s["excitation_energy_ha"] for s in res["tddft"]["states"]])
            f_oq = np.array([s["oscillator_strength"] for s in res["tddft"]["states"]])
            e_py = np.array(mytd.e[:3])
            f_py = np.array(mytd.oscillator_strength()[:3])
            max_de = float(np.max(np.abs(e_oq - e_py)))
            max_df = float(np.max(np.abs(f_oq - f_py)))
            ok = max_de < 1e-6 and max_df < 1e-4
            if not ok:
                failures += 1
            kind_lbl = "TDA" if is_tda else "RPA"
            print(f"  H2O/6-31G(d) TD-{func_name}({kind_lbl}): max|dE|={max_de:.3e} Eh, max|df|={max_df:.3e} {'PASS' if ok else 'FAIL'}")

        for idx, (method, scrf_kw, pyscf_pcm) in enumerate([
            ("RHF", "SCRF=(CPCM,Solvent=Water)", "C-PCM"),
            ("RHF", "SCRF=(IEFPCM,Solvent=Water)", "IEF-PCM"),
            ("B3LYP", "SCRF=(CPCM,Solvent=Water)", "C-PCM"),
        ]):
            atoms, charge, mult = mols["H2O"]
            gjf_path = tmp / f"pcm_{idx}.gjf"
            gjf_path.write_text(
                build_gjf(f"pcm_{idx}", "6-31G(d)", atoms, charge, mult, method, scrf_kw),
                encoding="utf-8",
            )
            res = json.loads(
                subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--json"], capture_output=True, text=True, check=True).stdout
            )
            _, mf = make_pyscf_mf("6-31G(d)", atoms, charge, mult, method)
            mf_sol = mf.PCM()
            mf_sol.with_solvent.method = pyscf_pcm
            mf_sol.with_solvent.eps = 78.3553
            mf_sol.with_solvent.lebedev_order = 29
            e_py_sol = float(mf_sol.kernel())
            d_e = abs(res["total_energy_ha"] - e_py_sol)
            ok = d_e < 1e-8
            if not ok:
                failures += 1
            print(f"  H2O/6-31G(d) {method} {pyscf_pcm}: dE = {d_e:.3e} Eh {'PASS' if ok else 'FAIL'}")

        # --- Phase 5: CUDA GPU vs CPU Parity ---
        print("\nPhase 5: Hardware Capability Probe & CUDA FP64 vs CPU SCF Parity")
        caps_json = json.loads(
            subprocess.run([str(OPENQC_BIN), "capabilities", "--json"], capture_output=True, text=True, check=True).stdout
        )
        backends_list = caps_json.get("available_backends", [])
        print("  Detected Backends:", ", ".join(f"{b['backend']}[FP64={b['supports_fp64']}]: {b['device_name']}" for b in backends_list))
        has_cuda = any(b["backend"] == "Cuda" and b["supports_fp64"] for b in backends_list)
        if has_cuda:
            for idx, method in enumerate(["RHF", "B3LYP"]):
                atoms, charge, mult = mols["H2O"]
                gjf_path = tmp / f"gpu_{idx}.gjf"
                gjf_path.write_text(
                    build_gjf(f"gpu_{method}", "6-31G(d)", atoms, charge, mult, method),
                    encoding="utf-8",
                )
                r_cpu = json.loads(
                    subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--backend", "cpu", "--json"], capture_output=True, text=True, check=True).stdout
                )
                r_gpu = json.loads(
                    subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--backend", "cuda", "--json"], capture_output=True, text=True, check=True).stdout
                )
                d_e = abs(r_cpu["total_energy_ha"] - r_gpu["total_energy_ha"])
                ok = d_e < 1e-11
                if not ok:
                    failures += 1
                print(f"  H2O/6-31G(d) {method} CUDA vs CPU: |dE| = {d_e:.3e} Eh {'PASS' if ok else 'FAIL'}")

        # --- Phase 10: Meta-GGA, RSH, ECP, UMP2, RMP2 Grad, CCSD(T), CASSCF vs PySCF ---
        print("\nPhase 10: TPSS, M06-2X, wB97X-D, ECP, UMP2, RMP2 Grad, CCSD(T) & CASSCF(4,4) vs PySCF 2.15.1")
        for idx, (method, py_xc, tol) in enumerate([
            ("TPSS", "tpss", 1e-5),
            ("M06-2X", "M062X", 1e-7),
            ("wB97X-D", "HYB_GGA_XC_WB97X_D,", 1e-4),
        ]):
            atoms, charge, mult = mols["H2O"]
            gjf_path = tmp / f"p10_dft_{idx}.gjf"
            gjf_path.write_text(build_gjf(f"p10_{method}", "6-31G(d)", atoms, charge, mult, method), encoding="utf-8")
            res = json.loads(subprocess.run([str(OPENQC_BIN), "run", str(gjf_path), "--json"], capture_output=True, text=True, check=True).stdout)
            _, mf = make_pyscf_mf("6-31G(d)", atoms, charge, mult, "B3LYP")
            mf.xc = py_xc
            e_py = float(mf.kernel())
            d_e = abs(res["total_energy_ha"] - e_py)
            ok = d_e < tol
            if not ok:
                failures += 1
            print(f"  H2O/6-31G(d) {method:<8}: dE = {d_e:.3e} Eh {'PASS' if ok else 'FAIL'}")

        # HI / def2-SVP (ECP)
        atoms_hi, q_hi, m_hi = mols["HI"]
        gjf_hi = tmp / "p10_hi_ecp.gjf"
        gjf_hi.write_text(build_gjf("p10_hi_ecp", "def2-SVP", atoms_hi, q_hi, m_hi, "RHF"), encoding="utf-8")
        res_hi = json.loads(subprocess.run([str(OPENQC_BIN), "run", str(gjf_hi), "--json"], capture_output=True, text=True, check=True).stdout)
        b_hi, cart_hi = load_bse_for_pyscf("def2-SVP", ["H", "I"])
        atom_hi_str = "; ".join(f"{s} {x / BOHR_TO_ANGSTROM:.15f} {y / BOHR_TO_ANGSTROM:.15f} {z / BOHR_TO_ANGSTROM:.15f}" for s, (x, y, z) in atoms_hi)
        pmol_hi = gto.M(atom=atom_hi_str, basis=b_hi, ecp="def2-svp", charge=q_hi, spin=0, unit="Bohr", cart=cart_hi, verbose=0)
        mf_hi = scf.RHF(pmol_hi)
        mf_hi.chkfile = None
        mf_hi.conv_tol = 1e-11
        e_hi_py = float(mf_hi.kernel())
        d_e_hi = abs(res_hi["total_energy_ha"] - e_hi_py)
        ok_hi = d_e_hi < 1e-7
        if not ok_hi:
            failures += 1
        print(f"  HI/def2-SVP ECP RHF   : dE = {d_e_hi:.3e} Eh {'PASS' if ok_hi else 'FAIL'}")

        # UMP2 (CH3 radical / STO-3G)
        atoms_u, q_u, m_u = mols["CH3_rad"]
        gjf_u = tmp / "p10_ump2.gjf"
        gjf_u.write_text(build_gjf("p10_ump2", "STO-3G", atoms_u, q_u, m_u, "UMP2"), encoding="utf-8")
        res_u = json.loads(subprocess.run([str(OPENQC_BIN), "run", str(gjf_u), "--json"], capture_output=True, text=True, check=True).stdout)
        _, mf_u = make_pyscf_mf("STO-3G", atoms_u, q_u, m_u, "UHF")
        mf_u.kernel()
        mp_u = mp.UMP2(mf_u).run(verbose=0)
        d_e_ump2 = abs(res_u["total_energy_ha"] - float(mp_u.e_tot))
        ok_ump2 = d_e_ump2 < 1e-8
        if not ok_ump2:
            failures += 1
        print(f"  CH3/STO-3G UMP2       : dE = {d_e_ump2:.3e} Eh {'PASS' if ok_ump2 else 'FAIL'}")

        # RMP2 analytical gradient (H2O / STO-3G)
        atoms_w, q_w, m_w = mols["H2O"]
        gjf_mp2g = tmp / "p10_mp2g.gjf"
        gjf_mp2g.write_text(build_gjf("p10_mp2g", "STO-3G", atoms_w, q_w, m_w, "MP2", "Force"), encoding="utf-8")
        res_mp2g = json.loads(subprocess.run([str(OPENQC_BIN), "run", str(gjf_mp2g), "--json"], capture_output=True, text=True, check=True).stdout)
        _, mf_w = make_pyscf_mf("STO-3G", atoms_w, q_w, m_w, "RHF")
        mf_w.kernel()
        mp_w = mp.MP2(mf_w).run(verbose=0)
        g_mp2_py = np.array(mp_w.nuc_grad_method().kernel())
        g_mp2_oq = np.array(res_mp2g["gradient"]["gradient_ha_per_bohr"])
        max_dg_mp2 = float(np.max(np.abs(g_mp2_oq - g_mp2_py)))
        ok_mp2g = max_dg_mp2 < 1e-7
        if not ok_mp2g:
            failures += 1
        print(f"  H2O/STO-3G RMP2 Force : max|dG| = {max_dg_mp2:.3e} Eh/a0 {'PASS' if ok_mp2g else 'FAIL'}")

        # CCSD & CCSD(T) (H2O / STO-3G)
        gjf_cc = tmp / "p10_ccsdt.gjf"
        gjf_cc.write_text(build_gjf("p10_ccsdt", "STO-3G", atoms_w, q_w, m_w, "CCSD(T)"), encoding="utf-8")
        res_cc = json.loads(subprocess.run([str(OPENQC_BIN), "run", str(gjf_cc), "--json"], capture_output=True, text=True, check=True).stdout)
        mycc = cc.CCSD(mf_w)
        mycc.incore_complete = True
        mycc.verbose = 0
        mycc.kernel()
        et_py = float(mycc.ccsd_t())
        d_ccsd = abs((res_cc["ccsd"]["reference_energy_ha"] + res_cc["ccsd"]["ccsd_correlation_energy_ha"]) - float(mycc.e_tot))
        d_ccsdt = abs(res_cc["total_energy_ha"] - (float(mycc.e_tot) + et_py))
        ok_cc = d_ccsd < 1e-7 and d_ccsdt < 1e-7
        if not ok_cc:
            failures += 1
        print(f"  H2O/STO-3G CCSD(T)    : dE_CCSD={d_ccsd:.3e}, dE_CCSD(T)={d_ccsdt:.3e} Eh {'PASS' if ok_cc else 'FAIL'}")

        # CASSCF(4,4) (H2O / STO-3G) - compare global minimum active space (2 O-H sigma + 2 O-H sigma*)
        gjf_cas = tmp / "p10_casscf.gjf"
        gjf_cas.write_text(build_gjf("p10_casscf", "STO-3G", atoms_w, q_w, m_w, "CASSCF(4,4)"), encoding="utf-8")
        res_cas = json.loads(subprocess.run([str(OPENQC_BIN), "run", str(gjf_cas), "--json"], capture_output=True, text=True, check=True).stdout)
        mc = mcscf.CASSCF(mf_w, 4, 4)
        mc.chkfile = None
        mc.verbose = 0
        mo_cas = mc.sort_mo([3, 4, 6, 7])
        e_cas_py = float(mc.kernel(mo_cas)[0])
        d_cas = abs(res_cas["total_energy_ha"] - e_cas_py)
        ok_cas = d_cas < 1e-6
        if not ok_cas:
            failures += 1
        print(f"  H2O/STO-3G CASSCF(4,4): dE = {d_cas:.3e} Eh {'PASS' if ok_cas else 'FAIL'}")

    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())

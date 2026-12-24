"""Pure-Python Basis Set Exchange (BSE) JSON to PySCF basis/ECP converter.

PySCF internal ECP layout (per PySCF `gto.basis.parse_ecp` / `_ecp` convention):
  `ecp_dict[symbol] = [n_core_electrons, [[am, [terms_r^-2, terms_r^-1, terms_r^0, ...]], ...]]`
where:
  - `am = -1` denotes the local channel (U_L), and `am = 0, 1, 2, ...` denote
    semilocal channels (U_l - U_L).
  - Within each channel, list index `idx = r_exponent + 2` holds `[exponent, coefficient]`
    pairs for `r^(idx - 2)` (i.e. `idx=0` -> `r^-2`, `idx=1` -> `r^-1`, `idx=2` -> `r^0`),
    with empty lists `[]` preserved for any missing intermediate powers.
"""

from __future__ import annotations

import json
from pathlib import Path

_SYMBOLS = [
    "H", "He",
    "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
    "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I", "Xe",
]
ELEMENT_Z_MAP = {sym: str(z) for z, sym in enumerate(_SYMBOLS, start=1)}


def bse_ecp_element_to_pyscf(el: dict) -> list | None:
    """Convert a single BSE element dict's `ecp_potentials` to PySCF `[nelec, channels]`."""
    pots = el.get("ecp_potentials")
    if not pots:
        return None
    ecp_terms = []
    for pot in sorted(pots, key=lambda p: int(p["angular_momentum"][0])):
        am = int(pot["angular_momentum"][0])
        r_exps = [int(r) for r in pot["r_exponents"]]
        g_exps = [float(x) for x in pot["gaussian_exponents"]]
        coeffs = [float(x) for x in pot["coefficients"][0]]
        if not (len(r_exps) == len(g_exps) == len(coeffs)):
            raise ValueError(
                f"ECP channel am={am} length mismatch: "
                f"r_exponents={len(r_exps)}, gaussian_exponents={len(g_exps)}, coefficients={len(coeffs)}"
            )
        by_idx: dict[int, list[list[float]]] = {}
        for re, ge, c in zip(r_exps, g_exps, coeffs):
            idx = re + 2
            if idx < 0:
                raise ValueError(f"Unsupported BSE r_exponent={re} (< -2) in ECP channel am={am}")
            by_idx.setdefault(idx, []).append([ge, c])
        max_idx = max(by_idx) if by_idx else -1
        power_lists = [by_idx.get(idx, []) for idx in range(max_idx + 1)]
        ecp_terms.append([am, power_lists])
    return [int(el["ecp_electrons"]), ecp_terms]


def pyscf_ecp_to_param_table(nelec_core: int, blocks: list, atom_index: int = 0) -> dict:
    """Convert PySCF `[nelec, blocks]` ECP representation back to a flat parameter table."""
    channels = []
    for blk in sorted(blocks, key=lambda b: int(b[0])):
        ang_l = int(blk[0])
        terms = []
        for r_idx, pairs in enumerate(blk[1]):
            r_power = r_idx - 2
            for exp_v, coef_v in pairs:
                terms.append(
                    {
                        "r_power": r_power,
                        "exponent": float(exp_v),
                        "coefficient": float(coef_v),
                    }
                )
        channels.append({"angular_momentum": ang_l, "terms": terms})
    return {
        "atom_index": atom_index,
        "n_core_electrons": int(nelec_core),
        "channels": channels,
    }


def load_bse_for_pyscf(
    basis_name: str,
    symbols: list[str],
    bse_dir: Path,
    basis_file_map: dict[str, str],
) -> tuple[dict, dict]:
    """Load basis shells and ECPs from BSE JSON in PySCF's internal dict format."""
    bfile = bse_dir / basis_file_map[basis_name]
    raw = json.loads(bfile.read_text(encoding="utf-8"))
    basis_dict: dict[str, object] = {}
    ecp_dict: dict[str, object] = {}
    for sym in sorted(set(symbols)):
        el = raw["elements"][ELEMENT_Z_MAP[sym]]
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
        ecp_entry = bse_ecp_element_to_pyscf(el)
        if ecp_entry is not None:
            ecp_dict[sym] = ecp_entry
    return basis_dict, ecp_dict

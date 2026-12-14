"""Unit tests for pure-Python BSE-to-PySCF ECP conversion (no PySCF required)."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

VALIDATION_DIR = Path(__file__).resolve().parent
REPO_ROOT = VALIDATION_DIR.parent
if str(VALIDATION_DIR) not in sys.path:
    sys.path.insert(0, str(VALIDATION_DIR))

from bse_to_pyscf import bse_ecp_element_to_pyscf, pyscf_ecp_to_param_table  # noqa: E402


class TestBseToPyscfEcp(unittest.TestCase):
    def test_fabricated_bse_ecp_keeps_empty_powers_and_orders_channels(self) -> None:
        # Channels intentionally out of order, with missing intermediate power r^-1 (idx=1).
        fab = {
            "ecp_electrons": 10,
            "ecp_potentials": [
                {
                    "angular_momentum": [1],
                    "r_exponents": [0],
                    "gaussian_exponents": ["2.5"],
                    "coefficients": [["-4.0"]],
                },
                {
                    "angular_momentum": [-1],
                    "r_exponents": [-2, 1],
                    "gaussian_exponents": ["1.25", "0.75"],
                    "coefficients": [["3.5", "-1.5"]],
                },
            ],
        }
        res = bse_ecp_element_to_pyscf(fab)
        self.assertIsNotNone(res)
        nelec, channels = res
        self.assertEqual(nelec, 10)
        self.assertEqual([c[0] for c in channels], [-1, 1])

        # Local channel (-1): idx 0 (r^-2), idx 1 (r^-1 empty), idx 2 (r^0 empty), idx 3 (r^1)
        self.assertEqual(channels[0][1], [[[1.25, 3.5]], [], [], [[0.75, -1.5]]])
        # p channel (1): idx 0 (r^-2 empty), idx 1 (r^-1 empty), idx 2 (r^0)
        self.assertEqual(channels[1][1], [[], [], [[2.5, -4.0]]])

        # Round-trip back to flat parameter table
        table = pyscf_ecp_to_param_table(nelec, channels)
        self.assertEqual(table["n_core_electrons"], 10)
        self.assertEqual(
            table["channels"],
            [
                {
                    "angular_momentum": -1,
                    "terms": [
                        {"r_power": -2, "exponent": 1.25, "coefficient": 3.5},
                        {"r_power": 1, "exponent": 0.75, "coefficient": -1.5},
                    ],
                },
                {
                    "angular_momentum": 1,
                    "terms": [
                        {"r_power": 0, "exponent": 2.5, "coefficient": -4.0},
                    ],
                },
            ],
        )

    def test_iodine_lanl2dz_term_counts_and_exact_roundtrip(self) -> None:
        lanl2dz_path = REPO_ROOT / "crates" / "basis-sets" / "data" / "lanl2dz.json"
        raw = json.loads(lanl2dz_path.read_text(encoding="utf-8"))
        el = raw["elements"]["53"]

        res = bse_ecp_element_to_pyscf(el)
        self.assertIsNotNone(res)
        nelec, channels = res
        self.assertEqual(nelec, 46)
        self.assertEqual([c[0] for c in channels], [-1, 0, 1, 2])

        # Each channel (local=-1, s=0, p=1, d=2) has 1 term at r^-2, 1 at r^-1, 3 at r^0.
        for am, power_lists in channels:
            self.assertEqual(
                [len(p) for p in power_lists],
                [1, 1, 3],
                f"unexpected term counts per power for channel am={am}",
            )

        # Round-trip back and verify every exponent and coefficient matches the raw JSON.
        table = pyscf_ecp_to_param_table(nelec, channels)
        self.assertEqual(table["n_core_electrons"], 46)
        raw_by_am = {int(p["angular_momentum"][0]): p for p in el["ecp_potentials"]}
        for ch in table["channels"]:
            am = ch["angular_momentum"]
            raw_pot = raw_by_am[am]
            expected_terms = sorted(
                zip(
                    [int(r) for r in raw_pot["r_exponents"]],
                    [float(x) for x in raw_pot["gaussian_exponents"]],
                    [float(x) for x in raw_pot["coefficients"][0]],
                ),
                key=lambda t: t[0],
            )
            actual_terms = [(t["r_power"], t["exponent"], t["coefficient"]) for t in ch["terms"]]
            self.assertEqual(len(actual_terms), len(expected_terms))
            for (ar, ae, ac), (er, ee, ec) in zip(actual_terms, expected_terms):
                self.assertEqual(ar, er)
                self.assertEqual(ae, ee)
                self.assertEqual(ac, ec)


if __name__ == "__main__":
    unittest.main()

"""ctypes integration tests for OpenQC (`openqc-capi` cdylib)."""

from __future__ import annotations

import pathlib
import sys
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import openqc  # noqa: E402


class TestOpenQCCAPI(unittest.TestCase):
    def test_version_and_capabilities(self) -> None:
        v = openqc.version()
        self.assertRegex(v, r"^\d+\.\d+\.\d+")
        caps = openqc.capabilities()
        self.assertEqual(caps["engine"], "OpenQC")
        self.assertEqual(caps["schema_versions"]["results_schema"], 2)

    def test_energy_gradient_and_qcschema_roundtrip(self) -> None:
        e = openqc.energy(["H", "H"], [0.0, 0.0, 0.0, 0.0, 0.0, 1.4], method="HF", basis="STO-3G")
        self.assertAlmostEqual(e, -1.116759, places=3)

        g = openqc.gradient(["H", "H"], [0.0, 0.0, 0.0, 0.0, 0.0, 1.4], method="HF", basis="STO-3G")
        self.assertEqual(len(g), 6)
        self.assertAlmostEqual(g[2], -g[5], places=8)

        bad = openqc.run_qcschema(
            {
                "schema_name": "qcschema_input",
                "schema_version": 1,
                "driver": "unsupported_driver",
                "model": {"method": "HF", "basis": "STO-3G"},
                "molecule": {
                    "symbols": ["H", "H"],
                    "geometry": [0.0, 0.0, 0.0, 0.0, 0.0, 1.4],
                    "molecular_charge": 0.0,
                    "molecular_multiplicity": 1,
                },
            }
        )
        self.assertFalse(bad["success"])
        self.assertIn("error", bad)


if __name__ == "__main__":
    unittest.main()

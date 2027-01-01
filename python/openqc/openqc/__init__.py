"""Zero-dependency ctypes Python wrapper for OpenQC's C ABI library (`openqc-capi`)."""

from __future__ import annotations

import ctypes
import json
import os
import pathlib
import sys
from typing import Any

_LIB_NAMES = (
    ("openqc_capi.dll",)
    if sys.platform == "win32"
    else ("libopenqc_capi.dylib",)
    if sys.platform == "darwin"
    else ("libopenqc_capi.so",)
)


def _find_library(explicit_path: str | os.PathLike[str] | None = None) -> pathlib.Path:
    if explicit_path is not None:
        return pathlib.Path(explicit_path)
    env_p = os.environ.get("OPENQC_CAPI_LIB")
    if env_p:
        return pathlib.Path(env_p)
    repo_root = pathlib.Path(__file__).resolve().parents[3]
    candidates: list[pathlib.Path] = []
    for name in _LIB_NAMES:
        candidates.append(pathlib.Path(__file__).resolve().parent / name)
        candidates.append(repo_root / "target" / "release" / name)
        candidates.append(repo_root / "target" / "debug" / name)
    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"openqc-capi shared library not found; build with `cargo build --release -p openqc-capi` "
        f"or set OPENQC_CAPI_LIB (searched: {[str(c) for c in candidates]})"
    )


class OpenQCLib:
    """Thin ctypes handle around `openqc_capi`."""

    def __init__(self, lib_path: str | os.PathLike[str] | None = None) -> None:
        self.path = _find_library(lib_path)
        self._lib = ctypes.CDLL(str(self.path))
        self._lib.openqc_version.restype = ctypes.c_void_p
        self._lib.openqc_version.argtypes = []
        self._lib.openqc_capabilities.restype = ctypes.c_void_p
        self._lib.openqc_capabilities.argtypes = []
        self._lib.openqc_run_json.restype = ctypes.c_void_p
        self._lib.openqc_run_json.argtypes = [ctypes.c_char_p]
        self._lib.openqc_free_string.restype = None
        self._lib.openqc_free_string.argtypes = [ctypes.c_void_p]

    def _take(self, ptr: int | None) -> str:
        if not ptr:
            raise RuntimeError("openqc-capi returned a NULL pointer")
        try:
            return ctypes.string_at(ptr).decode("utf-8")
        finally:
            self._lib.openqc_free_string(ptr)

    def version(self) -> str:
        return self._take(self._lib.openqc_version())

    def capabilities(self) -> dict[str, Any]:
        return json.loads(self._take(self._lib.openqc_capabilities()))

    def run_qcschema(self, atomic_input: dict[str, Any]) -> dict[str, Any]:
        payload = json.dumps(atomic_input).encode("utf-8")
        return json.loads(self._take(self._lib.openqc_run_json(payload)))


_DEFAULT: OpenQCLib | None = None


def _default() -> OpenQCLib:
    global _DEFAULT
    if _DEFAULT is None:
        _DEFAULT = OpenQCLib()
    return _DEFAULT


def version() -> str:
    return _default().version()


def capabilities() -> dict[str, Any]:
    return _default().capabilities()


def run_qcschema(atomic_input: dict[str, Any]) -> dict[str, Any]:
    return _default().run_qcschema(atomic_input)


def energy(
    symbols: list[str],
    geometry_bohr: list[float],
    method: str = "HF",
    basis: str = "STO-3G",
    charge: float = 0.0,
    multiplicity: int = 1,
    keywords: dict[str, Any] | None = None,
) -> float:
    res = run_qcschema(
        {
            "schema_name": "qcschema_input",
            "schema_version": 1,
            "driver": "energy",
            "model": {"method": method, "basis": basis},
            "molecule": {
                "symbols": symbols,
                "geometry": geometry_bohr,
                "molecular_charge": charge,
                "molecular_multiplicity": multiplicity,
            },
            "keywords": keywords or {},
        }
    )
    if not res.get("success"):
        raise RuntimeError(res.get("error", {}).get("error_message", "OpenQC failed"))
    return float(res["return_result"])


def gradient(
    symbols: list[str],
    geometry_bohr: list[float],
    method: str = "HF",
    basis: str = "STO-3G",
    charge: float = 0.0,
    multiplicity: int = 1,
    keywords: dict[str, Any] | None = None,
) -> list[float]:
    res = run_qcschema(
        {
            "schema_name": "qcschema_input",
            "schema_version": 1,
            "driver": "gradient",
            "model": {"method": method, "basis": basis},
            "molecule": {
                "symbols": symbols,
                "geometry": geometry_bohr,
                "molecular_charge": charge,
                "molecular_multiplicity": multiplicity,
            },
            "keywords": keywords or {},
        }
    )
    if not res.get("success"):
        raise RuntimeError(res.get("error", {}).get("error_message", "OpenQC failed"))
    return [float(x) for x in res["return_result"]]

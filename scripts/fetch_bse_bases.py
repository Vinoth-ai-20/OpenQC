#!/usr/bin/env python3
"""Fetch standard basis sets for H-Kr (Z=1..36) from the MolSSI Basis Set Exchange REST API.

Never types or modifies contraction exponents/coefficients by hand.
Records retrieval_date, basis name, family, and per-element references from BSE.
"""

from __future__ import annotations

import datetime as dt
import json
import pathlib
import sys
import urllib.error
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "crates" / "basis-sets" / "data"

# (canonical_name, bse_api_name, local_filename, family)
BASIS_SPECS: list[tuple[str, str, str, str]] = [
    ("6-31+G(d,p)", "6-31+g_st__st_", "6-31+gdp.json", "pople"),
    ("6-31++G(d,p)", "6-31++g_st__st_", "6-31++gdp.json", "pople"),
    ("6-311+G(d,p)", "6-311+g_st__st_", "6-311+gdp.json", "pople"),
    ("6-311++G(d,p)", "6-311++g_st__st_", "6-311++gdp.json", "pople"),
    ("def2-SVPD", "def2-svpd", "def2-svpd.json", "ahlrichs"),
    ("def2-TZVP", "def2-tzvp", "def2-tzvp.json", "ahlrichs"),
    ("def2-TZVPP", "def2-tzvpp", "def2-tzvpp.json", "ahlrichs"),
    ("def2-TZVPD", "def2-tzvpd", "def2-tzvpd.json", "ahlrichs"),
    ("cc-pVTZ", "cc-pvtz", "cc-pvtz.json", "dunning"),
    ("aug-cc-pVTZ", "aug-cc-pvtz", "aug-cc-pvtz.json", "dunning"),
    ("6-311G(2df,2pd)", "6-311g(2df,2pd)", "6-311g_2df_2pd.json", "pople"),
]


def fetch_basis(bse_name: str, elements: str = "1-36") -> dict:
    encoded = urllib.parse.quote(bse_name, safe="")
    url = f"https://www.basissetexchange.org/api/basis/{encoded}/format/json/?elements={elements}"
    req = urllib.request.Request(url, headers={"User-Agent": "OpenQC-basis-fetcher/0.2"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        return json.loads(resp.read().decode("utf-8"))


def main() -> int:
    today = dt.date.today().isoformat()
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    ok = 0
    for canon, bse_name, filename, family in BASIS_SPECS:
        out = DATA_DIR / filename
        try:
            data = fetch_basis(bse_name, "1-36")
        except urllib.error.HTTPError as exc:
            print(f"SKIP {canon}: HTTP {exc.code} for elements=1-36 ({exc.reason})", file=sys.stderr)
            try:
                # Some Pople sets stop below Z=36; fetch full set and filter to 1..36.
                data = fetch_basis(bse_name, "")
                elems = {k: v for k, v in data.get("elements", {}).items() if 1 <= int(k) <= 36}
                data["elements"] = elems
            except Exception as exc2:
                print(f"FAIL {canon}: {exc2}", file=sys.stderr)
                return 1
        data["openqc_metadata"] = {
            "source": "MolSSI Basis Set Exchange REST API",
            "retrieval_date": today,
            "canonical_name": canon,
            "family": family,
            "element_range_requested": "1-36",
        }
        out.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8", newline="\n")
        els = sorted(int(k) for k in data.get("elements", {}).keys())
        max_l = 0
        for el in data.get("elements", {}).values():
            for sh in el.get("electron_shells", []):
                max_l = max(max_l, max(sh.get("angular_momentum", [0])))
        print(f"OK   {canon:<18} -> {filename:<22} Z={els[0]}..{els[-1]} ({len(els):>2} els) max_L={max_l}")
        ok += 1
    print(f"\nFetched {ok}/{len(BASIS_SPECS)} basis sets.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

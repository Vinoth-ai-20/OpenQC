"""Download auxiliary basis sets (H-Kr) from the Basis Set Exchange into tools/bse_cache."""
import json
import pathlib
import urllib.request

BASE = "https://www.basissetexchange.org/api"
OUT = pathlib.Path(__file__).resolve().parent.parent / "tools" / "bse_cache"
OUT.mkdir(parents=True, exist_ok=True)


def get(url):
    with urllib.request.urlopen(url, timeout=120) as r:
        return r.read().decode("utf-8")


meta = json.loads(get(f"{BASE}/metadata/"))
aux = {k: v for k, v in meta.items() if v.get("role") in ("jkfit", "rifit", "jfit", "ri", "jk")}
(OUT / "metadata_aux.json").write_text(json.dumps(aux, indent=1), encoding="utf-8")
print(f"{len(aux)} auxiliary sets listed in BSE metadata")

wanted = [
    "def2-universal-jkfit",
    "cc-pvdz-jkfit",
    "cc-pvtz-jkfit",
    "cc-pvqz-jkfit",
    "aug-cc-pvdz-jkfit",
    "aug-cc-pvtz-jkfit",
    "def2-svp-rifit",
    "def2-tzvp-rifit",
    "def2-tzvpp-rifit",
    "def2-qzvp-rifit",
    "cc-pvdz-ri",
    "cc-pvtz-ri",
    "cc-pvqz-ri",
    "aug-cc-pvdz-ri",
    "aug-cc-pvtz-ri",
]
failed = []
for name in wanted:
    try:
        data = get(f"{BASE}/basis/{name}/format/json/?elements=1-36")
        refs = get(f"{BASE}/references/{name}/format/txt/?elements=1-36")
        (OUT / f"{name}.json").write_text(data, encoding="utf-8")
        (OUT / f"{name}.references.txt").write_text(refs, encoding="utf-8")
        print("ok     ", name)
    except Exception as exc:  # report, do not stop
        failed.append(name)
        print("FAILED ", name, exc)
if failed:
    print("\nNames not found; available auxiliary names:")
    print(", ".join(sorted(aux)))

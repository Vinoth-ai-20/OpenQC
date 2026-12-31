#!/usr/bin/env python3
"""Generate dilute (8.0 A) and dense (4.5 A) glycine clusters (2, 4, 6 monomers)."""

from __future__ import annotations

import math
from pathlib import Path

MOL_DIR = Path(__file__).resolve().parent / "molecules"
SRC_XYZ = MOL_DIR / "glycine.xyz"


def load_xyz(path: Path) -> list[tuple[str, float, float, float]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    atoms = []
    for ln in lines[2 : 2 + n]:
        sym, x, y, z = ln.split()[:4]
        atoms.append((sym, float(x), float(y), float(z)))
    return atoms


def min_inter_monomer_dist(
    monomer: list[tuple[str, float, float, float]],
    offsets: list[tuple[float, float, float]],
) -> float:
    best = math.inf
    for i in range(len(offsets)):
        ox1, oy1, oz1 = offsets[i]
        for j in range(i + 1, len(offsets)):
            ox2, oy2, oz2 = offsets[j]
            for _, x1, y1, z1 in monomer:
                for _, x2, y2, z2 in monomer:
                    d = math.dist(
                        (x1 + ox1, y1 + oy1, z1 + oz1),
                        (x2 + ox2, y2 + oy2, z2 + oz2),
                    )
                    if d < best:
                        best = d
    return best


def write_cluster(
    path: Path,
    title: str,
    monomer: list[tuple[str, float, float, float]],
    offsets: list[tuple[float, float, float]],
) -> None:
    lines = [str(len(monomer) * len(offsets)), title]
    for ox, oy, oz in offsets:
        for sym, x, y, z in monomer:
            lines.append(f"  {sym:<2s} {x + ox:12.6f} {y + oy:12.6f} {z + oz:12.6f}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    monomer = load_xyz(SRC_XYZ)
    # Grid placements using (x, y, z) translation vectors so 4.5 A spacing stays >= 1.5 A apart.
    # Monomer span is ~5.2 A in X, ~1.8 A in Y, ~1.8 A in Z, so 3D lattices along Y/Z and X (9.0 A) keep dmin >= 1.5 A.
    for label, spacing in [("dilute", 8.0), ("dense", 4.5)]:
        configs = [
            (2, [(0, 0, 0), (0, 1, 0)]),
            (4, [(0, 0, 0), (0, 1, 0), (0, 2, 0), (0, 3, 0)]),
            (6, [(0, 0, 0), (0, 1, 0), (0, 2, 0), (0, 3, 0), (0, 4, 0), (0, 5, 0)]),
        ]
        if label == "dense":
            # Compact 2x4 and 3x4 layers in (Y, Z) (plus X=2*spacing=9.0 A if needed) for realistic 3D scaling
            configs.extend([
                (8, [(0, iy, iz) for iz in range(2) for iy in range(4)]),
                (12, [(0, iy, iz) for iz in range(3) for iy in range(4)]),
            ])
        for n_mon, grid in configs:
            offsets = [(ix * (2.0 * spacing), iy * spacing, iz * spacing) for (ix, iy, iz) in grid]
            dmin = min_inter_monomer_dist(monomer, offsets)
            assert dmin >= 1.5, f"{label}_{n_mon}: min inter-monomer dist {dmin:.3f} A < 1.5 A"
            out = MOL_DIR / f"glycine_{label}_{n_mon}.xyz"
            write_cluster(out, f"Glycine {label} {n_mon}-mer (spacing={spacing} A, dmin={dmin:.3f} A)", monomer, offsets)
            print(f"Wrote {out.name}: {len(monomer) * n_mon} atoms, dmin={dmin:.3f} A")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

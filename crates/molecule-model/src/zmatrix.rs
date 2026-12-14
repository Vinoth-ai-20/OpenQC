//! Coordinate conversion & `NewZMat` utilities:
//! Cartesian <-> Internal Z-Matrix, `.xyz`, and `.pdb` conversions.

use std::collections::HashMap;
use std::fmt::Write as _;

use quantum_types::constants::BOHR_TO_ANGSTROM;
use quantum_types::{Charge, Element, EngineError, Result, SpinMultiplicity};

use crate::{Atom, Molecule};

/// Convert a Cartesian [`Molecule`] into a Gaussian-style internal Z-matrix (Angstroms & degrees).
#[must_use]
pub fn cartesian_to_zmatrix(mol: &Molecule) -> String {
    let mut out = String::new();
    let coords: Vec<[f64; 3]> = mol
        .atoms
        .iter()
        .map(|a| {
            [
                a.position_bohr.0[0] * BOHR_TO_ANGSTROM,
                a.position_bohr.0[1] * BOHR_TO_ANGSTROM,
                a.position_bohr.0[2] * BOHR_TO_ANGSTROM,
            ]
        })
        .collect();
    let mut vars = Vec::new();

    for (i, atom) in mol.atoms.iter().enumerate() {
        let sym = atom.element.symbol;
        match i {
            0 => {
                let _ = writeln!(out, "{sym}");
            }
            1 => {
                let r = dist(&coords[1], &coords[0]);
                let r_name = "r2_1".to_string();
                vars.push((r_name.clone(), r));
                let _ = writeln!(out, "{sym:<2}   1  {r_name}");
            }
            2 => {
                let a_idx = nearest_atom(&coords, i, 2);
                let b_idx = if a_idx == 0 { 1 } else { 0 };
                let r = dist(&coords[2], &coords[a_idx]);
                let ang = angle_deg(&coords[2], &coords[a_idx], &coords[b_idx]);
                let rn = format!("r3_{}", a_idx + 1);
                let an = format!("a3_{}_{}", a_idx + 1, b_idx + 1);
                vars.push((rn.clone(), r));
                vars.push((an.clone(), ang));
                let _ = writeln!(
                    out,
                    "{sym:<2}   {}  {rn:<8}  {}  {an}",
                    a_idx + 1,
                    b_idx + 1
                );
            }
            _ => {
                let a_idx = nearest_atom(&coords, i, i);
                let mut candidates: Vec<usize> = (0..i).filter(|&k| k != a_idx).collect();
                candidates.sort_by(|&u, &v| {
                    dist(&coords[u], &coords[a_idx])
                        .partial_cmp(&dist(&coords[v], &coords[a_idx]))
                        .unwrap_or(std::cmp::Ordering::Equal)
                });
                let b_idx = candidates[0];
                let c_idx = candidates[1];
                let r = dist(&coords[i], &coords[a_idx]);
                let ang = angle_deg(&coords[i], &coords[a_idx], &coords[b_idx]);
                let dih = dihedral_deg(&coords[i], &coords[a_idx], &coords[b_idx], &coords[c_idx]);
                let n = i + 1;
                let rn = format!("r{n}");
                let an = format!("a{n}");
                let dn = format!("d{n}");
                vars.push((rn.clone(), r));
                vars.push((an.clone(), ang));
                vars.push((dn.clone(), dih));
                let _ = writeln!(
                    out,
                    "{sym:<2}   {:>2}  {rn:<8}  {:>2}  {an:<8}  {:>2}  {dn}",
                    a_idx + 1,
                    b_idx + 1,
                    c_idx + 1
                );
            }
        }
    }

    if !vars.is_empty() {
        out.push('\n');
        for (name, val) in vars {
            let _ = writeln!(out, "{name:<12}= {val:12.6}");
        }
    }
    out
}

/// Convert a Gaussian-style Z-matrix block (with optional trailing variable assignments)
/// into a Cartesian [`Molecule`].
pub fn zmatrix_to_cartesian(
    zmat_text: &str,
    name: impl Into<String>,
    charge: Charge,
    multiplicity: SpinMultiplicity,
) -> Result<Molecule> {
    let mut z_lines = Vec::new();
    let mut vars = HashMap::<String, f64>::new();
    let mut in_vars = false;

    for raw in zmat_text.lines() {
        let t = raw.trim();
        if t.is_empty() {
            if !z_lines.is_empty() {
                in_vars = true;
            }
            continue;
        }
        if t.eq_ignore_ascii_case("variables:") || t.eq_ignore_ascii_case("constants:") {
            in_vars = true;
            continue;
        }
        if in_vars || t.contains('=') {
            let normalized = t.replace('=', " ");
            let parts: Vec<&str> = normalized.split_whitespace().collect();
            if parts.len() >= 2 {
                let key = parts[0].to_ascii_lowercase();
                let val: f64 = parts[1].parse().map_err(|_| {
                    EngineError::InvalidGeometry(format!("bad Z-matrix variable value in '{raw}'"))
                })?;
                vars.insert(key, val);
                continue;
            }
        }
        z_lines.push(t);
    }

    if z_lines.is_empty() {
        return Err(EngineError::InvalidGeometry("empty Z-matrix block".into()));
    }

    let resolve_val = |tok: &str| -> Result<f64> {
        if let Ok(v) = tok.parse::<f64>() {
            return Ok(v);
        }
        let (neg, key) = if let Some(rest) = tok.strip_prefix('-') {
            (true, rest.to_ascii_lowercase())
        } else {
            (false, tok.to_ascii_lowercase())
        };
        let v = vars.get(&key).copied().ok_or_else(|| {
            EngineError::InvalidGeometry(format!("undefined Z-matrix variable '{tok}'"))
        })?;
        Ok(if neg { -v } else { v })
    };

    let parse_ref = |tok: &str, cur_idx: usize| -> Result<usize> {
        let one_based: usize = tok.parse().map_err(|_| {
            EngineError::InvalidGeometry(format!("invalid Z-matrix atom index '{tok}'"))
        })?;
        if one_based == 0 || one_based > cur_idx {
            return Err(EngineError::InvalidGeometry(format!(
                "Z-matrix atom reference {one_based} out of range for atom {}",
                cur_idx + 1
            )));
        }
        Ok(one_based - 1)
    };

    let mut coords: Vec<[f64; 3]> = Vec::with_capacity(z_lines.len());
    let mut atoms: Vec<Atom> = Vec::with_capacity(z_lines.len());

    for (idx, line) in z_lines.iter().enumerate() {
        let parts: Vec<&str> = line.split_whitespace().collect();
        let sym = parts[0].split(['(', '-', '=']).next().unwrap_or(parts[0]);
        let el = Element::from_symbol(sym)?;

        let pos = match idx {
            0 => [0.0, 0.0, 0.0],
            1 => {
                if parts.len() < 3 {
                    return Err(EngineError::InvalidGeometry(format!(
                        "atom 2 Z-matrix line requires bond ref and distance: '{line}'"
                    )));
                }
                let _r_ref = parse_ref(parts[1], idx)?;
                let r = resolve_val(parts[2])?;
                [0.0, 0.0, r]
            }
            2 => {
                if parts.len() < 5 {
                    return Err(EngineError::InvalidGeometry(format!(
                        "atom 3 Z-matrix line requires bond + angle: '{line}'"
                    )));
                }
                let ref_a = parse_ref(parts[1], idx)?;
                let r = resolve_val(parts[2])?;
                let ref_b = parse_ref(parts[3], idx)?;
                let ang_rad = resolve_val(parts[4])?.to_radians();
                if ref_a == ref_b {
                    return Err(EngineError::InvalidGeometry(
                        "duplicate Z-matrix atom reference".into(),
                    ));
                }
                let pa = coords[ref_a];
                let pb = coords[ref_b];
                let ba = normalize(sub(pb, pa));
                let sin_a = ang_rad.sin();
                let cos_a = ang_rad.cos();
                let dir = if ba[2].abs() > 0.9 {
                    [sin_a, 0.0, ba[2].signum() * cos_a]
                } else {
                    let perp = normalize(cross(ba, [0.0, 0.0, 1.0]));
                    add(scale(ba, cos_a), scale(perp, sin_a))
                };
                add(pa, scale(dir, r))
            }
            _ => {
                if parts.len() < 7 {
                    return Err(EngineError::InvalidGeometry(format!(
                        "atom {} Z-matrix line requires bond + angle + dihedral: '{line}'",
                        idx + 1
                    )));
                }
                let ref_a = parse_ref(parts[1], idx)?;
                let r = resolve_val(parts[2])?;
                let ref_b = parse_ref(parts[3], idx)?;
                let ang_rad = resolve_val(parts[4])?.to_radians();
                let ref_c = parse_ref(parts[5], idx)?;
                let dih_rad = resolve_val(parts[6])?.to_radians();
                if ref_a == ref_b || ref_a == ref_c || ref_b == ref_c {
                    return Err(EngineError::InvalidGeometry(
                        "duplicate Z-matrix atom reference".into(),
                    ));
                }
                place_nerf(
                    coords[ref_c],
                    coords[ref_b],
                    coords[ref_a],
                    r,
                    ang_rad,
                    dih_rad,
                )
            }
        };

        coords.push(pos);
        atoms.push(Atom::from_angstrom(el, pos));
    }

    Molecule::new(name, atoms, charge, multiplicity)
}

/// Format a [`Molecule`] as a standard `.xyz` string (Angstroms).
#[must_use]
pub fn molecule_to_xyz(mol: &Molecule) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "{}", mol.atoms.len());
    let _ = writeln!(out, "{}", mol.name);
    for a in &mol.atoms {
        let [x, y, z] = a.position_bohr.0;
        let _ = writeln!(
            out,
            "{:<2} {:14.8} {:14.8} {:14.8}",
            a.element.symbol,
            x * BOHR_TO_ANGSTROM,
            y * BOHR_TO_ANGSTROM,
            z * BOHR_TO_ANGSTROM
        );
    }
    out
}

/// Format a [`Molecule`] as a clean standard `.pdb` coordinate block.
#[must_use]
pub fn molecule_to_pdb(mol: &Molecule) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "TITLE     {}", mol.name);
    for (idx, a) in mol.atoms.iter().enumerate() {
        let [x, y, z] = a.position_bohr.0;
        let _ = writeln!(
            out,
            "HETATM{:5} {:<4} MOL A   1    {:8.3}{:8.3}{:8.3}  1.00  0.00          {:>2}",
            idx + 1,
            a.element.symbol,
            x * BOHR_TO_ANGSTROM,
            y * BOHR_TO_ANGSTROM,
            z * BOHR_TO_ANGSTROM,
            a.element.symbol
        );
    }
    let _ = writeln!(out, "END");
    out
}

/// Format Cartesian coordinates in Gaussian `.gjf` syntax (`Sym   X   Y   Z`).
#[must_use]
pub fn molecule_to_gjf_coords(mol: &Molecule) -> String {
    let mut out = String::new();
    for a in &mol.atoms {
        let [x, y, z] = a.position_bohr.0;
        let _ = writeln!(
            out,
            "{:<2} {:14.8} {:14.8} {:14.8}",
            a.element.symbol,
            x * BOHR_TO_ANGSTROM,
            y * BOHR_TO_ANGSTROM,
            z * BOHR_TO_ANGSTROM
        );
    }
    out
}

fn place_nerf(
    pc: [f64; 3],
    pb: [f64; 3],
    pa: [f64; 3],
    r: f64,
    ang_rad: f64,
    dih_rad: f64,
) -> [f64; 3] {
    let bc = normalize(sub(pa, pb));
    let n_vec_raw = cross(sub(pb, pc), bc);
    let n_vec = if norm(n_vec_raw) > 1.0e-10 {
        normalize(n_vec_raw)
    } else {
        // Collinear fallback axis
        let seed = if bc[0].abs() < 0.8 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        normalize(cross(seed, bc))
    };
    let m_vec = cross(n_vec, bc);
    let local_x = -r * ang_rad.cos();
    let local_y = r * ang_rad.sin() * dih_rad.cos();
    let local_z = r * ang_rad.sin() * dih_rad.sin();
    add(
        pa,
        add(
            add(scale(bc, local_x), scale(m_vec, local_y)),
            scale(n_vec, local_z),
        ),
    )
}

fn nearest_atom(coords: &[[f64; 3]], target: usize, count: usize) -> usize {
    let mut best = 0usize;
    let mut best_d = f64::INFINITY;
    for k in 0..count {
        let d = dist(&coords[target], &coords[k]);
        if d < best_d {
            best_d = d;
            best = k;
        }
    }
    best
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn normalize(a: [f64; 3]) -> [f64; 3] {
    let n = norm(a).max(1.0e-12);
    scale(a, 1.0 / n)
}

fn dist(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    norm(sub(*a, *b))
}

fn angle_deg(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3]) -> f64 {
    let ba = normalize(sub(*a, *b));
    let bc = normalize(sub(*c, *b));
    dot(ba, bc).clamp(-1.0, 1.0).acos().to_degrees()
}

fn dihedral_deg(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3], d: &[f64; 3]) -> f64 {
    let b0 = sub(*a, *b);
    let b1 = normalize(sub(*c, *b));
    let b2 = sub(*d, *c);
    let v = sub(b0, scale(b1, dot(b0, b1)));
    let w = sub(b2, scale(b1, dot(b2, b1)));
    let x = dot(v, w);
    let y = dot(cross(b1, v), w);
    y.atan2(x).to_degrees()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrips_water_cartesian_to_zmatrix_and_back() {
        let o = Element::from_symbol("O").unwrap();
        let h = Element::from_symbol("H").unwrap();
        let mol = Molecule::new(
            "H2O",
            vec![
                Atom::from_angstrom(o, [0.0, 0.0, 0.1173]),
                Atom::from_angstrom(h, [0.0, 0.7572, -0.4692]),
                Atom::from_angstrom(h, [0.0, -0.7572, -0.4692]),
            ],
            Charge(0),
            SpinMultiplicity(1),
        )
        .unwrap();

        let zmat = cartesian_to_zmatrix(&mol);
        let rt = zmatrix_to_cartesian(&zmat, "H2O_rt", Charge(0), SpinMultiplicity(1)).unwrap();

        let d01_orig = mol.atoms[0]
            .position_bohr
            .distance(mol.atoms[1].position_bohr);
        let d01_rt = rt.atoms[0]
            .position_bohr
            .distance(rt.atoms[1].position_bohr);
        assert!((d01_orig - d01_rt).abs() < 1.0e-5);

        let d12_orig = mol.atoms[1]
            .position_bohr
            .distance(mol.atoms[2].position_bohr);
        let d12_rt = rt.atoms[1]
            .position_bohr
            .distance(rt.atoms[2].position_bohr);
        assert!((d12_orig - d12_rt).abs() < 1.0e-5);
    }
}

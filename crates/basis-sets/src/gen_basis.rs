//! Gaussian-format `Gen` / `GenECP` custom basis set and ECP parser.
//!
//! Supports `****`-separated element/atom-index basis blocks (`S`, `P`, `SP`, `D`, `F`, `G`, `H`)
//! and optional trailing ECP blocks (`<name> <lmax> <ncore>`, local + semi-local channels).

use std::collections::HashMap;

use molecule_model::Molecule;
use quantum_types::{Element, EngineError, Result};

use crate::shell::{
    AngularMomentum, AtomicEcp, BasisConvention, BasisSet, ContractedShell, EcpChannel,
    EcpGaussianTerm,
};

#[derive(Debug, Clone)]
struct GenShellSpec {
    am: u8,
    exponents: Vec<f64>,
    coefficients: Vec<f64>,
}

#[derive(Debug, Clone)]
struct GenEcpSpec {
    n_core_electrons: usize,
    channels: Vec<EcpChannel>,
}

/// Parse a Gaussian `Gen` / `GenECP` input section (appearing after the molecular coordinates
/// and separated from any trailing ECP block by a blank line or final `****`).
pub fn parse_gen_basis_and_ecp(
    block: &str,
    molecule: &Molecule,
    convention_override: Option<BasisConvention>,
    expect_ecp: bool,
) -> Result<BasisSet> {
    let convention = convention_override.unwrap_or(BasisConvention::Spherical);
    let normalized = block.replace("\r\n", "\n");

    // Split on **** blocks: every basis block ends with ****. Anything non-empty after the
    // blank line following the last basis **** block (or explicit ECP section) is ECP input.
    let raw_lines: Vec<&str> = normalized.lines().collect();
    let mut idx = 0usize;
    while idx < raw_lines.len() && raw_lines[idx].trim().is_empty() {
        idx += 1;
    }

    let mut per_atom_shells: Vec<Vec<GenShellSpec>> = vec![Vec::new(); molecule.atoms.len()];

    // Parse basis blocks until blank separator or end of input or explicit ECP header without ****
    while idx < raw_lines.len() {
        let trimmed = raw_lines[idx].trim();
        if trimmed.is_empty() {
            idx += 1;
            break;
        }
        if trimmed == "****" {
            idx += 1;
            continue;
        }

        // Collect lines up to ****
        let start = idx;
        while idx < raw_lines.len() && raw_lines[idx].trim() != "****" {
            idx += 1;
        }
        if idx >= raw_lines.len() {
            // Reached EOF without **** — rewind and treat remainder as ECP if expect_ecp
            if expect_ecp {
                idx = start;
                break;
            }
            return Err(EngineError::InvalidBasisSet {
                basis: "Gen".into(),
                reason: "Gen basis block missing terminating '****'".into(),
            });
        }
        let block_lines = &raw_lines[start..idx];
        idx += 1; // consume ****
        parse_gen_basis_block(block_lines, molecule, &mut per_atom_shells)?;
    }

    let mut shells = Vec::new();
    for (atom_idx, atom) in molecule.atoms.iter().enumerate() {
        let atom_shells = &per_atom_shells[atom_idx];
        if atom_shells.is_empty() {
            return Err(EngineError::MissingElementBasis {
                basis: if expect_ecp {
                    "GenECP".into()
                } else {
                    "Gen".into()
                },
                element: atom.element.symbol.to_string(),
                atomic_number: atom.element.atomic_number,
            });
        }
        for spec in atom_shells {
            let is_spherical = spec.am >= 2 && convention == BasisConvention::Spherical;
            shells.push(ContractedShell::new_normalized(
                atom_idx,
                atom.position_bohr,
                AngularMomentum(spec.am),
                &spec.exponents,
                &spec.coefficients,
                is_spherical,
                if expect_ecp { "GenECP" } else { "Gen" },
            )?);
        }
    }

    let mut ecps = Vec::new();
    while idx < raw_lines.len() && raw_lines[idx].trim().is_empty() {
        idx += 1;
    }
    if idx < raw_lines.len() {
        let ecp_lines: Vec<&str> = raw_lines[idx..]
            .iter()
            .copied()
            .filter(|l| {
                let t = l.trim();
                !t.starts_with('!') && !t.starts_with('#')
            })
            .collect();
        if !ecp_lines.is_empty() {
            let per_atom_ecps = parse_gen_ecp_section(&ecp_lines, molecule)?;
            for (atom_idx, maybe_ecp) in per_atom_ecps.into_iter().enumerate() {
                if let Some(spec) = maybe_ecp {
                    ecps.push(AtomicEcp {
                        atom_index: atom_idx,
                        center_bohr: molecule.atoms[atom_idx].position_bohr,
                        n_core_electrons: spec.n_core_electrons,
                        channels: spec.channels,
                    });
                }
            }
        }
    }

    BasisSet::from_shells_and_ecps(
        if expect_ecp { "GenECP" } else { "Gen" },
        convention,
        shells,
        ecps,
    )
}

fn resolve_atom_targets(header: &str, molecule: &Molecule) -> Result<Vec<usize>> {
    let mut targets = Vec::new();
    for raw_tok in header.split_whitespace() {
        let tok = raw_tok.trim();
        if tok == "0" {
            break;
        }
        let clean = tok.strip_prefix('-').unwrap_or(tok);
        if let Ok(one_based_idx) = clean.parse::<usize>() {
            if one_based_idx >= 1 && one_based_idx <= molecule.atoms.len() {
                targets.push(one_based_idx - 1);
                continue;
            }
            return Err(EngineError::InvalidBasisSet {
                basis: "Gen".into(),
                reason: format!("atom index {one_based_idx} out of range"),
            });
        }
        let el = Element::from_symbol(clean)?;
        for (idx, atom) in molecule.atoms.iter().enumerate() {
            if atom.element.atomic_number == el.atomic_number {
                targets.push(idx);
            }
        }
    }
    Ok(targets)
}

fn parse_gen_basis_block(
    lines: &[&str],
    molecule: &Molecule,
    per_atom: &mut [Vec<GenShellSpec>],
) -> Result<()> {
    let non_empty: Vec<&str> = lines
        .iter()
        .copied()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('!'))
        .collect();
    if non_empty.is_empty() {
        return Ok(());
    }
    let targets = resolve_atom_targets(non_empty[0], molecule)?;
    let mut parsed_shells = Vec::new();
    let mut i = 1usize;
    while i < non_empty.len() {
        let parts: Vec<&str> = non_empty[i].split_whitespace().collect();
        if parts.len() < 2 {
            return Err(EngineError::InvalidBasisSet {
                basis: "Gen".into(),
                reason: format!("invalid shell header '{}'", non_empty[i]),
            });
        }
        let shell_ty = parts[0].to_ascii_uppercase();
        let n_prim: usize = parts[1].parse().map_err(|_| EngineError::InvalidBasisSet {
            basis: "Gen".into(),
            reason: format!("invalid primitive count '{}'", parts[1]),
        })?;
        let scale = if parts.len() >= 3 {
            parse_g94_float(parts[2])?
        } else {
            1.0
        };
        let scale2 = scale * scale;
        i += 1;
        if i + n_prim > non_empty.len() {
            return Err(EngineError::InvalidBasisSet {
                basis: "Gen".into(),
                reason: format!("truncated primitive table for {shell_ty} shell"),
            });
        }
        let mut exps = Vec::with_capacity(n_prim);
        let mut c1 = Vec::with_capacity(n_prim);
        let mut c2 = Vec::with_capacity(n_prim);
        for row in &non_empty[i..(i + n_prim)] {
            let cols: Vec<&str> = row.split_whitespace().collect();
            if cols.len() < 2 {
                return Err(EngineError::InvalidBasisSet {
                    basis: "Gen".into(),
                    reason: format!("expected exponent and contraction coefficient, got '{row}'"),
                });
            }
            exps.push(parse_g94_float(cols[0])? * scale2);
            c1.push(parse_g94_float(cols[1])?);
            if shell_ty == "SP" {
                if cols.len() < 3 {
                    return Err(EngineError::InvalidBasisSet {
                        basis: "Gen".into(),
                        reason: format!("SP shell row missing P coefficient: '{row}'"),
                    });
                }
                c2.push(parse_g94_float(cols[2])?);
            }
        }
        i += n_prim;

        if shell_ty == "SP" {
            parsed_shells.push(GenShellSpec {
                am: 0,
                exponents: exps.clone(),
                coefficients: c1,
            });
            parsed_shells.push(GenShellSpec {
                am: 1,
                exponents: exps,
                coefficients: c2,
            });
        } else {
            let am = match shell_ty.as_str() {
                "S" => 0,
                "P" => 1,
                "D" => 2,
                "F" => 3,
                "G" => 4,
                "H" => 5,
                "I" => 6,
                other => {
                    return Err(EngineError::InvalidBasisSet {
                        basis: "Gen".into(),
                        reason: format!("unsupported Gen shell type '{other}'"),
                    });
                }
            };
            parsed_shells.push(GenShellSpec {
                am,
                exponents: exps,
                coefficients: c1,
            });
        }
    }

    for &t in &targets {
        per_atom[t].extend(parsed_shells.iter().cloned());
    }
    Ok(())
}

fn parse_gen_ecp_section(lines: &[&str], molecule: &Molecule) -> Result<Vec<Option<GenEcpSpec>>> {
    let mut out: Vec<Option<GenEcpSpec>> = vec![None; molecule.atoms.len()];
    let mut named_defs: HashMap<String, GenEcpSpec> = HashMap::new();
    let non_empty: Vec<&str> = lines
        .iter()
        .copied()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .collect();

    let mut i = 0usize;
    while i < non_empty.len() {
        let targets = resolve_atom_targets(non_empty[i], molecule)?;
        i += 1;
        if i >= non_empty.len() {
            break;
        }
        let header_parts: Vec<&str> = non_empty[i].split_whitespace().collect();
        i += 1;
        if header_parts.is_empty() {
            continue;
        }
        let ecp_name = header_parts[0].to_string();
        if header_parts.len() == 1 {
            // Alias reference to an already-defined ECP block
            let spec =
                named_defs
                    .get(&ecp_name)
                    .cloned()
                    .ok_or_else(|| EngineError::InvalidBasisSet {
                        basis: "GenECP".into(),
                        reason: format!("referenced undefined ECP block '{ecp_name}'"),
                    })?;
            for &t in &targets {
                out[t] = Some(spec.clone());
            }
            continue;
        }
        if header_parts.len() < 3 {
            return Err(EngineError::InvalidBasisSet {
                basis: "GenECP".into(),
                reason: format!(
                    "expected '<name> <lmax> <ncore>', got '{}'",
                    header_parts.join(" ")
                ),
            });
        }
        let l_max: usize = header_parts[1]
            .parse()
            .map_err(|_| EngineError::InvalidBasisSet {
                basis: "GenECP".into(),
                reason: format!("invalid ECP l_max '{}'", header_parts[1]),
            })?;
        let n_core: usize = header_parts[2]
            .parse()
            .map_err(|_| EngineError::InvalidBasisSet {
                basis: "GenECP".into(),
                reason: format!("invalid ECP core electron count '{}'", header_parts[2]),
            })?;

        let mut channels = Vec::with_capacity(l_max + 1);
        for chan_idx in 0..=l_max {
            if i + 2 > non_empty.len() {
                return Err(EngineError::InvalidBasisSet {
                    basis: "GenECP".into(),
                    reason: format!("truncated ECP channel {chan_idx} in '{ecp_name}'"),
                });
            }
            // Channel comment line (e.g., "d potential"), then term count
            i += 1;
            let n_terms: usize = non_empty[i]
                .split_whitespace()
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| EngineError::InvalidBasisSet {
                    basis: "GenECP".into(),
                    reason: format!("expected ECP term count, got '{}'", non_empty[i]),
                })?;
            i += 1;
            if i + n_terms > non_empty.len() {
                return Err(EngineError::InvalidBasisSet {
                    basis: "GenECP".into(),
                    reason: format!("truncated ECP terms in '{ecp_name}'"),
                });
            }
            let mut terms = Vec::with_capacity(n_terms);
            for row in &non_empty[i..(i + n_terms)] {
                let cols: Vec<&str> = row.split_whitespace().collect();
                if cols.len() < 3 {
                    return Err(EngineError::InvalidBasisSet {
                        basis: "GenECP".into(),
                        reason: format!("expected '<n_r> <alpha> <coeff>', got '{row}'"),
                    });
                }
                let n_k: i32 = cols[0].parse().map_err(|_| EngineError::InvalidBasisSet {
                    basis: "GenECP".into(),
                    reason: format!("invalid Gaussian ECP r power '{}'", cols[0]),
                })?;
                let exponent = parse_g94_float(cols[1])?;
                let coefficient = parse_g94_float(cols[2])?;
                terms.push(EcpGaussianTerm {
                    r_power: n_k - 2,
                    exponent,
                    coefficient,
                });
            }
            i += n_terms;
            let am = if chan_idx == 0 {
                -1_i8
            } else {
                (chan_idx - 1) as i8
            };
            channels.push(EcpChannel {
                angular_momentum: am,
                terms,
            });
        }
        let spec = GenEcpSpec {
            n_core_electrons: n_core,
            channels,
        };
        named_defs.insert(ecp_name, spec.clone());
        for &t in &targets {
            out[t] = Some(spec.clone());
        }
    }
    Ok(out)
}

fn parse_g94_float(s: &str) -> Result<f64> {
    let norm = s.trim().replace(['D', 'd'], "E");
    norm.parse::<f64>()
        .map_err(|e| EngineError::InvalidBasisSet {
            basis: "Gen".into(),
            reason: format!("invalid float '{s}': {e}"),
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    use molecule_model::Atom;
    use quantum_types::{Charge, SpinMultiplicity};

    #[test]
    fn parses_gen_and_genecp_blocks() {
        let h = Element::from_symbol("H").unwrap();
        let cl = Element::from_symbol("Cl").unwrap();
        let mut mol = Molecule::new(
            "HCl",
            vec![
                Atom::from_angstrom(cl, [0.0, 0.0, 0.0]),
                Atom::from_angstrom(h, [0.0, 0.0, 1.275]),
            ],
            Charge(0),
            SpinMultiplicity(1),
        )
        .unwrap();

        let block = "\
H 0
S 3 1.00
  3.42525091D+00  0.15432897D+00
  6.23913730D-01  0.53532814D+00
  1.68855404D-01  0.44463454D+00
****
Cl 0
S 1 1.00
  0.55000000D+00  1.00000000D+00
P 1 1.00
  0.42000000D+00  1.00000000D+00
****

Cl 0
CL-ECP 2 10
d potential
1
2   1.2000000  -4.0000000
s-d potential
1
2   1.5000000   6.0000000
p-d potential
1
2   1.1000000   2.5000000
";
        let basis = parse_gen_basis_and_ecp(block, &mol, None, true).unwrap();
        assert_eq!(basis.n_basis(), 5);
        assert_eq!(basis.ecps.len(), 1);
        assert_eq!(basis.ecps[0].n_core_electrons, 10);
        basis.apply_ecps_to_molecule(&mut mol).unwrap();
        assert_eq!(mol.total_electrons().unwrap(), 8);
    }
}

//! Parser for MolSSI Basis Set Exchange (BSE) JSON format.

use std::collections::HashMap;

use molecule_model::Molecule;
use quantum_types::{EngineError, Result};
use serde::Deserialize;

use crate::shell::{
    AngularMomentum, AtomicEcp, BasisConvention, BasisSet, ContractedShell, EcpChannel,
    EcpGaussianTerm,
};

#[derive(Debug, Deserialize)]
struct BseRoot {
    #[serde(default)]
    name: Option<String>,
    elements: HashMap<String, BseElement>,
}

#[derive(Debug, Deserialize)]
struct BseElement {
    electron_shells: Vec<BseShell>,
    #[serde(default)]
    ecp_electrons: usize,
    #[serde(default)]
    ecp_potentials: Vec<BseEcpPotential>,
}

#[derive(Debug, Deserialize)]
struct BseEcpPotential {
    angular_momentum: Vec<i8>,
    r_exponents: Vec<i32>,
    gaussian_exponents: Vec<String>,
    coefficients: Vec<Vec<String>>,
}

#[derive(Debug, Deserialize)]
struct BseShell {
    function_type: String,
    angular_momentum: Vec<u8>,
    exponents: Vec<String>,
    coefficients: Vec<Vec<String>>,
}

/// Parse a BSE JSON basis-set definition and assign contracted shells to `molecule`.
///
/// If `convention_override` is `None`, the convention is inferred from the basis shells
/// (`gto_spherical` → `Spherical`, otherwise `Cartesian`).
pub fn parse_bse_json(
    json_str: &str,
    basis_name: &str,
    molecule: &Molecule,
    convention_override: Option<BasisConvention>,
) -> Result<BasisSet> {
    let root: BseRoot =
        serde_json::from_str(json_str).map_err(|e| EngineError::InvalidBasisSet {
            basis: basis_name.into(),
            reason: format!("invalid BSE JSON: {e}"),
        })?;

    let resolved_name = if !basis_name.is_empty() {
        basis_name.to_string()
    } else {
        root.name.unwrap_or_else(|| basis_name.to_string())
    };
    let inferred_spherical = root.elements.values().any(|el| {
        el.electron_shells
            .iter()
            .any(|s| s.function_type == "gto_spherical")
    });
    let convention = convention_override.unwrap_or(if inferred_spherical {
        BasisConvention::Spherical
    } else {
        BasisConvention::Cartesian
    });

    let mut shells = Vec::new();
    let mut ecps = Vec::new();
    for (atom_idx, atom) in molecule.atoms.iter().enumerate() {
        let key = atom.element.atomic_number.to_string();
        let bse_el = root
            .elements
            .get(&key)
            .ok_or_else(|| EngineError::MissingElementBasis {
                basis: resolved_name.clone(),
                element: atom.element.symbol.to_string(),
                atomic_number: atom.element.atomic_number,
            })?;

        for bse_shell in &bse_el.electron_shells {
            let exponents = parse_float_list(&bse_shell.exponents, &resolved_name)?;
            if bse_shell.angular_momentum.len() == 1 {
                let am = bse_shell.angular_momentum[0];
                let is_spherical = am >= 2 && convention == BasisConvention::Spherical;
                for coeff_strs in &bse_shell.coefficients {
                    let coeffs = parse_float_list(coeff_strs, &resolved_name)?;
                    shells.push(ContractedShell::new_normalized(
                        atom_idx,
                        atom.position_bohr,
                        AngularMomentum(am),
                        &exponents,
                        &coeffs,
                        is_spherical,
                        &resolved_name,
                    )?);
                }
            } else {
                if bse_shell.angular_momentum.len() != bse_shell.coefficients.len() {
                    return Err(EngineError::InvalidBasisSet {
                        basis: resolved_name,
                        reason: "angular_momentum length does not match coefficients rows".into(),
                    });
                }
                for (&am, coeff_strs) in bse_shell
                    .angular_momentum
                    .iter()
                    .zip(bse_shell.coefficients.iter())
                {
                    let coeffs = parse_float_list(coeff_strs, &resolved_name)?;
                    let is_spherical = am >= 2 && convention == BasisConvention::Spherical;
                    shells.push(ContractedShell::new_normalized(
                        atom_idx,
                        atom.position_bohr,
                        AngularMomentum(am),
                        &exponents,
                        &coeffs,
                        is_spherical,
                        &resolved_name,
                    )?);
                }
            }
        }

        if bse_el.ecp_electrons > 0 && !bse_el.ecp_potentials.is_empty() {
            let mut channels = Vec::with_capacity(bse_el.ecp_potentials.len());
            for pot in &bse_el.ecp_potentials {
                let am =
                    *pot.angular_momentum
                        .first()
                        .ok_or_else(|| EngineError::InvalidBasisSet {
                            basis: resolved_name.clone(),
                            reason: "ECP potential missing angular momentum".into(),
                        })?;
                let g_exps = parse_float_list(&pot.gaussian_exponents, &resolved_name)?;
                let c_row =
                    pot.coefficients
                        .first()
                        .ok_or_else(|| EngineError::InvalidBasisSet {
                            basis: resolved_name.clone(),
                            reason: "ECP potential missing coefficient row".into(),
                        })?;
                let coeffs = parse_float_list(c_row, &resolved_name)?;
                let mut terms = Vec::with_capacity(g_exps.len());
                for ((&r_power, &exponent), &coefficient) in
                    pot.r_exponents.iter().zip(g_exps.iter()).zip(coeffs.iter())
                {
                    terms.push(EcpGaussianTerm {
                        r_power,
                        exponent,
                        coefficient,
                    });
                }
                channels.push(EcpChannel {
                    angular_momentum: am,
                    terms,
                });
            }
            ecps.push(AtomicEcp {
                atom_index: atom_idx,
                center_bohr: atom.position_bohr,
                n_core_electrons: bse_el.ecp_electrons,
                channels,
            });
        }
    }

    BasisSet::from_shells_and_ecps(resolved_name, convention, shells, ecps)
}

fn parse_float_list(values: &[String], basis_name: &str) -> Result<Vec<f64>> {
    values
        .iter()
        .map(|s| {
            let normalized = s.replace(['D', 'd'], "E");
            normalized
                .parse::<f64>()
                .map_err(|e| EngineError::InvalidBasisSet {
                    basis: basis_name.into(),
                    reason: format!("invalid float '{s}': {e}"),
                })
        })
        .collect()
}

//! Empirical dispersion placeholder module.
//!
//! In-house D3(BJ) is disabled in this release until validated against an external reference
//! implementation. All entry points return [`EngineError::UnsupportedFeature`].

use molecule_model::Molecule;
use quantum_types::{EngineError, Result};
use serde::{Deserialize, Serialize};

use crate::xc::XcFunctional;

/// Functional-specific Becke-Johnson damping parameters $(s_6, a_1, s_8, a_2)$.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct D3BjParams {
    pub s6: f64,
    pub a1: f64,
    pub s8: f64,
    pub a2: f64,
}

impl D3BjParams {
    /// Returns [`EngineError::UnsupportedFeature`] because D3(BJ) is not available in this release.
    pub fn for_functional(_func: XcFunctional) -> Result<Self> {
        Err(EngineError::UnsupportedFeature(
            "D3(BJ) is not available in this release".into(),
        ))
    }
}

/// Result of a D3(BJ) dispersion evaluation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct D3BjResult {
    pub energy_ha: f64,
    pub coordination_numbers: Vec<f64>,
    pub gradient_ha_per_bohr: Vec<[f64; 3]>,
}

/// Returns [`EngineError::UnsupportedFeature`] because D3(BJ) is not available in this release.
pub fn compute_d3bj(_molecule: &Molecule, _func: XcFunctional) -> Result<D3BjResult> {
    Err(EngineError::UnsupportedFeature(
        "D3(BJ) is not available in this release".into(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use molecule_model::Atom;
    use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};

    #[test]
    fn d3bj_returns_unsupported_feature() {
        let mol = Molecule::new(
            "H2O",
            vec![
                Atom::from_bohr(Element::from_symbol("O").unwrap(), Bohr3([0.0, 0.0, 0.22])),
                Atom::from_bohr(
                    Element::from_symbol("H").unwrap(),
                    Bohr3([0.0, 1.43, -0.88]),
                ),
                Atom::from_bohr(
                    Element::from_symbol("H").unwrap(),
                    Bohr3([0.0, -1.43, -0.88]),
                ),
            ],
            Charge(0),
            SpinMultiplicity(1),
        )
        .unwrap();
        let err = compute_d3bj(&mol, XcFunctional::B3lyp).unwrap_err();
        assert!(matches!(err, EngineError::UnsupportedFeature(_)));
        assert!(
            err.to_string()
                .contains("D3(BJ) is not available in this release")
        );
        assert!(matches!(
            D3BjParams::for_functional(XcFunctional::B3lyp),
            Err(EngineError::UnsupportedFeature(_))
        ));
    }
}

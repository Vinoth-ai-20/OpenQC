//! Embedded Basis Set Exchange (BSD-3-Clause) standard basis set library.

use molecule_model::Molecule;
use quantum_types::{EngineError, Result};

use crate::bse::parse_bse_json;
use crate::shell::{BasisConvention, BasisSet};

const STO_3G_JSON: &str = include_str!("../data/sto-3g.json");
const B_3_21G_JSON: &str = include_str!("../data/3-21g.json");
const B_4_31G_JSON: &str = include_str!("../data/4-31g.json");
const B_6_31G_JSON: &str = include_str!("../data/6-31g.json");
const B_6_31GD_JSON: &str = include_str!("../data/6-31gd.json");
const B_6_31GDP_JSON: &str = include_str!("../data/6-31gdp.json");
const B_6_31PGD_JSON: &str = include_str!("../data/6-31+gd.json");
const B_6_311G_JSON: &str = include_str!("../data/6-311g.json");
const B_6_311GD_JSON: &str = include_str!("../data/6-311gd.json");
const B_6_311GDP_JSON: &str = include_str!("../data/6-311gdp.json");
const CC_PVDZ_JSON: &str = include_str!("../data/cc-pvdz.json");
const AUG_CC_PVDZ_JSON: &str = include_str!("../data/aug-cc-pvdz.json");
const DEF2_SVP_JSON: &str = include_str!("../data/def2-svp.json");
const LANL2DZ_JSON: &str = include_str!("../data/lanl2dz.json");

/// Standard built-in basis set names shipped offline with OpenQC.
#[must_use]
pub const fn supported_builtin_bases() -> &'static [&'static str] {
    &[
        "STO-3G",
        "3-21G",
        "4-31G",
        "6-31G",
        "6-31G(d)",
        "6-31G(d,p)",
        "6-31+G(d)",
        "6-311G",
        "6-311G(d)",
        "6-311G(d,p)",
        "cc-pVDZ",
        "aug-cc-pVDZ",
        "def2-SVP",
        "LANL2DZ",
    ]
}

/// Load a built-in basis set by standard name (case-insensitive) for the given molecule.
///
/// Currently bundled from MolSSI BSE / EMSL (BSD-3-Clause / Apache-2.0):
/// - `STO-3G` (H–I, 53 elements, Cartesian)
/// - `3-21G` (H–Cs, 55 elements, Cartesian)
/// - `6-31G` (H–Zn, 30 elements, Cartesian)
/// - `6-31G(d)` / `6-31G*` (H–Kr, 36 elements, Cartesian `6d 10f`)
/// - `def2-SVP` (H–Rn, 72 elements + Stuttgart ECPs for Rb–Rn, Spherical `5d 7f`)
/// - `LANL2DZ` (H–Pu, 71 elements + Hay-Wadt ECPs for Na–Pu, Spherical `5d 7f`)
pub fn load_builtin_basis(
    name: &str,
    molecule: &Molecule,
    convention_override: Option<BasisConvention>,
) -> Result<BasisSet> {
    let key = name.trim().to_ascii_lowercase().replace(' ', "");
    match key.as_str() {
        "sto-3g" | "sto3g" => parse_bse_json(
            STO_3G_JSON,
            "STO-3G",
            molecule,
            convention_override.or(Some(BasisConvention::Cartesian)),
        ),
        "3-21g" | "321g" => parse_bse_json(
            B_3_21G_JSON,
            "3-21G",
            molecule,
            convention_override.or(Some(BasisConvention::Cartesian)),
        ),
        "4-31g" | "431g" => parse_bse_json(
            B_4_31G_JSON,
            "4-31G",
            molecule,
            convention_override.or(Some(BasisConvention::Cartesian)),
        ),
        "6-31g" | "631g" => parse_bse_json(
            B_6_31G_JSON,
            "6-31G",
            molecule,
            convention_override.or(Some(BasisConvention::Cartesian)),
        ),
        "6-31g(d)" | "6-31g*" | "631gd" => parse_bse_json(
            B_6_31GD_JSON,
            "6-31G(d)",
            molecule,
            convention_override.or(Some(BasisConvention::Cartesian)),
        ),
        "6-31g(d,p)" | "6-31g**" | "631gdp" => parse_bse_json(
            B_6_31GDP_JSON,
            "6-31G(d,p)",
            molecule,
            convention_override.or(Some(BasisConvention::Cartesian)),
        ),
        "6-31+g(d)" | "6-31+g*" => parse_bse_json(
            B_6_31PGD_JSON,
            "6-31+G(d)",
            molecule,
            convention_override.or(Some(BasisConvention::Cartesian)),
        ),
        "6-311g" | "6311g" => parse_bse_json(
            B_6_311G_JSON,
            "6-311G",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "6-311g(d)" | "6-311g*" => parse_bse_json(
            B_6_311GD_JSON,
            "6-311G(d)",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "6-311g(d,p)" | "6-311g**" => parse_bse_json(
            B_6_311GDP_JSON,
            "6-311G(d,p)",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "cc-pvdz" | "ccpvdz" => parse_bse_json(
            CC_PVDZ_JSON,
            "cc-pVDZ",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "aug-cc-pvdz" | "augccpvdz" => parse_bse_json(
            AUG_CC_PVDZ_JSON,
            "aug-cc-pVDZ",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "def2-svp" | "def2svp" => parse_bse_json(
            DEF2_SVP_JSON,
            "def2-SVP",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "lanl2dz" => parse_bse_json(
            LANL2DZ_JSON,
            "LANL2DZ",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        _ => Err(EngineError::InvalidBasisSet {
            basis: name.to_string(),
            reason: "basis set not in built-in library (supported: STO-3G, 3-21G, 6-31G, 6-31G(d), def2-SVP, LANL2DZ, Gen, GenECP)".into(),
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use molecule_model::Atom;
    use quantum_types::{Charge, Element, SpinMultiplicity};

    fn water() -> Molecule {
        let o = Element::from_symbol("O").unwrap();
        let h = Element::from_symbol("H").unwrap();
        Molecule::new(
            "H2O",
            vec![
                Atom::from_angstrom(o, [0.0, 0.0, 0.1173]),
                Atom::from_angstrom(h, [0.0, 0.7572, -0.4692]),
                Atom::from_angstrom(h, [0.0, -0.7572, -0.4692]),
            ],
            Charge(0),
            SpinMultiplicity(1),
        )
        .unwrap()
    }

    #[test]
    fn water_basis_counts_match_standard_conventions() {
        let mol = water();
        assert_eq!(
            load_builtin_basis("STO-3G", &mol, None).unwrap().n_basis(),
            7
        );
        assert_eq!(
            load_builtin_basis("3-21G", &mol, None).unwrap().n_basis(),
            13
        );
        assert_eq!(
            load_builtin_basis("6-31G", &mol, None).unwrap().n_basis(),
            13
        );
        // 6-31G(d) uses 6 Cartesian d on O -> 1(1s) + 4(2s2p) + 4(3s3p) + 6(d) + 2*2(H) = 19
        assert_eq!(
            load_builtin_basis("6-31G(d)", &mol, None)
                .unwrap()
                .n_basis(),
            19
        );
        // def2-SVP uses 5 spherical d on O + 3 p polarization on each H -> 14(O) + 2*5(H) = 24
        assert_eq!(
            load_builtin_basis("def2-SVP", &mol, None)
                .unwrap()
                .n_basis(),
            24
        );
    }
}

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
const B_6_31PGDP_JSON: &str = include_str!("../data/6-31+gdp.json");
const B_6_31PPGDP_JSON: &str = include_str!("../data/6-31++gdp.json");
const B_6_311G_JSON: &str = include_str!("../data/6-311g.json");
const B_6_311GD_JSON: &str = include_str!("../data/6-311gd.json");
const B_6_311GDP_JSON: &str = include_str!("../data/6-311gdp.json");
const B_6_311PGDP_JSON: &str = include_str!("../data/6-311+gdp.json");
const B_6_311PPGDP_JSON: &str = include_str!("../data/6-311++gdp.json");
const B_6_311G_2DF_2PD_JSON: &str = include_str!("../data/6-311g_2df_2pd.json");
const CC_PVDZ_JSON: &str = include_str!("../data/cc-pvdz.json");
const AUG_CC_PVDZ_JSON: &str = include_str!("../data/aug-cc-pvdz.json");
const CC_PVTZ_JSON: &str = include_str!("../data/cc-pvtz.json");
const AUG_CC_PVTZ_JSON: &str = include_str!("../data/aug-cc-pvtz.json");
const DEF2_SVP_JSON: &str = include_str!("../data/def2-svp.json");
const DEF2_SVPD_JSON: &str = include_str!("../data/def2-svpd.json");
const DEF2_TZVP_JSON: &str = include_str!("../data/def2-tzvp.json");
const DEF2_TZVPP_JSON: &str = include_str!("../data/def2-tzvpp.json");
const DEF2_TZVPD_JSON: &str = include_str!("../data/def2-tzvpd.json");
const LANL2DZ_JSON: &str = include_str!("../data/lanl2dz.json");
const AUX_DEF2_UNIVERSAL_JKFIT_JSON: &str =
    include_str!("../data/auxiliary/def2-universal-jkfit.json");
const AUX_DEF2_SVP_RIFIT_JSON: &str = include_str!("../data/auxiliary/def2-svp-rifit.json");
const AUX_DEF2_TZVP_RIFIT_JSON: &str = include_str!("../data/auxiliary/def2-tzvp-rifit.json");
const AUX_DEF2_TZVPP_RIFIT_JSON: &str = include_str!("../data/auxiliary/def2-tzvpp-rifit.json");

/// Standard built-in density-fitting auxiliary basis set names shipped offline with OpenQC (`H-Kr`).
#[must_use]
pub const fn supported_builtin_aux_bases() -> &'static [&'static str] {
    &[
        "def2-universal-JKFIT",
        "def2-SVP-RIFIT",
        "def2-TZVP-RIFIT",
        "def2-TZVPP-RIFIT",
    ]
}

/// Role of a built-in density-fitting auxiliary basis set.
#[must_use]
pub fn builtin_aux_basis_role(name: &str) -> Option<&'static str> {
    match name.trim().to_ascii_lowercase().replace(' ', "").as_str() {
        "def2-universal-jkfit" | "def2universaljkfit" => Some("jkfit"),
        "def2-svp-rifit" | "def2svprifit" => Some("rifit"),
        "def2-tzvp-rifit" | "def2tzvprifit" => Some("rifit"),
        "def2-tzvpp-rifit" | "def2tzvpprifit" => Some("rifit"),
        _ => None,
    }
}

/// Recommend a built-in auxiliary basis set for `orbital_basis` and `role` (`"jkfit"` or `"rifit"`).
#[must_use]
pub fn default_aux_basis_for(orbital_basis: &str, role: &str) -> &'static str {
    let ob = orbital_basis.trim().to_ascii_lowercase().replace(' ', "");
    if role.eq_ignore_ascii_case("rifit") || role.eq_ignore_ascii_case("mp2") {
        if ob.contains("tzvpp") {
            "def2-TZVPP-RIFIT"
        } else if ob.contains("tzvp") {
            "def2-TZVP-RIFIT"
        } else if ob.contains("svp") {
            "def2-SVP-RIFIT"
        } else {
            "def2-universal-JKFIT"
        }
    } else {
        "def2-universal-JKFIT"
    }
}

/// Load a built-in density-fitting auxiliary basis set (always spherical `5d 7f 9g ...`).
pub fn load_builtin_aux_basis(
    name: &str,
    molecule: &Molecule,
    convention_override: Option<BasisConvention>,
) -> Result<BasisSet> {
    let key = name.trim().to_ascii_lowercase().replace(' ', "");
    let (canon, json_str) = match key.as_str() {
        "def2-universal-jkfit" | "def2universaljkfit" => {
            ("def2-universal-JKFIT", AUX_DEF2_UNIVERSAL_JKFIT_JSON)
        }
        "def2-svp-rifit" | "def2svprifit" => ("def2-SVP-RIFIT", AUX_DEF2_SVP_RIFIT_JSON),
        "def2-tzvp-rifit" | "def2tzvprifit" => ("def2-TZVP-RIFIT", AUX_DEF2_TZVP_RIFIT_JSON),
        "def2-tzvpp-rifit" | "def2tzvpprifit" => ("def2-TZVPP-RIFIT", AUX_DEF2_TZVPP_RIFIT_JSON),
        _ => {
            return Err(EngineError::InvalidBasisSet {
                basis: name.to_string(),
                reason: format!(
                    "auxiliary basis set not in built-in library (supported: {})",
                    supported_builtin_aux_bases().join(", ")
                ),
            });
        }
    };
    parse_bse_json(
        json_str,
        canon,
        molecule,
        convention_override.or(Some(BasisConvention::Spherical)),
    )
}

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
        "6-31+G(d,p)",
        "6-31++G(d,p)",
        "6-311G",
        "6-311G(d)",
        "6-311G(d,p)",
        "6-311+G(d,p)",
        "6-311++G(d,p)",
        "6-311G(2df,2pd)",
        "cc-pVDZ",
        "aug-cc-pVDZ",
        "cc-pVTZ",
        "aug-cc-pVTZ",
        "def2-SVP",
        "def2-SVPD",
        "def2-TZVP",
        "def2-TZVPP",
        "def2-TZVPD",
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
        "6-31+g(d,p)" | "6-31+g**" => parse_bse_json(
            B_6_31PGDP_JSON,
            "6-31+G(d,p)",
            molecule,
            convention_override.or(Some(BasisConvention::Cartesian)),
        ),
        "6-31++g(d,p)" | "6-31++g**" => parse_bse_json(
            B_6_31PPGDP_JSON,
            "6-31++G(d,p)",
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
        "6-311+g(d,p)" | "6-311+g**" => parse_bse_json(
            B_6_311PGDP_JSON,
            "6-311+G(d,p)",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "6-311++g(d,p)" | "6-311++g**" => parse_bse_json(
            B_6_311PPGDP_JSON,
            "6-311++G(d,p)",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "6-311g(2df,2pd)" => parse_bse_json(
            B_6_311G_2DF_2PD_JSON,
            "6-311G(2df,2pd)",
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
        "cc-pvtz" | "ccpvtz" => parse_bse_json(
            CC_PVTZ_JSON,
            "cc-pVTZ",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "aug-cc-pvtz" | "augccpvtz" => parse_bse_json(
            AUG_CC_PVTZ_JSON,
            "aug-cc-pVTZ",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "def2-svp" | "def2svp" => parse_bse_json(
            DEF2_SVP_JSON,
            "def2-SVP",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "def2-svpd" | "def2svpd" => parse_bse_json(
            DEF2_SVPD_JSON,
            "def2-SVPD",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "def2-tzvp" | "def2tzvp" => parse_bse_json(
            DEF2_TZVP_JSON,
            "def2-TZVP",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "def2-tzvpp" | "def2tzvpp" => parse_bse_json(
            DEF2_TZVPP_JSON,
            "def2-TZVPP",
            molecule,
            convention_override.or(Some(BasisConvention::Spherical)),
        ),
        "def2-tzvpd" | "def2tzvpd" => parse_bse_json(
            DEF2_TZVPD_JSON,
            "def2-TZVPD",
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
            reason: format!(
                "basis set not in built-in library (supported: {}, Gen, GenECP)",
                supported_builtin_bases().join(", ")
            ),
        }),
    }
}

/// Return a human-readable summary of a built-in basis set (elements, shell counts,
/// function counts under its default convention, and BSE metadata/references).
pub fn builtin_basis_summary(name: &str) -> Result<String> {
    let key = name.trim().to_ascii_lowercase().replace(' ', "");
    let (canon, json_str, default_conv): (&str, &str, BasisConvention) = match key.as_str() {
        "sto-3g" | "sto3g" => ("STO-3G", STO_3G_JSON, BasisConvention::Cartesian),
        "3-21g" | "321g" => ("3-21G", B_3_21G_JSON, BasisConvention::Cartesian),
        "4-31g" | "431g" => ("4-31G", B_4_31G_JSON, BasisConvention::Cartesian),
        "6-31g" | "631g" => ("6-31G", B_6_31G_JSON, BasisConvention::Cartesian),
        "6-31g(d)" | "6-31g*" | "631gd" => ("6-31G(d)", B_6_31GD_JSON, BasisConvention::Cartesian),
        "6-31g(d,p)" | "6-31g**" | "631gdp" => {
            ("6-31G(d,p)", B_6_31GDP_JSON, BasisConvention::Cartesian)
        }
        "6-31+g(d)" | "6-31+g*" => ("6-31+G(d)", B_6_31PGD_JSON, BasisConvention::Cartesian),
        "6-31+g(d,p)" | "6-31+g**" => ("6-31+G(d,p)", B_6_31PGDP_JSON, BasisConvention::Cartesian),
        "6-31++g(d,p)" | "6-31++g**" => {
            ("6-31++G(d,p)", B_6_31PPGDP_JSON, BasisConvention::Cartesian)
        }
        "6-311g" | "6311g" => ("6-311G", B_6_311G_JSON, BasisConvention::Spherical),
        "6-311g(d)" | "6-311g*" => ("6-311G(d)", B_6_311GD_JSON, BasisConvention::Spherical),
        "6-311g(d,p)" | "6-311g**" => ("6-311G(d,p)", B_6_311GDP_JSON, BasisConvention::Spherical),
        "6-311+g(d,p)" | "6-311+g**" => {
            ("6-311+G(d,p)", B_6_311PGDP_JSON, BasisConvention::Spherical)
        }
        "6-311++g(d,p)" | "6-311++g**" => (
            "6-311++G(d,p)",
            B_6_311PPGDP_JSON,
            BasisConvention::Spherical,
        ),
        "6-311g(2df,2pd)" => (
            "6-311G(2df,2pd)",
            B_6_311G_2DF_2PD_JSON,
            BasisConvention::Spherical,
        ),
        "cc-pvdz" | "ccpvdz" => ("cc-pVDZ", CC_PVDZ_JSON, BasisConvention::Spherical),
        "aug-cc-pvdz" | "augccpvdz" => {
            ("aug-cc-pVDZ", AUG_CC_PVDZ_JSON, BasisConvention::Spherical)
        }
        "cc-pvtz" | "ccpvtz" => ("cc-pVTZ", CC_PVTZ_JSON, BasisConvention::Spherical),
        "aug-cc-pvtz" | "augccpvtz" => {
            ("aug-cc-pVTZ", AUG_CC_PVTZ_JSON, BasisConvention::Spherical)
        }
        "def2-svp" | "def2svp" => ("def2-SVP", DEF2_SVP_JSON, BasisConvention::Spherical),
        "def2-svpd" | "def2svpd" => ("def2-SVPD", DEF2_SVPD_JSON, BasisConvention::Spherical),
        "def2-tzvp" | "def2tzvp" => ("def2-TZVP", DEF2_TZVP_JSON, BasisConvention::Spherical),
        "def2-tzvpp" | "def2tzvpp" => ("def2-TZVPP", DEF2_TZVPP_JSON, BasisConvention::Spherical),
        "def2-tzvpd" | "def2tzvpd" => ("def2-TZVPD", DEF2_TZVPD_JSON, BasisConvention::Spherical),
        "lanl2dz" => ("LANL2DZ", LANL2DZ_JSON, BasisConvention::Spherical),
        "def2-universal-jkfit" | "def2universaljkfit" => (
            "def2-universal-JKFIT",
            AUX_DEF2_UNIVERSAL_JKFIT_JSON,
            BasisConvention::Spherical,
        ),
        "def2-svp-rifit" | "def2svprifit" => (
            "def2-SVP-RIFIT",
            AUX_DEF2_SVP_RIFIT_JSON,
            BasisConvention::Spherical,
        ),
        "def2-tzvp-rifit" | "def2tzvprifit" => (
            "def2-TZVP-RIFIT",
            AUX_DEF2_TZVP_RIFIT_JSON,
            BasisConvention::Spherical,
        ),
        "def2-tzvpp-rifit" | "def2tzvpprifit" => (
            "def2-TZVPP-RIFIT",
            AUX_DEF2_TZVPP_RIFIT_JSON,
            BasisConvention::Spherical,
        ),
        _ => {
            return Err(EngineError::InvalidBasisSet {
                basis: name.to_string(),
                reason: format!(
                    "basis set not in built-in library (supported orbital: {}; auxiliary: {})",
                    supported_builtin_bases().join(", "),
                    supported_builtin_aux_bases().join(", ")
                ),
            });
        }
    };
    let v: serde_json::Value =
        serde_json::from_str(json_str).map_err(|e| EngineError::Io(e.to_string()))?;
    let mut zs: Vec<u8> = v["elements"]
        .as_object()
        .map(|m| m.keys().filter_map(|k| k.parse::<u8>().ok()).collect())
        .unwrap_or_default();
    zs.sort_unstable();
    let mut max_l: u8 = 0;
    let mut total_shells: usize = 0;
    let mut total_funcs: usize = 0;
    let mut sample_lines = Vec::new();
    if let Some(elems) = v["elements"].as_object() {
        for &z in &zs {
            let el = &elems[&z.to_string()];
            let mut el_shells = 0usize;
            let mut el_funcs = 0usize;
            if let Some(shs) = el["electron_shells"].as_array() {
                for sh in shs {
                    if let Some(ams) = sh["angular_momentum"].as_array() {
                        let n_contr = sh["coefficients"].as_array().map_or(1, Vec::len);
                        let count = if ams.len() == 1 { n_contr } else { ams.len() };
                        for idx in 0..count {
                            let am = if ams.len() == 1 {
                                ams[0].as_u64().unwrap_or(0) as u8
                            } else {
                                ams[idx].as_u64().unwrap_or(0) as u8
                            };
                            max_l = max_l.max(am);
                            el_shells += 1;
                            el_funcs +=
                                crate::shell::AngularMomentum(am).function_count(default_conv);
                        }
                    }
                }
            }
            total_shells += el_shells;
            total_funcs += el_funcs;
            if matches!(z, 1 | 6 | 7 | 8 | 16 | 17) {
                let sym = quantum_types::Element::from_atomic_number(z).map_or("?", |e| e.symbol);
                sample_lines.push(format!(
                    "  {sym:>2} (Z={z:>2}): {el_shells:>2} shells, {el_funcs:>2} functions"
                ));
            }
        }
    }
    let retrieval = v["openqc_metadata"]["retrieval_date"]
        .as_str()
        .unwrap_or("bundled");
    let source = v["openqc_metadata"]["source"]
        .as_str()
        .unwrap_or("MolSSI Basis Set Exchange (https://www.basissetexchange.org)");
    let desc = v["description"].as_str().unwrap_or("");
    let role = v["openqc_metadata"]["role"].as_str().unwrap_or("orbital");
    let z_range = match (zs.first(), zs.last()) {
        (Some(a), Some(b)) => format!("Z={a}..{b} ({} elements)", zs.len()),
        _ => "none".into(),
    };
    let mut out = format!(
        "Basis: {canon}\nRole: {role}\nConvention: {default_conv:?}\nElements: {z_range}\nMax angular momentum: L={max_l} ({})\nTotals across elements: {total_shells} shells, {total_funcs} functions\nSource: {source} (retrieved {retrieval})\n",
        crate::shell::AngularMomentum(max_l).label()
    );
    if !desc.is_empty() {
        out.push_str(&format!("Description: {desc}\n"));
    }
    if !sample_lines.is_empty() {
        out.push_str("Common element counts:\n");
        for l in sample_lines {
            out.push_str(&l);
            out.push('\n');
        }
    }
    out.push_str("References: see crates/basis-sets/NOTICE (BSE primary citation: Pritchard et al., J. Chem. Inf. Model. 2019, 59, 4814-4820).");
    Ok(out)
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

    #[test]
    fn auxiliary_basis_sets_load_for_h_to_kr() {
        let kr = Element::from_symbol("Kr").unwrap();
        let fe = Element::from_symbol("Fe").unwrap();
        let mol = water();
        let heavy = Molecule::new(
            "FeKr",
            vec![
                Atom::from_angstrom(fe, [0.0, 0.0, 0.0]),
                Atom::from_angstrom(kr, [3.0, 0.0, 0.0]),
            ],
            Charge(0),
            SpinMultiplicity(1),
        )
        .unwrap();
        for &name in supported_builtin_aux_bases() {
            let b_w = load_builtin_aux_basis(name, &mol, None).unwrap();
            let b_h = load_builtin_aux_basis(name, &heavy, None).unwrap();
            assert!(b_w.n_basis() > 50, "{name} H2O n_aux={}", b_w.n_basis());
            assert!(b_h.n_basis() > 100, "{name} FeKr n_aux={}", b_h.n_basis());
            let sum = builtin_basis_summary(name).unwrap();
            assert!(sum.contains("Z=1..36"));
        }
    }
}

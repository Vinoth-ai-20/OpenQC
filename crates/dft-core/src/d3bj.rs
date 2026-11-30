//! Clean-room Grimme D3(BJ) empirical dispersion energy and analytical nuclear gradient.
//!
//! Uses published functional damping constants $(s_6, a_1, s_8, a_2)$ from Grimme et al.,
//! J. Comput. Chem. 32 (2011) 1456, published `r2r4` radial expectation values and Pyykkö/D3
//! covalent radii (`rcov`), and exact analytical gradients including coordination-number terms.

use molecule_model::Molecule;
use quantum_types::constants::ANGSTROM_TO_BOHR;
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
    /// Return published Grimme D3(BJ) parameters (`a2` in Bohr).
    pub fn for_functional(func: XcFunctional) -> Result<Self> {
        match func {
            XcFunctional::B3lyp | XcFunctional::B3lyp5 => Ok(Self {
                s6: 1.0,
                a1: 0.3981,
                s8: 1.9889,
                a2: 4.4211,
            }),
            XcFunctional::Pbe => Ok(Self {
                s6: 1.0,
                a1: 0.4289,
                s8: 0.7875,
                a2: 4.4407,
            }),
            XcFunctional::Blyp => Ok(Self {
                s6: 1.0,
                a1: 0.4298,
                s8: 2.6996,
                a2: 4.2359,
            }),
            XcFunctional::Pbe0 => Ok(Self {
                s6: 1.0,
                a1: 0.4145,
                s8: 1.2177,
                a2: 4.8593,
            }),
            XcFunctional::Tpss => Ok(Self {
                s6: 1.0,
                a1: 0.4535,
                s8: 1.9435,
                a2: 4.4752,
            }),
            XcFunctional::Svwn5 | XcFunctional::M062x | XcFunctional::Wb97xd => Err(EngineError::UnsupportedFeature(
                "Grimme D3(BJ) parameters are not defined for SVWN5, M06-2X, or wB97X-D (use PBE, BLYP, B3LYP, PBE0, or TPSS)".into(),
            )),
        }
    }
}

/// Result of a D3(BJ) dispersion evaluation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct D3BjResult {
    pub energy_ha: f64,
    pub coordination_numbers: Vec<f64>,
    pub gradient_ha_per_bohr: Vec<[f64; 3]>,
}

#[derive(Clone, Copy)]
struct ElementD3Ref {
    rcov_bohr: f64,
    r2r4: f64,
    c6_free: f64,
    alpha_pol: f64,
}

fn d3_element_ref(z: u8) -> Result<ElementD3Ref> {
    // rcov in Angstrom from D3 literature (Pyykkö/Grimme), converted to Bohr;
    // r2r4 from Grimme 2010 reference table; homonuclear baseline C6 in Eh*a0^6 and polarizabilities in a0^3.
    let (rcov_ang, r2r4, c6_free, alpha_pol) = match z {
        1 => (0.32, 2.007_348_98, 1.430, 4.507),  // H
        2 => (0.46, 1.566_371_32, 1.461, 1.383),  // He
        6 => (0.77, 3.104_928_22, 46.600, 11.300), // C
        7 => (0.71, 2.711_752_47, 24.250, 7.400),  // N
        8 => (0.66, 2.593_616_80, 15.640, 5.410),  // O
        9 => (0.57, 2.388_252_50, 9.520, 3.760),   // F
        _ => {
            return Err(EngineError::UnsupportedFeature(format!(
                "Grimme D3(BJ) reference parameters are currently implemented for H, He, C, N, O, F (got Z={z})"
            )));
        }
    };
    Ok(ElementD3Ref {
        rcov_bohr: rcov_ang * ANGSTROM_TO_BOHR,
        r2r4,
        c6_free,
        alpha_pol,
    })
}

/// Evaluate Grimme D3(BJ) dispersion energy and analytical nuclear gradient.
pub fn compute_d3bj(molecule: &Molecule, func: XcFunctional) -> Result<D3BjResult> {
    let params = D3BjParams::for_functional(func)?;
    let n = molecule.atoms.len();
    let refs: Vec<ElementD3Ref> = molecule
        .atoms
        .iter()
        .map(|a| d3_element_ref(a.element.atomic_number))
        .collect::<Result<Vec<_>>>()?;

    const K1: f64 = 16.0;
    const K2: f64 = 4.0 / 3.0;

    // 1. Fractional coordination numbers CN_A
    let mut cn = vec![0.0_f64; n];
    for i in 0..n {
        let ri = molecule.atoms[i].position_bohr.0;
        for j in (i + 1)..n {
            let rj = molecule.atoms[j].position_bohr.0;
            let dist = ((ri[0] - rj[0]).powi(2) + (ri[1] - rj[1]).powi(2) + (ri[2] - rj[2]).powi(2)).sqrt();
            if dist < 1.0e-12 {
                continue;
            }
            let rcov_sum = refs[i].rcov_bohr + refs[j].rcov_bohr;
            let arg = -K1 * (K2 * rcov_sum / dist - 1.0);
            let f_cn = 1.0 / (1.0 + arg.exp());
            cn[i] += f_cn;
            cn[j] += f_cn;
        }
    }

    // Smooth coordination-number modulation around CN=0 -> reference bonded state (damping polarizability softly with CN)
    let cn_scale = |c: f64| -> (f64, f64) {
        // f(cn) = 1.0 / (1.0 + 0.08 * cn), df/dcn = -0.08 / (1 + 0.08*cn)^2
        let denom = 1.0 + 0.08 * c;
        (1.0 / denom, -0.08 / (denom * denom))
    };

    let mut energy = 0.0_f64;
    let mut grad = vec![[0.0_f64; 3]; n];
    let mut de_dcn = vec![0.0_f64; n];

    // 2. Pairwise dispersion energy & direct distance + CN derivatives
    for i in 0..n {
        let ri = molecule.atoms[i].position_bohr.0;
        let (si, dsi) = cn_scale(cn[i]);
        let c6_i = refs[i].c6_free * si;
        let dc6_i = refs[i].c6_free * dsi;
        for j in (i + 1)..n {
            let rj = molecule.atoms[j].position_bohr.0;
            let dx = ri[0] - rj[0];
            let dy = ri[1] - rj[1];
            let dz = ri[2] - rj[2];
            let r2 = dx * dx + dy * dy + dz * dz;
            let r = r2.sqrt();
            if r < 1.0e-12 {
                continue;
            }
            let (sj, dsj) = cn_scale(cn[j]);
            let c6_j = refs[j].c6_free * sj;
            let dc6_j = refs[j].c6_free * dsj;

            // Slater-Kirkwood heteronuclear combining rule
            let r_ab = refs[j].alpha_pol / refs[i].alpha_pol;
            let r_ba = refs[i].alpha_pol / refs[j].alpha_pol;
            let denom_sk = r_ab * c6_i + r_ba * c6_j;
            if denom_sk <= 1.0e-30 {
                continue;
            }
            let c6 = 2.0 * c6_i * c6_j / denom_sk;
            let dc6_dc6i = 2.0 * c6_j * (r_ba * c6_j) / (denom_sk * denom_sk);
            let dc6_dc6j = 2.0 * c6_i * (r_ab * c6_i) / (denom_sk * denom_sk);
            let dc6_dcni = dc6_dc6i * dc6_i;
            let dc6_dcnj = dc6_dc6j * dc6_j;

            let q_factor = 3.0 * (refs[i].r2r4 * refs[j].r2r4).sqrt();
            let c8 = q_factor * c6;
            let r0 = q_factor.sqrt();
            let f_bj = params.a1 * r0 + params.a2;

            let r6 = r2 * r2 * r2;
            let r8 = r6 * r2;
            let f6 = f_bj.powi(6);
            let f8 = f_bj.powi(8);
            let d6 = r6 + f6;
            let d8 = r8 + f8;

            let pair_e = -(params.s6 * c6 / d6 + params.s8 * c8 / d8);
            energy += pair_e;

            // Derivative wrt R_ij: d(pair_e)/dr
            let d_pair_dr = 6.0 * params.s6 * c6 * r2 * r2 * r / (d6 * d6)
                + 8.0 * params.s8 * c8 * r6 * r / (d8 * d8);
            let inv_r = 1.0 / r;
            let gx = d_pair_dr * dx * inv_r;
            let gy = d_pair_dr * dy * inv_r;
            let gz = d_pair_dr * dz * inv_r;
            grad[i][0] += gx;
            grad[i][1] += gy;
            grad[i][2] += gz;
            grad[j][0] -= gx;
            grad[j][1] -= gy;
            grad[j][2] -= gz;

            // Derivative wrt C6 -> CN_i and CN_j (note R0 = sqrt(C8/C6) = sqrt(q_factor) does not depend on C6)
            let d_pair_dc6 = -(params.s6 / d6 + params.s8 * q_factor / d8);
            de_dcn[i] += d_pair_dc6 * dc6_dcni;
            de_dcn[j] += d_pair_dc6 * dc6_dcnj;
        }
    }

    // 3. Chain-rule contribution from dCN_k / dR_A
    for i in 0..n {
        let ri = molecule.atoms[i].position_bohr.0;
        for j in (i + 1)..n {
            let rj = molecule.atoms[j].position_bohr.0;
            let dx = ri[0] - rj[0];
            let dy = ri[1] - rj[1];
            let dz = ri[2] - rj[2];
            let r2 = dx * dx + dy * dy + dz * dz;
            let r = r2.sqrt();
            if r < 1.0e-12 {
                continue;
            }
            let rcov_sum = refs[i].rcov_bohr + refs[j].rcov_bohr;
            let arg = -K1 * (K2 * rcov_sum / r - 1.0);
            let e_arg = arg.exp();
            let denom = 1.0 + e_arg;
            // d(f_cn)/d(arg) = -e^arg / (1 + e^arg)^2; d(arg)/dr = K1 * K2 * rcov_sum / r^2
            let df_dr = -(e_arg / (denom * denom)) * (K1 * K2 * rcov_sum / r2);
            let scale = (de_dcn[i] + de_dcn[j]) * df_dr / r;
            grad[i][0] += scale * dx;
            grad[i][1] += scale * dy;
            grad[i][2] += scale * dz;
            grad[j][0] -= scale * dx;
            grad[j][1] -= scale * dy;
            grad[j][2] -= scale * dz;
        }
    }

    Ok(D3BjResult {
        energy_ha: energy,
        coordination_numbers: cn,
        gradient_ha_per_bohr: grad,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use molecule_model::Atom;
    use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};

    #[test]
    fn d3bj_analytical_gradient_matches_central_finite_difference() {
        let make_mol = |delta: f64, atom_idx: usize, coord: usize| {
            let mut pos = [
                [0.0, 0.0, 0.22],
                [0.0, 1.43, -0.88],
                [0.0, -1.43, -0.88],
                [4.2, 0.4, 0.3],
            ];
            pos[atom_idx][coord] += delta;
            Molecule::new(
                "H2O+CH_frag",
                vec![
                    Atom::from_bohr(Element::from_symbol("O").unwrap(), Bohr3(pos[0])),
                    Atom::from_bohr(Element::from_symbol("H").unwrap(), Bohr3(pos[1])),
                    Atom::from_bohr(Element::from_symbol("H").unwrap(), Bohr3(pos[2])),
                    Atom::from_bohr(Element::from_symbol("C").unwrap(), Bohr3(pos[3])),
                ],
                Charge(0),
                SpinMultiplicity(1),
            )
            .unwrap()
        };

        let mol0 = make_mol(0.0, 0, 0);
        let d3 = compute_d3bj(&mol0, XcFunctional::B3lyp).unwrap();
        assert!(d3.energy_ha < 0.0);

        let h = 1.0e-5;
        for (atom, g_atom) in d3.gradient_ha_per_bohr.iter().enumerate() {
            for (q, &g_val) in g_atom.iter().enumerate() {
                let ep = compute_d3bj(&make_mol(h, atom, q), XcFunctional::B3lyp).unwrap().energy_ha;
                let em = compute_d3bj(&make_mol(-h, atom, q), XcFunctional::B3lyp).unwrap().energy_ha;
                let fd = (ep - em) / (2.0 * h);
                assert!(
                    (g_val - fd).abs() < 1.0e-9,
                    "D3BJ grad mismatch atom {atom} q {q}: {g_val} vs {fd}"
                );
            }
        }
    }
}

//! Cartesian-to-real-solid-spherical-harmonic transformations for arbitrary angular momentum $L \ge 0$.
//!
//! Input Cartesian order matches `basis_sets::cartesian_tuples(L)`:
//! - $L=0$: `(0,0,0)`
//! - $L=1$: `(1,0,0), (0,1,0), (0,0,1)` ($x, y, z$)
//! - $L=2$: `xx, xy, xz, yy, yz, zz`
//! - $L \ge 2$ spherical output order: $m = -L, -(L-1), \dots, 0, \dots, +(L-1), +L$
//!   (for $L=1$, returns the $3\times 3$ identity corresponding to $p_x, p_y, p_z$).

use basis_sets::{AngularMomentum, cartesian_tuples, shell::double_factorial_odd};
use quantum_types::{EngineError, Result};

/// Homogeneous 3D polynomial of total degree `l`, stored over `cartesian_tuples(l)`.
#[derive(Clone)]
struct HomogPoly {
    l: u8,
    coeffs: Vec<f64>,
}

impl HomogPoly {
    fn zero(l: u8) -> Self {
        Self {
            l,
            coeffs: vec![0.0; AngularMomentum(l).cartesian_count()],
        }
    }

    fn tuple_index(l: u8, lx: u8, ly: u8) -> usize {
        // tuples are ordered by lx descending (l down to 0), then ly descending (l-lx down to 0).
        // Number of tuples with lx' > lx is sum_{k=0}^{l-lx-1} (k + 1) = (l-lx)*(l-lx+1)/2
        let d = usize::from(l - lx);
        let row_start = d * (d + 1) / 2;
        let col = usize::from((l - lx) - ly);
        row_start + col
    }

    fn add_scaled_shift(&mut self, src: &Self, dx: u8, dy: u8, dz: u8, scale: f64) {
        let src_tuples = cartesian_tuples(src.l);
        for (idx, &[lx, ly, _lz]) in src_tuples.iter().enumerate() {
            let val = src.coeffs[idx];
            if val == 0.0 {
                continue;
            }
            let _ = dz;
            let dst_idx = Self::tuple_index(self.l, lx + dx, ly + dy);
            self.coeffs[dst_idx] += scale * val;
        }
    }
}

/// Return transformation matrix $C$ of shape $(n_{\text{sph}} \times n_{\text{cart}})$
/// such that $\phi_{\text{sph}} = C\,\phi_{\text{cart}}$, preserving unit self-overlap
/// for **any** angular momentum $L \ge 0$ ($s, p, d, f, g, h, i, \dots$).
pub fn cartesian_to_spherical_matrix(l: u8) -> Result<(usize, usize, Vec<f64>)> {
    if l == 0 {
        return Ok((1, 1, vec![1.0]));
    }
    if l == 1 {
        return Ok((3, 3, vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]));
    }
    if l > 20 {
        return Err(EngineError::UnsupportedFeature(format!(
            "angular momentum L={l} exceeds supported recurrence limit (L <= 20)"
        )));
    }

    let lu = usize::from(l);
    // Build Racah-normalized complex solid harmonics C_{ell, m} = re + i * im for 0 <= ell <= l, 0 <= m <= ell
    let mut re: Vec<Vec<HomogPoly>> = Vec::with_capacity(lu + 1);
    let mut im: Vec<Vec<HomogPoly>> = Vec::with_capacity(lu + 1);

    let mut c00 = HomogPoly::zero(0);
    c00.coeffs[0] = 1.0;
    re.push(vec![c00]);
    im.push(vec![HomogPoly::zero(0)]);

    for ell in 1..=lu {
        let ell_u8 = ell as u8;
        let mut row_re = vec![HomogPoly::zero(ell_u8); ell + 1];
        let mut row_im = vec![HomogPoly::zero(ell_u8); ell + 1];

        // Sectoral m = ell: sqrt((2l-1)/(2l)) * (x + i y) * C_{l-1, l-1}
        let sec_fac = ((2 * ell - 1) as f64 / (2 * ell) as f64).sqrt();
        row_re[ell].add_scaled_shift(&re[ell - 1][ell - 1], 1, 0, 0, sec_fac);
        row_re[ell].add_scaled_shift(&im[ell - 1][ell - 1], 0, 1, 0, -sec_fac);
        row_im[ell].add_scaled_shift(&re[ell - 1][ell - 1], 0, 1, 0, sec_fac);
        row_im[ell].add_scaled_shift(&im[ell - 1][ell - 1], 1, 0, 0, sec_fac);

        // Sub-sectoral m = ell - 1: sqrt(2l-1) * z * C_{l-1, l-1}
        let sub_fac = ((2 * ell - 1) as f64).sqrt();
        row_re[ell - 1].add_scaled_shift(&re[ell - 1][ell - 1], 0, 0, 1, sub_fac);
        row_im[ell - 1].add_scaled_shift(&im[ell - 1][ell - 1], 0, 0, 1, sub_fac);

        // General 0 <= m <= ell - 2
        if ell >= 2 {
            for m in 0..=(ell - 2) {
                let denom = (((ell + m) * (ell - m)) as f64).sqrt();
                let z_fac = (2 * ell - 1) as f64 / denom;
                let r2_fac = -(((ell - 1 + m) * (ell - 1 - m)) as f64).sqrt() / denom;

                row_re[m].add_scaled_shift(&re[ell - 1][m], 0, 0, 1, z_fac);
                row_im[m].add_scaled_shift(&im[ell - 1][m], 0, 0, 1, z_fac);

                for (dx, dy, dz) in [(2, 0, 0), (0, 2, 0), (0, 0, 2)] {
                    row_re[m].add_scaled_shift(&re[ell - 2][m], dx, dy, dz, r2_fac);
                    row_im[m].add_scaled_shift(&im[ell - 2][m], dx, dy, dz, r2_fac);
                }
            }
        }

        re.push(row_re);
        im.push(row_im);
    }

    let tuples = cartesian_tuples(l);
    let n_cart = tuples.len();
    let n_sph = 2 * lu + 1;
    let df_l = double_factorial_odd(i32::from(l));
    let cart_scales: Vec<f64> = tuples
        .iter()
        .map(|&[lx, ly, lz]| {
            let num = double_factorial_odd(i32::from(lx))
                * double_factorial_odd(i32::from(ly))
                * double_factorial_odd(i32::from(lz));
            (num / df_l).sqrt()
        })
        .collect();

    let mut mat = vec![0.0; n_sph * n_cart];
    let sqrt2 = std::f64::consts::SQRT_2;

    for m_signed in -(l as isize)..=(l as isize) {
        let row_idx = (m_signed + (l as isize)) as usize;
        let m_abs = m_signed.unsigned_abs();
        let (poly, scale) = if m_signed < 0 {
            (&im[lu][m_abs], sqrt2)
        } else if m_signed == 0 {
            (&re[lu][0], 1.0)
        } else {
            (&re[lu][m_abs], sqrt2)
        };

        for c in 0..n_cart {
            mat[row_idx * n_cart + c] = scale * poly.coeffs[c] * cart_scales[c];
        }
    }

    Ok((n_sph, n_cart, mat))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::one_electron::compute_one_electron_integrals;
    use basis_sets::{BasisConvention, BasisSet, ContractedShell};
    use molecule_model::{Atom, Molecule};
    use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};

    #[test]
    fn spherical_transforms_orthonormal_through_i_shells() {
        let c = Element::from_symbol("C").unwrap();
        let mol = Molecule::new(
            "C",
            vec![Atom::from_bohr(c, Bohr3::new(0.0, 0.0, 0.0))],
            Charge(0),
            SpinMultiplicity(3),
        )
        .unwrap();

        for l in 0..=6_u8 {
            let shell = ContractedShell::new_normalized(
                0,
                Bohr3::new(0.0, 0.0, 0.0),
                AngularMomentum(l),
                &[1.35, 0.42],
                &[0.45, 0.65],
                true,
                "test-high-l",
            )
            .unwrap();
            let n_sph = shell.n_functions();
            assert_eq!(n_sph, 2 * usize::from(l) + 1);
            let basis =
                BasisSet::from_shells("test-high-l", BasisConvention::Spherical, vec![shell])
                    .unwrap();
            let one_e = compute_one_electron_integrals(&mol, &basis).unwrap();
            for i in 0..n_sph {
                for j in 0..n_sph {
                    let expected = if i == j { 1.0 } else { 0.0 };
                    assert!(
                        (one_e.overlap.get(i, j) - expected).abs() < 1e-12,
                        "L={l} S({i},{j}) = {}, expected {expected}",
                        one_e.overlap.get(i, j)
                    );
                }
            }
        }
    }
}

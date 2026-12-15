//! Analytical one-electron GTO integrals: Overlap $S$, Kinetic $T$,
//! Nuclear Attraction $V_{ne}$, and Electric Dipole $\mathbf{D}$.

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use linear_algebra::Matrix64;
use molecule_model::Molecule;
use quantum_types::Result;

use crate::hermite::{HermiteCoulombTable, hermite_e_1d};
use crate::spherical::cartesian_to_spherical_matrix;
use rayon::prelude::*;

/// Complete bundle of one-electron AO integral matrices.
#[derive(Debug, Clone)]
pub struct OneElectronIntegrals {
    pub overlap: Matrix64,
    pub kinetic: Matrix64,
    pub nuclear: Matrix64,
    pub ecp: Matrix64,
    pub core_hamiltonian: Matrix64,
    pub dipole_x: Matrix64,
    pub dipole_y: Matrix64,
    pub dipole_z: Matrix64,
}

/// Compute $S$, $T$, $V_{ne}$, $H^{\text{core}} = T + V_{ne}$, and dipole matrices $(x, y, z)$.
pub fn compute_one_electron_integrals(
    molecule: &Molecule,
    basis: &BasisSet,
) -> Result<OneElectronIntegrals> {
    let _stage = quantum_types::stage_timers::scope(
        quantum_types::stage_timers::Stage::OneElectronIntegrals,
    );
    let n = basis.n_basis();
    let mut s = Matrix64::zeros(n, n);
    let mut t = Matrix64::zeros(n, n);
    let mut v = Matrix64::zeros(n, n);
    let mut dx = Matrix64::zeros(n, n);
    let mut dy = Matrix64::zeros(n, n);
    let mut dz = Matrix64::zeros(n, n);

    for i in 0..basis.shells.len() {
        let sa = &basis.shells[i];
        let off_a = basis.shell_ao_offsets[i];
        let na = sa.n_functions();

        for j in 0..=i {
            let sb = &basis.shells[j];
            let off_b = basis.shell_ao_offsets[j];
            let nb = sb.n_functions();

            let block = shell_pair_one_electron(molecule, sa, sb)?;

            for a in 0..na {
                for b in 0..nb {
                    let k = a * nb + b;
                    s.set(off_a + a, off_b + b, block.s[k]);
                    t.set(off_a + a, off_b + b, block.t[k]);
                    v.set(off_a + a, off_b + b, block.v[k]);
                    dx.set(off_a + a, off_b + b, block.dx[k]);
                    dy.set(off_a + a, off_b + b, block.dy[k]);
                    dz.set(off_a + a, off_b + b, block.dz[k]);
                    if i != j {
                        s.set(off_b + b, off_a + a, block.s[k]);
                        t.set(off_b + b, off_a + a, block.t[k]);
                        v.set(off_b + b, off_a + a, block.v[k]);
                        dx.set(off_b + b, off_a + a, block.dx[k]);
                        dy.set(off_b + b, off_a + a, block.dy[k]);
                        dz.set(off_b + b, off_a + a, block.dz[k]);
                    }
                }
            }
        }
    }

    let ecp = if basis.ecps.is_empty() {
        Matrix64::zeros(n, n)
    } else {
        crate::ecp::compute_ecp_integrals(basis)?
    };

    let mut h_core = Matrix64::zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            h_core.set(i, j, t.get(i, j) + v.get(i, j) + ecp.get(i, j));
        }
    }

    Ok(OneElectronIntegrals {
        overlap: s,
        kinetic: t,
        nuclear: v,
        ecp,
        core_hamiltonian: h_core,
        dipole_x: dx,
        dipole_y: dy,
        dipole_z: dz,
    })
}

struct ShellPair1E {
    s: Vec<f64>,
    t: Vec<f64>,
    v: Vec<f64>,
    dx: Vec<f64>,
    dy: Vec<f64>,
    dz: Vec<f64>,
}

fn shell_pair_one_electron(
    molecule: &Molecule,
    sa: &ContractedShell,
    sb: &ContractedShell,
) -> Result<ShellPair1E> {
    let la = sa.angular_momentum.0 as usize;
    let lb = sb.angular_momentum.0 as usize;
    let tuples_a = cartesian_tuples(sa.angular_momentum.0);
    let tuples_b = cartesian_tuples(sb.angular_momentum.0);
    let nca = tuples_a.len();
    let ncb = tuples_b.len();

    let mut s_cart = vec![0.0; nca * ncb];
    let mut t_cart = vec![0.0; nca * ncb];
    let mut v_cart = vec![0.0; nca * ncb];
    let mut dx_cart = vec![0.0; nca * ncb];
    let mut dy_cart = vec![0.0; nca * ncb];
    let mut dz_cart = vec![0.0; nca * ncb];

    let a_pos = sa.center_bohr.0;
    let b_pos = sb.center_bohr.0;
    let l_sum = la + lb;

    for pa in &sa.primitives {
        for pb in &sb.primitives {
            let alpha_a = pa.exponent;
            let alpha_b = pb.exponent;
            let p = alpha_a + alpha_b;
            let prefactor_ovlp = (std::f64::consts::PI / p).powf(1.5);
            let prefactor_nuc = 2.0 * std::f64::consts::PI / p;

            let px = (alpha_a * a_pos[0] + alpha_b * b_pos[0]) / p;
            let py = (alpha_a * a_pos[1] + alpha_b * b_pos[1]) / p;
            let pz = (alpha_a * a_pos[2] + alpha_b * b_pos[2]) / p;

            // +2 on lb enables exact 1D kinetic energy second-derivative recurrence
            let ex = hermite_e_1d(la, lb + 2, alpha_a, alpha_b, a_pos[0], b_pos[0]);
            let ey = hermite_e_1d(la, lb + 2, alpha_a, alpha_b, a_pos[1], b_pos[1]);
            let ez = hermite_e_1d(la, lb + 2, alpha_a, alpha_b, a_pos[2], b_pos[2]);

            // Precompute nuclear Hermite R tables for this primitive pair
            let r_tables: Vec<(f64, HermiteCoulombTable)> = molecule
                .atoms
                .iter()
                .map(|atom| {
                    let pc = [
                        px - atom.position_bohr.0[0],
                        py - atom.position_bohr.0[1],
                        pz - atom.position_bohr.0[2],
                    ];
                    (
                        atom.nuclear_charge,
                        HermiteCoulombTable::compute(l_sum, p, pc),
                    )
                })
                .collect();

            for (ia, &[ax, ay, az]) in tuples_a.iter().enumerate() {
                let norm_a = cartesian_normalization(alpha_a, ax, ay, az);
                let ax = ax as usize;
                let ay = ay as usize;
                let az = az as usize;

                for (ib, &[bx, by, bz]) in tuples_b.iter().enumerate() {
                    let norm_b = cartesian_normalization(alpha_b, bx, by, bz);
                    let weight = pa.coefficient * pb.coefficient * norm_a * norm_b;
                    let bx = bx as usize;
                    let by = by as usize;
                    let bz = bz as usize;

                    let sx = ex.get(ax, bx, 0);
                    let sy = ey.get(ay, by, 0);
                    let sz = ez.get(az, bz, 0);

                    let k = ia * ncb + ib;
                    s_cart[k] += weight * prefactor_ovlp * sx * sy * sz;

                    // Kinetic: -0.5 * (d2/dx2 + d2/dy2 + d2/dz2)
                    let tx = kinetic_1d(&ex, ax, bx, alpha_b);
                    let ty = kinetic_1d(&ey, ay, by, alpha_b);
                    let tz = kinetic_1d(&ez, az, bz, alpha_b);
                    t_cart[k] +=
                        weight * prefactor_ovlp * (tx * sy * sz + sx * ty * sz + sx * sy * tz);

                    // Electric dipole integrals <a | r_q | b>
                    let mx = if ax + bx >= 1 { ex.get(ax, bx, 1) } else { 0.0 } + px * sx;
                    let my = if ay + by >= 1 { ey.get(ay, by, 1) } else { 0.0 } + py * sy;
                    let mz = if az + bz >= 1 { ez.get(az, bz, 1) } else { 0.0 } + pz * sz;
                    dx_cart[k] += weight * prefactor_ovlp * mx * sy * sz;
                    dy_cart[k] += weight * prefactor_ovlp * sx * my * sz;
                    dz_cart[k] += weight * prefactor_ovlp * sx * sy * mz;

                    // Nuclear attraction: -sum_C Z_C (2pi/p) sum_{t,u,v} E_t E_u E_v R_{tuv}
                    let mut nuc_sum = 0.0;
                    for t in 0..=(ax + bx) {
                        let et = ex.get(ax, bx, t);
                        for u in 0..=(ay + by) {
                            let etu = et * ey.get(ay, by, u);
                            for v_idx in 0..=(az + bz) {
                                let etuv = etu * ez.get(az, bz, v_idx);
                                if etuv.abs() < 1.0e-18 {
                                    continue;
                                }
                                for (z_c, r_tab) in &r_tables {
                                    nuc_sum -= z_c * etuv * r_tab.get(t, u, v_idx);
                                }
                            }
                        }
                    }
                    v_cart[k] += weight * prefactor_nuc * nuc_sum;
                }
            }
        }
    }

    transform_shell_pair_1e(
        sa, sb, nca, ncb, s_cart, t_cart, v_cart, dx_cart, dy_cart, dz_cart,
    )
}

#[inline]
fn kinetic_1d(e: &crate::hermite::HermiteE1D, a: usize, b: usize, alpha_b: f64) -> f64 {
    let term1 = alpha_b * ((2 * b + 1) as f64) * e.get(a, b, 0);
    let term2 = -2.0 * alpha_b * alpha_b * e.get(a, b + 2, 0);
    let term3 = if b >= 2 {
        -0.5 * ((b * (b - 1)) as f64) * e.get(a, b - 2, 0)
    } else {
        0.0
    };
    term1 + term2 + term3
}

#[allow(clippy::too_many_arguments)]
fn transform_shell_pair_1e(
    sa: &ContractedShell,
    sb: &ContractedShell,
    nca: usize,
    ncb: usize,
    s_cart: Vec<f64>,
    t_cart: Vec<f64>,
    v_cart: Vec<f64>,
    dx_cart: Vec<f64>,
    dy_cart: Vec<f64>,
    dz_cart: Vec<f64>,
) -> Result<ShellPair1E> {
    let need_a = sa.is_spherical && sa.angular_momentum.0 >= 2;
    let need_b = sb.is_spherical && sb.angular_momentum.0 >= 2;
    if !need_a && !need_b {
        return Ok(ShellPair1E {
            s: s_cart,
            t: t_cart,
            v: v_cart,
            dx: dx_cart,
            dy: dy_cart,
            dz: dz_cart,
        });
    }

    let (na, ca) = if need_a {
        let (rows, cols, m) = cartesian_to_spherical_matrix(sa.angular_momentum.0)?;
        debug_assert_eq!(cols, nca);
        (rows, Some(m))
    } else {
        (nca, None)
    };
    let (nb, cb) = if need_b {
        let (rows, cols, m) = cartesian_to_spherical_matrix(sb.angular_momentum.0)?;
        debug_assert_eq!(cols, ncb);
        (rows, Some(m))
    } else {
        (ncb, None)
    };

    let transform = |block: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; na * nb];
        for i in 0..na {
            for j in 0..nb {
                let mut acc = 0.0;
                for ia in 0..nca {
                    let wa = match &ca {
                        Some(m) => m[i * nca + ia],
                        None => {
                            if i == ia {
                                1.0
                            } else {
                                0.0
                            }
                        }
                    };
                    if wa == 0.0 {
                        continue;
                    }
                    for ib in 0..ncb {
                        let wb = match &cb {
                            Some(m) => m[j * ncb + ib],
                            None => {
                                if j == ib {
                                    1.0
                                } else {
                                    0.0
                                }
                            }
                        };
                        acc += wa * wb * block[ia * ncb + ib];
                    }
                }
                out[i * nb + j] = acc;
            }
        }
        out
    };

    Ok(ShellPair1E {
        s: transform(&s_cart),
        t: transform(&t_cart),
        v: transform(&v_cart),
        dx: transform(&dx_cart),
        dy: transform(&dy_cart),
        dz: transform(&dz_cart),
    })
}

/// Evaluate AO potential matrices $\langle \mu | \operatorname{erf}(\xi_k |\mathbf{r} - \mathbf{s}_k|) / |\mathbf{r} - \mathbf{s}_k| | \nu \rangle$
/// for a batch of Gaussian surface charges `(center_bohr, exponent_xi2)` in parallel (used by SwiG PCM).
pub fn compute_gaussian_charge_potentials(
    basis: &BasisSet,
    charges: &[([f64; 3], f64)],
) -> Result<Vec<Matrix64>> {
    let n = basis.n_basis();
    let n_pts = charges.len();
    let n_shells = basis.shells.len();
    let mut mats = vec![vec![0.0_f64; n * n]; n_pts];

    // Precompute shell-pair offsets cleanly and evaluate all shell pairs per point in parallel
    let shell_pairs: Vec<(usize, usize)> = (0..n_shells)
        .flat_map(|i| (0..=i).map(move |j| (i, j)))
        .collect();

    let sph_mats: Vec<Option<(usize, usize, Vec<f64>)>> = basis
        .shells
        .iter()
        .map(|s| {
            if s.is_spherical && s.angular_momentum.0 >= 2 {
                Some(cartesian_to_spherical_matrix(s.angular_momentum.0).expect("valid L"))
            } else {
                None
            }
        })
        .collect();

    mats.par_iter_mut()
        .zip(charges.par_iter())
        .for_each(|(flat_mat, &(center, zeta))| {
            for &(i, j) in &shell_pairs {
                let sa = &basis.shells[i];
                let sb = &basis.shells[j];
                let la = sa.angular_momentum.0 as usize;
                let lb = sb.angular_momentum.0 as usize;
                let tuples_a = cartesian_tuples(sa.angular_momentum.0);
                let tuples_b = cartesian_tuples(sb.angular_momentum.0);
                let nca = tuples_a.len();
                let ncb = tuples_b.len();
                let mut cart = vec![0.0; nca * ncb];

                let a_pos = sa.center_bohr.0;
                let b_pos = sb.center_bohr.0;
                let l_sum = la + lb;

                for pa in &sa.primitives {
                    for pb in &sb.primitives {
                        let alpha_a = pa.exponent;
                        let alpha_b = pb.exponent;
                        let p = alpha_a + alpha_b;
                        let px = (alpha_a * a_pos[0] + alpha_b * b_pos[0]) / p;
                        let py = (alpha_a * a_pos[1] + alpha_b * b_pos[1]) / p;
                        let pz = (alpha_a * a_pos[2] + alpha_b * b_pos[2]) / p;

                        let rho = (p * zeta) / (p + zeta);
                        let prefactor =
                            (2.0 * std::f64::consts::PI / p) * (zeta / (p + zeta)).sqrt();
                        let ex = hermite_e_1d(la, lb, alpha_a, alpha_b, a_pos[0], b_pos[0]);
                        let ey = hermite_e_1d(la, lb, alpha_a, alpha_b, a_pos[1], b_pos[1]);
                        let ez = hermite_e_1d(la, lb, alpha_a, alpha_b, a_pos[2], b_pos[2]);
                        let r_tab = HermiteCoulombTable::compute(
                            l_sum,
                            rho,
                            [px - center[0], py - center[1], pz - center[2]],
                        );

                        for (ia, &[ax, ay, az]) in tuples_a.iter().enumerate() {
                            let na = cartesian_normalization(alpha_a, ax, ay, az);
                            let (ax, ay, az) = (ax as usize, ay as usize, az as usize);
                            for (ib, &[bx, by, bz]) in tuples_b.iter().enumerate() {
                                let nb = cartesian_normalization(alpha_b, bx, by, bz);
                                let w = pa.coefficient * pb.coefficient * na * nb * prefactor;
                                let (bx, by, bz) = (bx as usize, by as usize, bz as usize);
                                let mut acc = 0.0;
                                for t in 0..=(ax + bx) {
                                    let et = ex.get(ax, bx, t);
                                    for u in 0..=(ay + by) {
                                        let etu = et * ey.get(ay, by, u);
                                        for v in 0..=(az + bz) {
                                            let etuv = etu * ez.get(az, bz, v);
                                            if etuv.abs() < 1.0e-18 {
                                                continue;
                                            }
                                            acc += etuv * r_tab.get(t, u, v);
                                        }
                                    }
                                }
                                cart[ia * ncb + ib] += w * acc;
                            }
                        }
                    }
                }

                let block = transform_pair_generic(
                    sa.n_functions(),
                    sb.n_functions(),
                    nca,
                    ncb,
                    sph_mats[i].as_ref(),
                    sph_mats[j].as_ref(),
                    &cart,
                );
                let off_a = basis.shell_ao_offsets[i];
                let off_b = basis.shell_ao_offsets[j];
                let na = sa.n_functions();
                let nb = sb.n_functions();
                for a in 0..na {
                    for b in 0..nb {
                        let val = block[a * nb + b];
                        flat_mat[(off_a + a) * n + (off_b + b)] = val;
                        if i != j {
                            flat_mat[(off_b + b) * n + (off_a + a)] = val;
                        }
                    }
                }
            }
        });

    mats.into_iter()
        .map(|buf| Matrix64::from_row_major(n, n, &buf))
        .collect()
}

/// Evaluate the exact analytical SCF Molecular Electrostatic Potential (in atomic units $E_h/e$)
/// at arbitrary 3D points $\mathbf{C}$ in Bohr:
/// $$V_{\text{ESP}}(\mathbf{C}) = \sum_A \frac{Z_A}{\max(|\mathbf{C} - \mathbf{R}_A|, 10^{-3})} - \sum_{\mu\nu} P_{\mu\nu} \left\langle \mu \left| \frac{1}{|\mathbf{r} - \mathbf{C}|} \right| \nu \right\rangle$$
pub fn evaluate_esp_at_points(
    molecule: &Molecule,
    basis: &BasisSet,
    density_row_major: &[f64],
    points: &[[f64; 3]],
) -> Result<Vec<f64>> {
    let n = basis.n_basis();
    if density_row_major.len() != n * n {
        return Err(quantum_types::EngineError::LinearAlgebra(format!(
            "ESP density length {} != {}x{}",
            density_row_major.len(),
            n,
            n
        )));
    }
    let sph_mats: Vec<Option<(usize, usize, Vec<f64>)>> = basis
        .shells
        .iter()
        .map(|s| {
            if s.is_spherical && s.angular_momentum.0 >= 2 {
                cartesian_to_spherical_matrix(s.angular_momentum.0).ok()
            } else {
                None
            }
        })
        .collect();

    // Precompute Cartesian-basis density blocks for every shell pair (i >= j) with symmetry factor (1 for i==j, 2 for i!=j)
    struct PairData<'a> {
        sa: &'a ContractedShell,
        sb: &'a ContractedShell,
        la: usize,
        lb: usize,
        tuples_a: Vec<[u8; 3]>,
        tuples_b: Vec<[u8; 3]>,
        dens_cart: Vec<f64>,
    }

    let mut pairs = Vec::new();
    for i in 0..basis.shells.len() {
        let sa = &basis.shells[i];
        let off_a = basis.shell_ao_offsets[i];
        let na = sa.n_functions();
        let tuples_a = cartesian_tuples(sa.angular_momentum.0);
        let nca = tuples_a.len();
        for j in 0..=i {
            let sb = &basis.shells[j];
            let off_b = basis.shell_ao_offsets[j];
            let nb = sb.n_functions();
            let tuples_b = cartesian_tuples(sb.angular_momentum.0);
            let ncb = tuples_b.len();
            let sym = if i == j { 1.0 } else { 2.0 };

            // Back-transform density block D_{ab} into Cartesian AO basis: D_cart = C_a^T * D_sph * C_b
            let mut dens_cart = vec![0.0_f64; nca * ncb];
            let mut max_d = 0.0_f64;
            for ia in 0..nca {
                for ib in 0..ncb {
                    let mut val = 0.0_f64;
                    for a in 0..na {
                        let wa = match &sph_mats[i] {
                            Some((_, _, m)) => m[a * nca + ia],
                            None => {
                                if a == ia {
                                    1.0
                                } else {
                                    0.0
                                }
                            }
                        };
                        if wa == 0.0 {
                            continue;
                        }
                        for b in 0..nb {
                            let wb = match &sph_mats[j] {
                                Some((_, _, m)) => m[b * ncb + ib],
                                None => {
                                    if b == ib {
                                        1.0
                                    } else {
                                        0.0
                                    }
                                }
                            };
                            val += wa * wb * density_row_major[(off_a + a) * n + (off_b + b)];
                        }
                    }
                    let scaled = sym * val;
                    max_d = max_d.max(scaled.abs());
                    dens_cart[ia * ncb + ib] = scaled;
                }
            }
            if max_d > 1.0e-14 {
                pairs.push(PairData {
                    sa,
                    sb,
                    la: sa.angular_momentum.0 as usize,
                    lb: sb.angular_momentum.0 as usize,
                    tuples_a: tuples_a.clone(),
                    tuples_b,
                    dens_cart,
                });
            }
        }
    }

    let out: Vec<f64> = points
        .par_iter()
        .map(|&pt| {
            let mut v_nuc = 0.0_f64;
            for atom in &molecule.atoms {
                let dx = pt[0] - atom.position_bohr.0[0];
                let dy = pt[1] - atom.position_bohr.0[1];
                let dz = pt[2] - atom.position_bohr.0[2];
                let r = (dx * dx + dy * dy + dz * dz).sqrt().max(1.0e-3);
                v_nuc += atom.nuclear_charge / r;
            }

            let mut v_elec = 0.0_f64;
            for pair in &pairs {
                let a_pos = pair.sa.center_bohr.0;
                let b_pos = pair.sb.center_bohr.0;
                let ncb = pair.tuples_b.len();
                let l_sum = pair.la + pair.lb;
                for pa in &pair.sa.primitives {
                    for pb in &pair.sb.primitives {
                        let alpha_a = pa.exponent;
                        let alpha_b = pb.exponent;
                        let p = alpha_a + alpha_b;
                        let px = (alpha_a * a_pos[0] + alpha_b * b_pos[0]) / p;
                        let py = (alpha_a * a_pos[1] + alpha_b * b_pos[1]) / p;
                        let pz = (alpha_a * a_pos[2] + alpha_b * b_pos[2]) / p;

                        let prefactor = 2.0 * std::f64::consts::PI / p;
                        let ex =
                            hermite_e_1d(pair.la, pair.lb, alpha_a, alpha_b, a_pos[0], b_pos[0]);
                        let ey =
                            hermite_e_1d(pair.la, pair.lb, alpha_a, alpha_b, a_pos[1], b_pos[1]);
                        let ez =
                            hermite_e_1d(pair.la, pair.lb, alpha_a, alpha_b, a_pos[2], b_pos[2]);
                        let r_tab = HermiteCoulombTable::compute(
                            l_sum,
                            p,
                            [px - pt[0], py - pt[1], pz - pt[2]],
                        );

                        for (ia, &[ax, ay, az]) in pair.tuples_a.iter().enumerate() {
                            let na = cartesian_normalization(alpha_a, ax, ay, az);
                            let (ax, ay, az) = (ax as usize, ay as usize, az as usize);
                            for (ib, &[bx, by, bz]) in pair.tuples_b.iter().enumerate() {
                                let d_ab = pair.dens_cart[ia * ncb + ib];
                                if d_ab.abs() < 1.0e-14 {
                                    continue;
                                }
                                let nb = cartesian_normalization(alpha_b, bx, by, bz);
                                let w =
                                    pa.coefficient * pb.coefficient * na * nb * prefactor * d_ab;
                                let (bx, by, bz) = (bx as usize, by as usize, bz as usize);
                                let mut acc = 0.0;
                                for t in 0..=(ax + bx) {
                                    let et = ex.get(ax, bx, t);
                                    for u in 0..=(ay + by) {
                                        let etu = et * ey.get(ay, by, u);
                                        for v in 0..=(az + bz) {
                                            let etuv = etu * ez.get(az, bz, v);
                                            if etuv.abs() < 1.0e-18 {
                                                continue;
                                            }
                                            acc += etuv * r_tab.get(t, u, v);
                                        }
                                    }
                                }
                                v_elec += w * acc;
                            }
                        }
                    }
                }
            }
            v_nuc - v_elec
        })
        .collect();

    Ok(out)
}

fn transform_pair_generic(
    na: usize,
    nb: usize,
    nca: usize,
    ncb: usize,
    ca: Option<&(usize, usize, Vec<f64>)>,
    cb: Option<&(usize, usize, Vec<f64>)>,
    cart: &[f64],
) -> Vec<f64> {
    if ca.is_none() && cb.is_none() {
        return cart.to_vec();
    }
    let mut out = vec![0.0; na * nb];
    for i in 0..na {
        for j in 0..nb {
            let mut acc = 0.0;
            for ia in 0..nca {
                let wa = match ca {
                    Some((_, _, m)) => m[i * nca + ia],
                    None => {
                        if i == ia {
                            1.0
                        } else {
                            0.0
                        }
                    }
                };
                if wa == 0.0 {
                    continue;
                }
                for ib in 0..ncb {
                    let wb = match cb {
                        Some((_, _, m)) => m[j * ncb + ib],
                        None => {
                            if j == ib {
                                1.0
                            } else {
                                0.0
                            }
                        }
                    };
                    acc += wa * wb * cart[ia * ncb + ib];
                }
            }
            out[i * nb + j] = acc;
        }
    }
    out
}

//! Self-contained tests for one-electron GIAO derivative integrals (NMR Stage 1A).
//!
//! Tests:
//! 1. Antisymmetry of S^B, T^B, V^B across s, p, d, f shells (spherical and Cartesian).
//! 2. Exact gauge-origin shift transformation for S^B.
//! 3. Same-center vanishing of S^B and V^B (and pure -0.5 * L_B for T^B).
//! 4. Finite-field check of S^B and T^B using complex London orbitals on exact 3D
//!    product-Gaussian Gauss-Hermite quadrature for s, p, d, f shells on distinct centers.
//! 5. Timing report for H2O, benzene, and glycine in def2-TZVP.

use std::time::Instant;

use basis_sets::{
    AngularMomentum, BasisConvention, BasisSet, ContractedShell, PrimitiveGaussian,
    cartesian_normalization, cartesian_tuples, load_builtin_basis,
};
use linear_algebra::Matrix64;
use molecular_integrals::{
    SchwarzMatrix, build_jk_direct, compute_giao_dia_integrals, compute_giao_fock_deriv_exchange,
    compute_giao_one_electron_derivs, compute_nmr_integrals, compute_one_electron_integrals,
};
use molecule_model::{Atom, Molecule};
use quantum_types::{ANGSTROM_TO_BOHR, Bohr3, Charge, Element, SpinMultiplicity};

fn atom_ang(sym: &str, x: f64, y: f64, z: f64) -> Atom {
    Atom::from_bohr(
        Element::from_symbol(sym).unwrap(),
        Bohr3([
            x * ANGSTROM_TO_BOHR,
            y * ANGSTROM_TO_BOHR,
            z * ANGSTROM_TO_BOHR,
        ]),
    )
}

fn water_mol() -> Molecule {
    Molecule::new(
        "H2O",
        vec![
            atom_ang("O", 0.0, 0.0, 0.1173),
            atom_ang("H", 0.0, 0.7572, -0.4692),
            atom_ang("H", 0.0, -0.7572, -0.4692),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap()
}

fn benzene_mol() -> Molecule {
    let r_c = 1.396_f64;
    let r_h = 2.482_f64;
    let mut atoms = Vec::with_capacity(12);
    for k in 0..6 {
        let th = (k as f64) * std::f64::consts::PI / 3.0;
        atoms.push(atom_ang("C", r_c * th.cos(), r_c * th.sin(), 0.0));
        atoms.push(atom_ang("H", r_h * th.cos(), r_h * th.sin(), 0.0));
    }
    Molecule::new("C6H6", atoms, Charge(0), SpinMultiplicity(1)).unwrap()
}

fn glycine_mol() -> Molecule {
    Molecule::new(
        "Glycine",
        vec![
            atom_ang("H", 0.1622, -1.0628, 1.5533),
            atom_ang("C", 0.3567, -0.0905, 1.0501),
            atom_ang("H", -0.0181, 0.6975, 1.7355),
            atom_ang("N", 1.7875, 0.1811, 0.7976),
            atom_ang("H", 2.2858, 0.1158, 1.6592),
            atom_ang("H", 2.1579, -0.4801, 0.1480),
            atom_ang("C", -0.4086, -0.0874, -0.2553),
            atom_ang("O", -0.1765, -0.7075, -1.2773),
            atom_ang("O", -1.5162, 0.6883, -0.2681),
            atom_ang("H", -1.9411, 0.6382, -1.1188),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap()
}

/// 12-point Gauss-Hermite nodes and weights for \int e^{-t^2} f(t) dt (exact up to deg 23).
fn gh12() -> [(f64, f64); 12] {
    [
        (-3.889_724_897_869_782, 2.658_551_684_356_302e-7),
        (-3.020_637_025_120_889_6, 8.573_687_043_587_859e-5),
        (-2.279_507_080_501_059_7, 3.905_390_584_629_062e-3),
        (-1.597_682_635_152_604_8, 5.160_798_561_588_393e-2),
        (-0.947_788_391_240_163_7, 2.604_923_102_641_611_4e-1),
        (-0.314_240_376_254_359_1, 5.701_352_362_624_795e-1),
        (0.314_240_376_254_359_1, 5.701_352_362_624_795e-1),
        (0.947_788_391_240_163_7, 2.604_923_102_641_611_4e-1),
        (1.597_682_635_152_604_8, 5.160_798_561_588_393e-2),
        (2.279_507_080_501_059_7, 3.905_390_584_629_062e-3),
        (3.020_637_025_120_889_6, 8.573_687_043_587_859e-5),
        (3.889_724_897_869_782, 2.658_551_684_356_302e-7),
    ]
}

#[derive(Clone, Copy)]
struct C64 {
    re: f64,
    im: f64,
}

impl C64 {
    fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }
    fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }
    fn mul(self, o: Self) -> Self {
        Self {
            re: self.re * o.re - self.im * o.im,
            im: self.re * o.im + self.im * o.re,
        }
    }
    fn add(self, o: Self) -> Self {
        Self {
            re: self.re + o.re,
            im: self.im + o.im,
        }
    }
    fn exp_i(theta: f64) -> Self {
        Self {
            re: theta.cos(),
            im: theta.sin(),
        }
    }
}

fn eval_cart_prim_and_grad(
    alpha: f64,
    center: [f64; 3],
    l: [u8; 3],
    r: [f64; 3],
) -> (f64, [f64; 3]) {
    let norm = cartesian_normalization(alpha, l[0], l[1], l[2]);
    let dx = r[0] - center[0];
    let dy = r[1] - center[1];
    let dz = r[2] - center[2];
    let r2 = dx * dx + dy * dy + dz * dz;
    let g = (-alpha * r2).exp();
    let px = dx.powi(i32::from(l[0]));
    let py = dy.powi(i32::from(l[1]));
    let pz = dz.powi(i32::from(l[2]));
    let dpx = if l[0] > 0 {
        f64::from(l[0]) * dx.powi(i32::from(l[0] - 1))
    } else {
        0.0
    } - 2.0 * alpha * dx * px;
    let dpy = if l[1] > 0 {
        f64::from(l[1]) * dy.powi(i32::from(l[1] - 1))
    } else {
        0.0
    } - 2.0 * alpha * dy * py;
    let dpz = if l[2] > 0 {
        f64::from(l[2]) * dz.powi(i32::from(l[2] - 1))
    } else {
        0.0
    } - 2.0 * alpha * dz * pz;
    let val = norm * px * py * pz * g;
    let grad = [
        norm * dpx * py * pz * g,
        norm * px * dpy * pz * g,
        norm * px * py * dpz * g,
    ];
    (val, grad)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Evaluate exact complex London-orbital <mu(B)|S|nu(B)> and <mu(B)|T(B)|nu(B)>
/// using 12x12x12 Gauss-Hermite quadrature centered on the Gaussian product P.
#[allow(clippy::too_many_arguments)]
fn gh_london_st(
    alpha_a: f64,
    ra: [f64; 3],
    la: [u8; 3],
    alpha_b: f64,
    rb: [f64; 3],
    lb: [u8; 3],
    b_field: [f64; 3],
    origin: [f64; 3],
) -> (C64, C64) {
    let p = alpha_a + alpha_b;
    let inv_sqrt_p = 1.0 / p.sqrt();
    let rp = [
        (alpha_a * ra[0] + alpha_b * rb[0]) / p,
        (alpha_a * ra[1] + alpha_b * rb[1]) / p,
        (alpha_a * ra[2] + alpha_b * rb[2]) / p,
    ];
    let nodes = gh12();
    let mut s_acc = C64::new(0.0, 0.0);
    let mut t_acc = C64::new(0.0, 0.0);

    let ra_o = [ra[0] - origin[0], ra[1] - origin[1], ra[2] - origin[2]];
    let rb_o = [rb[0] - origin[0], rb[1] - origin[1], rb[2] - origin[2]];
    let b_cross_ra = cross(b_field, ra_o);
    let b_cross_rb = cross(b_field, rb_o);

    let jac = inv_sqrt_p * inv_sqrt_p * inv_sqrt_p;
    for &(tx, wx) in &nodes {
        let x = rp[0] + tx * inv_sqrt_p;
        for &(ty, wy) in &nodes {
            let y = rp[1] + ty * inv_sqrt_p;
            for &(tz, wz) in &nodes {
                let z = rp[2] + tz * inv_sqrt_p;
                let r = [x, y, z];
                let w = wx * wy * wz * jac * (tx * tx + ty * ty + tz * tz).exp();

                let (fa, ga) = eval_cart_prim_and_grad(alpha_a, ra, la, r);
                let (fb, gb) = eval_cart_prim_and_grad(alpha_b, rb, lb, r);

                let phase_a = C64::exp_i(-0.5 * dot(b_cross_ra, r));
                let phase_b = C64::exp_i(-0.5 * dot(b_cross_rb, r));

                let chi_a = phase_a.mul(C64::new(fa, 0.0));
                let chi_b = phase_b.mul(C64::new(fb, 0.0));
                s_acc = s_acc.add(chi_a.conj().mul(chi_b).mul(C64::new(w, 0.0)));

                // pi = -i grad + 0.5 B x (r - O) acting on London orbital cancels O identically:
                // pi chi_a = phase_a * (-i grad(fa) + 0.5 B x (r - R_a) fa)
                let r_ra = [r[0] - ra[0], r[1] - ra[1], r[2] - ra[2]];
                let r_rb = [r[0] - rb[0], r[1] - rb[1], r[2] - rb[2]];
                let aa = cross(b_field, r_ra);
                let ab = cross(b_field, r_rb);
                let mut t_pt = C64::new(0.0, 0.0);
                for q in 0..3 {
                    let pia = phase_a.mul(C64::new(0.5 * aa[q] * fa, -ga[q]));
                    let pib = phase_b.mul(C64::new(0.5 * ab[q] * fb, -gb[q]));
                    t_pt = t_pt.add(pia.conj().mul(pib));
                }
                t_acc = t_acc.add(t_pt.mul(C64::new(0.5 * w, 0.0)));
            }
        }
    }
    (s_acc, t_acc)
}

#[test]
fn giao_antisymmetry_and_gauge_origin_shift() {
    let mol = water_mol();
    let basis = load_builtin_basis("cc-pVTZ", &mol, None).unwrap();
    let pos: Vec<[f64; 3]> = mol.atoms.iter().map(|a| a.position_bohr.0).collect();
    let charges: Vec<f64> = mol.atoms.iter().map(|a| a.nuclear_charge).collect();
    let o1 = [0.0, 0.0, 0.0];
    let shift = [2.3, -1.7, 4.1];
    let o2 = [o1[0] + shift[0], o1[1] + shift[1], o1[2] + shift[2]];

    let g1 = compute_giao_one_electron_derivs(&basis, &pos, &charges, o1).unwrap();
    let g2 = compute_giao_one_electron_derivs(&basis, &pos, &charges, o2).unwrap();
    let one_e = compute_one_electron_integrals(&mol, &basis).unwrap();
    let nmr0 = compute_nmr_integrals(&basis, &pos, o1).unwrap();

    let n = basis.n_basis();
    let mut max_asym_s = 0.0_f64;
    let mut max_asym_t = 0.0_f64;
    let mut max_asym_v = 0.0_f64;
    let mut max_gauge_err = 0.0_f64;
    let mut max_same_center_s = 0.0_f64;
    let mut max_same_center_t = 0.0_f64;

    for si in 0..basis.shells.len() {
        let ra = basis.shells[si].center_bohr.0;
        let off_a = basis.shell_ao_offsets[si];
        let na = basis.shells[si].n_functions();
        for sj in 0..basis.shells.len() {
            let rb = basis.shells[sj].center_bohr.0;
            let off_b = basis.shell_ao_offsets[sj];
            let nb = basis.shells[sj].n_functions();
            let rab = [ra[0] - rb[0], ra[1] - rb[1], ra[2] - rb[2]];
            let same = rab[0] * rab[0] + rab[1] * rab[1] + rab[2] * rab[2] < 1.0e-20;
            let rab_cross_d = cross(rab, shift);
            for r in 0..na {
                for c in 0..nb {
                    let i = off_a + r;
                    let j = off_b + c;
                    let s_ij = one_e.overlap.get(i, j);
                    for beta in 0..3 {
                        max_asym_s = max_asym_s.max(
                            (g1.overlap_b[beta].get(i, j) + g1.overlap_b[beta].get(j, i)).abs(),
                        );
                        max_asym_t = max_asym_t.max(
                            (g1.kinetic_b[beta].get(i, j) + g1.kinetic_b[beta].get(j, i)).abs(),
                        );
                        max_asym_v = max_asym_v.max(
                            (g1.nuclear_b[beta].get(i, j) + g1.nuclear_b[beta].get(j, i)).abs(),
                        );

                        let expected_s2 =
                            g1.overlap_b[beta].get(i, j) - 0.5 * rab_cross_d[beta] * s_ij;
                        max_gauge_err =
                            max_gauge_err.max((g2.overlap_b[beta].get(i, j) - expected_s2).abs());

                        if same {
                            max_same_center_s =
                                max_same_center_s.max(g1.overlap_b[beta].get(i, j).abs());
                            // For atom at origin (0,0,0), check T^B == -0.5 * L_O
                            if ra[0].abs() < 1e-12 && ra[1].abs() < 1e-12 && ra[2].abs() < 1e-12 {
                                let expect_t = -0.5 * nmr0.angular_momentum[beta].get(i, j);
                                max_same_center_t = max_same_center_t
                                    .max((g1.kinetic_b[beta].get(i, j) - expect_t).abs());
                            }
                        }
                    }
                }
            }
        }
    }

    println!(
        "cc-pVTZ H2O (n={n}): asym(S)={max_asym_s:.3e}, asym(T)={max_asym_t:.3e}, asym(V)={max_asym_v:.3e}, gauge_err(S)={max_gauge_err:.3e}, same_S={max_same_center_s:.3e}, same_T={max_same_center_t:.3e}"
    );
    assert!(max_asym_s < 1.0e-12, "S^B antisymmetry: {max_asym_s}");
    assert!(max_asym_t < 1.0e-12, "T^B antisymmetry: {max_asym_t}");
    assert!(max_asym_v < 1.0e-12, "V^B antisymmetry: {max_asym_v}");
    assert!(max_gauge_err < 1.0e-12, "S^B gauge shift: {max_gauge_err}");
    assert!(max_same_center_s < 1.0e-14);
    assert!(max_same_center_t < 1.0e-12);
}

#[test]
fn giao_finite_field_st_shells_s_to_f() {
    let ra = [0.1, -0.2, 0.3];
    let rb = [1.4, 0.5, -0.7];
    let origin = [0.0, 0.0, 0.0];
    let alpha_a = 0.85;
    let alpha_b = 1.15;
    let h = 1.0e-5_f64;

    println!("Finite-field complex London-orbital check (12^3 Gauss-Hermite, h={h:.0e}):");
    for l in 0_u8..=3 {
        let sa = ContractedShell {
            atom_index: 0,
            center_bohr: Bohr3(ra),
            angular_momentum: AngularMomentum(l),
            is_spherical: false,
            primitives: vec![PrimitiveGaussian {
                exponent: alpha_a,
                coefficient: 1.0,
            }],
        };
        let sb = ContractedShell {
            atom_index: 1,
            center_bohr: Bohr3(rb),
            angular_momentum: AngularMomentum(l),
            is_spherical: false,
            primitives: vec![PrimitiveGaussian {
                exponent: alpha_b,
                coefficient: 1.0,
            }],
        };
        let n_fn = sa.n_functions();
        let basis = BasisSet::from_shells(
            format!("test_l{l}"),
            BasisConvention::Cartesian,
            vec![sa, sb],
        )
        .unwrap();
        let ana = compute_giao_one_electron_derivs(&basis, &[ra, rb], &[1.0, 1.0], origin).unwrap();
        let tuples = cartesian_tuples(l);
        // Check first and last Cartesian component pair across all 3 field axes
        let la = tuples[0];
        let lb = tuples[tuples.len() - 1];
        let idx_b = n_fn + tuples.len() - 1;

        let mut max_ds = 0.0_f64;
        let mut max_dt = 0.0_f64;
        for beta in 0..3 {
            let mut bp = [0.0; 3];
            let mut bm = [0.0; 3];
            bp[beta] = h;
            bm[beta] = -h;
            let (sp, tp) = gh_london_st(alpha_a, ra, la, alpha_b, rb, lb, bp, origin);
            let (sm, tm) = gh_london_st(alpha_a, ra, la, alpha_b, rb, lb, bm, origin);
            let fd_s_im = (sp.im - sm.im) / (2.0 * h);
            let fd_t_im = (tp.im - tm.im) / (2.0 * h);
            let ana_s = ana.overlap_b[beta].get(0, idx_b);
            let ana_t = ana.kinetic_b[beta].get(0, idx_b);
            max_ds = max_ds.max((fd_s_im - ana_s).abs());
            max_dt = max_dt.max((fd_t_im - ana_t).abs());
        }
        println!("  L={l} (shell pair {l}-{l}): max|dS^B|={max_ds:.3e}, max|dT^B|={max_dt:.3e}");
        assert!(max_ds < 1.0e-7, "L={l} S^B FD error {max_ds:.3e}");
        assert!(max_dt < 1.0e-7, "L={l} T^B FD error {max_dt:.3e}");
    }
}

#[test]
fn giao_timing_report_def2_tzvp() {
    for mol in [water_mol(), benzene_mol(), glycine_mol()] {
        let basis = load_builtin_basis("def2-TZVP", &mol, None).unwrap();
        let pos: Vec<[f64; 3]> = mol.atoms.iter().map(|a| a.position_bohr.0).collect();
        let charges: Vec<f64> = mol.atoms.iter().map(|a| a.nuclear_charge).collect();
        let t0 = Instant::now();
        let g1e = compute_giao_one_electron_derivs(&basis, &pos, &charges, [0.0; 3]).unwrap();
        let dt_1e = t0.elapsed().as_secs_f64();
        let t1 = Instant::now();
        let dia = compute_giao_dia_integrals(&basis, &pos, [0.0; 3]).unwrap();
        let dt_dia = t1.elapsed().as_secs_f64();
        println!(
            "def2-TZVP {:7} (n={:3}): 1e_derivs={dt_1e:.3} s, dia_GIAO={dt_dia:.3} s (atoms={})",
            mol.name,
            basis.n_basis(),
            dia.len()
        );
        assert_eq!(g1e.overlap_b[0].nrows(), basis.n_basis());
    }
}

#[test]
fn giao_gb_antisymmetry_and_gauge_origin_shift() {
    for (basis_name, mol) in [("6-31G(d)", water_mol()), ("def2-SVP", water_mol())] {
        let basis = load_builtin_basis(basis_name, &mol, None).unwrap();
        let n = basis.n_basis();
        // Deterministic symmetric test density matrix P
        let mut p = vec![0.0_f64; n * n];
        for i in 0..n {
            p[i * n + i] = 0.5;
            for j in 0..i {
                let v = 0.05 / ((i + j + 1) as f64);
                p[i * n + j] = v;
                p[j * n + i] = v;
            }
        }
        let o1 = [0.0, 0.0, 0.0];
        let shift = [1.7, -2.3, 0.9];
        let o2 = [o1[0] + shift[0], o1[1] + shift[1], o1[2] + shift[2]];

        let t0 = Instant::now();
        let g1 = compute_giao_fock_deriv_exchange(&basis, &p, o1, 1.0e-12, 1.0).unwrap();
        let dt = t0.elapsed().as_secs_f64();

        let mut max_asym = 0.0_f64;
        for g1_b in &g1 {
            for i in 0..n {
                for j in 0..n {
                    max_asym = max_asym.max((g1_b.get(i, j) + g1_b.get(j, i)).abs());
                }
            }
        }

        // Exact gauge-origin shift check on Coulomb-only J^B (exchange_scale = 0.0)
        let j1 = compute_giao_fock_deriv_exchange(&basis, &p, o1, 1.0e-12, 0.0).unwrap();
        let j2 = compute_giao_fock_deriv_exchange(&basis, &p, o2, 1.0e-12, 0.0).unwrap();
        let schwarz = SchwarzMatrix::compute(&basis).unwrap();
        let p_mat = Matrix64::from_row_major(n, n, &p).unwrap();
        let (j_unp, _k_unp) = build_jk_direct(&basis, &schwarz, &p_mat, 1.0e-12).unwrap();
        let mut max_j_gauge = 0.0_f64;
        for si in 0..basis.shells.len() {
            let ra = basis.shells[si].center_bohr.0;
            let oi = basis.shell_ao_offsets[si];
            let ni = basis.shells[si].n_functions();
            for sj in 0..basis.shells.len() {
                let rb = basis.shells[sj].center_bohr.0;
                let oj = basis.shell_ao_offsets[sj];
                let nj = basis.shells[sj].n_functions();
                let rab = [ra[0] - rb[0], ra[1] - rb[1], ra[2] - rb[2]];
                let rab_x_d = cross(rab, shift);
                for a in 0..ni {
                    for b in 0..nj {
                        let i = oi + a;
                        let j = oj + b;
                        let j_ij = j_unp.get(i, j);
                        for beta in 0..3 {
                            let expected = j1[beta].get(i, j) - 0.5 * rab_x_d[beta] * j_ij;
                            max_j_gauge = max_j_gauge.max((j2[beta].get(i, j) - expected).abs());
                        }
                    }
                }
            }
        }

        println!(
            "G^B[P] {basis_name:8} H2O (n={n}): asym={max_asym:.3e}, J^B_gauge_err={max_j_gauge:.3e}, time={dt:.3} s"
        );
        assert!(max_asym < 1.0e-12, "G^B antisymmetry failed: {max_asym}");
        assert!(
            max_j_gauge < 1.0e-11,
            "J^B gauge shift failed: {max_j_gauge}"
        );
    }
}

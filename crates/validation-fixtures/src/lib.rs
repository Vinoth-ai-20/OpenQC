//! Standard scientific test fixtures (H2, He, H2O, NH3, CH4, CO, N2, HF, C6H6, O2)
//! and numerical reference validation suites.

use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, Charge, Element, Result, SpinMultiplicity};

fn el(sym: &str) -> Element {
    Element::from_symbol(sym).expect("valid chemical element symbol")
}

/// $\text{H}_2$ at standard equilibrium distance $R = 1.4\ a_0$ (Bohr).
pub fn h2_bohr_1_4() -> Result<Molecule> {
    Molecule::new(
        "H2 (R=1.4 a0)",
        vec![
            Atom::from_bohr(el("H"), Bohr3::new(0.0, 0.0, 0.0)),
            Atom::from_bohr(el("H"), Bohr3::new(0.0, 0.0, 1.4)),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
}

/// Helium atom ($\text{He}$, singlet).
pub fn he_atom() -> Result<Molecule> {
    Molecule::new(
        "He",
        vec![Atom::from_bohr(el("He"), Bohr3::new(0.0, 0.0, 0.0))],
        Charge(0),
        SpinMultiplicity(1),
    )
}

/// Water ($\text{H}_2\text{O}$) in Angstroms ($C_{2v}$, $r_{\text{OH}} \approx 0.957\ \text{\AA}$, $\angle\text{HOH} \approx 104.5^\circ$).
pub fn h2o() -> Result<Molecule> {
    Molecule::new(
        "H2O",
        vec![
            Atom::from_angstrom(el("O"), [0.0, 0.0, 0.1173]),
            Atom::from_angstrom(el("H"), [0.0, 0.7572, -0.4692]),
            Atom::from_angstrom(el("H"), [0.0, -0.7572, -0.4692]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
}

/// Ammonia ($\text{NH}_3$, $C_{3v}$).
pub fn nh3() -> Result<Molecule> {
    Molecule::new(
        "NH3",
        vec![
            Atom::from_angstrom(el("N"), [0.0, 0.0, 0.1165]),
            Atom::from_angstrom(el("H"), [0.0, 0.9397, -0.2719]),
            Atom::from_angstrom(el("H"), [0.8138, -0.4699, -0.2719]),
            Atom::from_angstrom(el("H"), [-0.8138, -0.4699, -0.2719]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
}

/// Methane ($\text{CH}_4$, $T_d$, $r_{\text{CH}} = 1.089\ \text{\AA}$).
pub fn ch4() -> Result<Molecule> {
    let d = 1.089 / 3.0_f64.sqrt();
    Molecule::new(
        "CH4",
        vec![
            Atom::from_angstrom(el("C"), [0.0, 0.0, 0.0]),
            Atom::from_angstrom(el("H"), [d, d, d]),
            Atom::from_angstrom(el("H"), [d, -d, -d]),
            Atom::from_angstrom(el("H"), [-d, d, -d]),
            Atom::from_angstrom(el("H"), [-d, -d, d]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
}

/// Carbon monoxide ($\text{CO}$, $r = 1.128\ \text{\AA}$).
pub fn co() -> Result<Molecule> {
    Molecule::new(
        "CO",
        vec![
            Atom::from_angstrom(el("C"), [0.0, 0.0, -0.6446]),
            Atom::from_angstrom(el("O"), [0.0, 0.0, 0.4834]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
}

/// Dinitrogen ($\text{N}_2$, $r = 1.098\ \text{\AA}$).
pub fn n2() -> Result<Molecule> {
    Molecule::new(
        "N2",
        vec![
            Atom::from_angstrom(el("N"), [0.0, 0.0, -0.549]),
            Atom::from_angstrom(el("N"), [0.0, 0.0, 0.549]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
}

/// Hydrogen fluoride ($\text{HF}$, $r = 0.917\ \text{\AA}$).
pub fn hf() -> Result<Molecule> {
    Molecule::new(
        "HF",
        vec![
            Atom::from_angstrom(el("F"), [0.0, 0.0, 0.0]),
            Atom::from_angstrom(el("H"), [0.0, 0.0, 0.917]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
}

/// Triplet dioxygen ($\text{O}_2$, ${}^3\Sigma_g^-$, $r = 1.208\ \text{\AA}$).
pub fn o2_triplet() -> Result<Molecule> {
    Molecule::new(
        "O2 (triplet)",
        vec![
            Atom::from_angstrom(el("O"), [0.0, 0.0, -0.604]),
            Atom::from_angstrom(el("O"), [0.0, 0.0, 0.604]),
        ],
        Charge(0),
        SpinMultiplicity(3),
    )
}

/// Benzene ($\text{C}_6\text{H}_6$, $D_{6h}$, $r_{\text{CC}} = 1.397\ \text{\AA}$, $r_{\text{CH}} = 1.084\ \text{\AA}$).
pub fn benzene() -> Result<Molecule> {
    let r_cc = 1.397;
    let r_ch = 1.397 + 1.084;
    let mut atoms = Vec::with_capacity(12);
    for k in 0..6 {
        let theta = (k as f64) * std::f64::consts::FRAC_PI_3;
        let (s, c) = theta.sin_cos();
        atoms.push(Atom::from_angstrom(el("C"), [r_cc * c, r_cc * s, 0.0]));
        atoms.push(Atom::from_angstrom(el("H"), [r_ch * c, r_ch * s, 0.0]));
    }
    Molecule::new("C6H6", atoms, Charge(0), SpinMultiplicity(1))
}

#[cfg(test)]
mod tests {
    use super::*;
    use basis_sets::{
        AngularMomentum, BasisConvention, BasisSet, ContractedShell, load_builtin_basis,
    };
    use compute_backend::{ComputeBackend, CpuReferenceBackend};
    use linear_algebra::{DEFAULT_OVERLAP_THRESHOLD, Matrix64};
    use molecular_integrals::{
        SchwarzMatrix, build_jk_direct, compute_eri_tensor, compute_one_electron_integrals,
        shell_quartet_eri,
    };

    #[test]
    fn single_primitive_1s_matches_closed_form_integrals() {
        let alpha = 0.75;
        let beta = 1.25;
        let r = 1.4;
        let he = el("He");
        let mol = Molecule::new(
            "He2-prim",
            vec![
                Atom::from_bohr(he, Bohr3::new(0.0, 0.0, 0.0)),
                Atom::from_bohr(he, Bohr3::new(0.0, 0.0, r)),
            ],
            Charge(0),
            SpinMultiplicity(1),
        )
        .unwrap();

        let s0 = ContractedShell::new_normalized(
            0,
            Bohr3::new(0.0, 0.0, 0.0),
            AngularMomentum::S,
            &[alpha],
            &[1.0],
            false,
            "prim",
        )
        .unwrap();
        let s1 = ContractedShell::new_normalized(
            1,
            Bohr3::new(0.0, 0.0, r),
            AngularMomentum::S,
            &[beta],
            &[1.0],
            false,
            "prim",
        )
        .unwrap();
        let basis =
            BasisSet::from_shells("prim", BasisConvention::Cartesian, vec![s0, s1]).unwrap();
        let one_e = compute_one_electron_integrals(&mol, &basis).unwrap();

        // Exact closed-form 1s-1s overlap and kinetic integrals
        let mu = alpha * beta / (alpha + beta);
        let s_exact =
            (2.0 * (alpha * beta).sqrt() / (alpha + beta)).powf(1.5) * (-mu * r * r).exp();
        let t_00_exact = 1.5 * alpha;
        let t_01_exact = mu * (3.0 - 2.0 * mu * r * r) * s_exact;

        assert!((one_e.overlap.get(0, 0) - 1.0).abs() < 1e-14);
        assert!((one_e.overlap.get(1, 1) - 1.0).abs() < 1e-14);
        assert!((one_e.overlap.get(0, 1) - s_exact).abs() < 1e-14);
        assert!((one_e.kinetic.get(0, 0) - t_00_exact).abs() < 1e-14);
        assert!((one_e.kinetic.get(0, 1) - t_01_exact).abs() < 1e-14);

        // Exact single-center 1s self-repulsion: (aa|aa) = 2 * sqrt(alpha / pi)
        let eri_0000 = shell_quartet_eri(
            &basis.shells[0],
            &basis.shells[0],
            &basis.shells[0],
            &basis.shells[0],
        )
        .unwrap()[0];
        let eri_exact = 2.0 * (alpha / std::f64::consts::PI).sqrt();
        assert!((eri_0000 - eri_exact).abs() < 1e-14);
    }

    #[test]
    fn spherical_d_and_f_shells_yield_exact_identity_on_single_atom() {
        let atom = Atom::from_bohr(el("C"), Bohr3::new(0.0, 0.0, 0.0));
        let mol = Molecule::new("C-atom", vec![atom], Charge(0), SpinMultiplicity(3)).unwrap();
        let d_shell = ContractedShell::new_normalized(
            0,
            Bohr3::new(0.0, 0.0, 0.0),
            AngularMomentum::D,
            &[1.8, 0.45],
            &[0.4, 0.7],
            true,
            "test-df",
        )
        .unwrap();
        let f_shell = ContractedShell::new_normalized(
            0,
            Bohr3::new(0.0, 0.0, 0.0),
            AngularMomentum::F,
            &[1.4],
            &[1.0],
            true,
            "test-df",
        )
        .unwrap();
        let basis = BasisSet::from_shells(
            "test-df",
            BasisConvention::Spherical,
            vec![d_shell, f_shell],
        )
        .unwrap();
        let one_e = compute_one_electron_integrals(&mol, &basis).unwrap();
        // 5 d + 7 f = 12 orthonormal functions on same atom (d and f have different parity -> orthogonal!)
        assert_eq!(basis.n_basis(), 12);
        for i in 0..12 {
            for j in 0..12 {
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (one_e.overlap.get(i, j) - expected).abs() < 1e-13,
                    "S({i},{j}) = {}, expected {expected}",
                    one_e.overlap.get(i, j)
                );
            }
        }
    }

    #[test]
    fn validation_suite_1e_invariants_and_schwarz_bounds() {
        let backend = CpuReferenceBackend::detect();
        assert!(backend.capabilities().supports_fp64);

        let fixtures = vec![
            (h2_bohr_1_4().unwrap(), "STO-3G"),
            (he_atom().unwrap(), "STO-3G"),
            (h2o().unwrap(), "STO-3G"),
            (h2o().unwrap(), "6-31G(d)"),
            (h2o().unwrap(), "def2-SVP"),
            (nh3().unwrap(), "STO-3G"),
            (ch4().unwrap(), "STO-3G"),
            (co().unwrap(), "STO-3G"),
            (n2().unwrap(), "STO-3G"),
            (hf().unwrap(), "STO-3G"),
            (o2_triplet().unwrap(), "STO-3G"),
        ];

        for (mol, basis_name) in fixtures {
            let basis = load_builtin_basis(basis_name, &mol, None).unwrap();
            let one_e = compute_one_electron_integrals(&mol, &basis).unwrap();
            let n = basis.n_basis();

            // 1. Exact symmetry of S, T, V
            assert!(one_e.overlap.max_asymmetry().unwrap() < 1e-14);
            assert!(one_e.kinetic.max_asymmetry().unwrap() < 1e-14);
            assert!(one_e.nuclear.max_asymmetry().unwrap() < 1e-14);

            // 2. Unit self-overlap diagonal (normalized CGTOs)
            assert!((one_e.overlap.trace().unwrap() - n as f64).abs() < 1e-12);

            // 3. Overlap matrix must be positive definite
            let eig = backend.symmetric_eigh(&one_e.overlap).unwrap();
            assert!(
                eig.eigenvalues[0] > 1e-5,
                "{} min S eig = {}",
                mol.name,
                eig.eigenvalues[0]
            );

            // 4. Orthogonalizer satisfies X^T S X = I
            let ortho = one_e
                .overlap
                .build_orthogonalizer(DEFAULT_OVERLAP_THRESHOLD)
                .unwrap();
            let xtsx = ortho
                .x
                .transpose()
                .matmul(&one_e.overlap)
                .unwrap()
                .matmul(&ortho.x)
                .unwrap();
            for i in 0..ortho.n_independent {
                for j in 0..ortho.n_independent {
                    let expected = if i == j { 1.0 } else { 0.0 };
                    assert!((xtsx.get(i, j) - expected).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn water_sto3g_2e_tensor_schwarz_and_jk_direct_parity() {
        let mol = h2o().unwrap();
        let basis = load_builtin_basis("STO-3G", &mol, None).unwrap();
        let n = basis.n_basis();
        assert_eq!(n, 7);

        let schwarz = SchwarzMatrix::compute(&basis).unwrap();
        let eri = compute_eri_tensor(&basis).unwrap();

        // Check Schwarz inequality |(\mu\nu|\lambda\sigma)| <= Q_IJ * Q_KL everywhere
        for si in 0..basis.shells.len() {
            for sj in 0..basis.shells.len() {
                let q_ij = schwarz.get(si, sj);
                for sk in 0..basis.shells.len() {
                    for sl in 0..basis.shells.len() {
                        let q_kl = schwarz.get(sk, sl);
                        let bound = q_ij * q_kl;
                        for a in 0..basis.shells[si].n_functions() {
                            let p = basis.shell_ao_offsets[si] + a;
                            for b in 0..basis.shells[sj].n_functions() {
                                let q = basis.shell_ao_offsets[sj] + b;
                                for c in 0..basis.shells[sk].n_functions() {
                                    let r = basis.shell_ao_offsets[sk] + c;
                                    for d in 0..basis.shells[sl].n_functions() {
                                        let s = basis.shell_ao_offsets[sl] + d;
                                        let val = eri[((p * n + q) * n + r) * n + s];
                                        assert!(
                                            val.abs() <= bound + 1e-13,
                                            "Schwarz violated: |{val}| > {bound}"
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // Verify direct parallel build_jk matches brute-force tensor contraction for arbitrary symmetric density D
        let mut d_mat = Matrix64::zeros(n, n);
        for i in 0..n {
            for j in 0..=i {
                let v = 0.1 * ((i + 1) as f64) / ((j + 2) as f64);
                d_mat.set(i, j, v);
                d_mat.set(j, i, v);
            }
        }

        let (j_dir, k_dir) = build_jk_direct(&basis, &schwarz, &d_mat, 1e-14).unwrap();
        for p in 0..n {
            for q in 0..n {
                let mut j_ref = 0.0;
                let mut k_ref = 0.0;
                for r in 0..n {
                    for s in 0..n {
                        let drs = d_mat.get(r, s);
                        j_ref += drs * eri[((p * n + q) * n + r) * n + s];
                        k_ref += drs * eri[((p * n + r) * n + q) * n + s];
                    }
                }
                assert!(
                    (j_dir.get(p, q) - j_ref).abs() < 1e-13,
                    "J({p},{q}) direct={} ref={j_ref}",
                    j_dir.get(p, q)
                );
                assert!(
                    (k_dir.get(p, q) - k_ref).abs() < 1e-13,
                    "K({p},{q}) direct={} ref={k_ref}",
                    k_dir.get(p, q)
                );
            }
        }
    }

    #[test]
    fn water_631gd_and_def2svp_jk_direct_parity() {
        // Tests mixed s, p, Cartesian 6d (6-31G(d)), and Spherical 5d (def2-SVP) ERIs!
        let mol = h2o().unwrap();
        for basis_name in ["6-31G(d)", "def2-SVP"] {
            let basis = load_builtin_basis(basis_name, &mol, None).unwrap();
            let n = basis.n_basis();
            let schwarz = SchwarzMatrix::compute(&basis).unwrap();
            let eri = compute_eri_tensor(&basis).unwrap();

            let mut d_mat = Matrix64::zeros(n, n);
            for i in 0..n {
                d_mat.set(i, i, 0.25);
                if i + 1 < n {
                    d_mat.set(i, i + 1, 0.05);
                    d_mat.set(i + 1, i, 0.05);
                }
            }
            let (j_dir, k_dir) = build_jk_direct(&basis, &schwarz, &d_mat, 1e-14).unwrap();
            for p in 0..n {
                for q in 0..n {
                    let mut j_ref = 0.0;
                    let mut k_ref = 0.0;
                    for r in 0..n {
                        for s in 0..n {
                            let drs = d_mat.get(r, s);
                            j_ref += drs * eri[((p * n + q) * n + r) * n + s];
                            k_ref += drs * eri[((p * n + r) * n + q) * n + s];
                        }
                    }
                    assert!(
                        (j_dir.get(p, q) - j_ref).abs() < 1e-12,
                        "{basis_name} J({p},{q}) diff = {:e}",
                        (j_dir.get(p, q) - j_ref).abs()
                    );
                    assert!(
                        (k_dir.get(p, q) - k_ref).abs() < 1e-12,
                        "{basis_name} K({p},{q}) direct={} ref={k_ref} diff={:e}",
                        k_dir.get(p, q),
                        (k_dir.get(p, q) - k_ref).abs()
                    );
                }
            }
        }
    }

    #[test]
    fn benzene_fixture_builds_and_orthogonalizes() {
        let mol = benzene().unwrap();
        let basis = load_builtin_basis("STO-3G", &mol, None).unwrap();
        assert_eq!(basis.n_basis(), 36); // 6*5 (C) + 6*1 (H) = 36
        let one_e = compute_one_electron_integrals(&mol, &basis).unwrap();
        assert!((one_e.overlap.trace().unwrap() - 36.0).abs() < 1e-12);
        let ortho = one_e
            .overlap
            .build_orthogonalizer(DEFAULT_OVERLAP_THRESHOLD)
            .unwrap();
        assert_eq!(ortho.n_independent, 36);
    }

    #[test]
    fn eri_quartet_8fold_symmetry_and_1e_rotational_invariance() {
        // Verify 8-fold symmetry directly across distinct (s, p, d) shell quartets
        let mol = h2o().unwrap();
        for basis_name in ["6-31G(d)", "def2-SVP"] {
            let basis = load_builtin_basis(basis_name, &mol, None).unwrap();
            let s_p = &basis.shells[2]; // O p-shell
            let s_d = basis
                .shells
                .iter()
                .find(|s| s.angular_momentum == AngularMomentum::D)
                .unwrap();
            let s_h = basis.shells.last().unwrap();

            let q_pd_sh = shell_quartet_eri(s_p, s_d, s_h, s_p).unwrap();
            let q_dp_sh = shell_quartet_eri(s_d, s_p, s_h, s_p).unwrap();
            let q_sh_pd = shell_quartet_eri(s_h, s_p, s_p, s_d).unwrap();

            let np = s_p.n_functions();
            let nd = s_d.n_functions();
            let nh = s_h.n_functions();
            for a in 0..np {
                for b in 0..nd {
                    for c in 0..nh {
                        for d in 0..np {
                            let v1 = q_pd_sh[((a * nd + b) * nh + c) * np + d];
                            let v2 = q_dp_sh[((b * np + a) * nh + c) * np + d];
                            let v3 = q_sh_pd[((c * np + d) * np + a) * nd + b];
                            assert!((v1 - v2).abs() < 1e-14, "{basis_name} bra swap diff");
                            assert!((v1 - v3).abs() < 1e-14, "{basis_name} bra-ket swap diff");
                        }
                    }
                }
            }
        }

        // Verify rotational invariance of generalized H_core eigenvalues (X^T H_core X, where X = S^-1/2)
        // Note: raw H_core eigenvalues are NOT invariant when S != I (Cartesian d overlap has <xx|yy>=1/3),
        // whereas generalized eigenvalues of H_core C = S C eps ARE strictly rotationally invariant.
        let angle = 0.73_f64;
        let (sa, ca) = angle.sin_cos();
        let rot = |xyz: [f64; 3]| -> Bohr3 {
            Bohr3::new(ca * xyz[0] - sa * xyz[2], xyz[1], sa * xyz[0] + ca * xyz[2])
        };
        let rotated_atoms = mol
            .atoms
            .iter()
            .map(|a| Atom::from_bohr(a.element, rot(a.position_bohr.0)))
            .collect();
        let mol_rot =
            Molecule::new("H2O-rot", rotated_atoms, Charge(0), SpinMultiplicity(1)).unwrap();

        for basis_name in ["6-31G(d)", "def2-SVP"] {
            let b1 = load_builtin_basis(basis_name, &mol, None).unwrap();
            let b2 = load_builtin_basis(basis_name, &mol_rot, None).unwrap();
            let e1 = compute_one_electron_integrals(&mol, &b1).unwrap();
            let e2 = compute_one_electron_integrals(&mol_rot, &b2).unwrap();

            let x1 = e1
                .overlap
                .build_orthogonalizer(DEFAULT_OVERLAP_THRESHOLD)
                .unwrap()
                .x;
            let x2 = e2
                .overlap
                .build_orthogonalizer(DEFAULT_OVERLAP_THRESHOLD)
                .unwrap()
                .x;
            let h1_orth = x1
                .transpose()
                .matmul(&e1.core_hamiltonian)
                .unwrap()
                .matmul(&x1)
                .unwrap();
            let h2_orth = x2
                .transpose()
                .matmul(&e2.core_hamiltonian)
                .unwrap()
                .matmul(&x2)
                .unwrap();

            let eig1 = h1_orth.symmetric_eigh().unwrap();
            let eig2 = h2_orth.symmetric_eigh().unwrap();
            for (l1, l2) in eig1.eigenvalues.iter().zip(eig2.eigenvalues.iter()) {
                assert!(
                    (l1 - l2).abs() < 1e-12,
                    "{basis_name} generalized H_core eigenvalue shifted on rotation: {l1} vs {l2}"
                );
            }
        }
    }

    #[test]
    fn phase3_rhf_mvp_converges_on_all_9_molecules_and_writes_outputs() {
        let backend = CpuReferenceBackend::detect();
        let cfg = scf_core::RhfConfig::default();

        let cases = [
            (h2_bohr_1_4().unwrap(), "STO-3G"),
            (he_atom().unwrap(), "STO-3G"),
            (h2o().unwrap(), "STO-3G"),
            (h2o().unwrap(), "3-21G"),
            (h2o().unwrap(), "6-31G(d)"),
            (h2o().unwrap(), "def2-SVP"),
            (nh3().unwrap(), "STO-3G"),
            (ch4().unwrap(), "STO-3G"),
            (co().unwrap(), "STO-3G"),
            (n2().unwrap(), "STO-3G"),
            (hf().unwrap(), "STO-3G"),
            (benzene().unwrap(), "STO-3G"),
        ];

        for (mol, basis_name) in cases {
            let basis = load_builtin_basis(basis_name, &mol, None).unwrap();
            let res = scf_core::run_rhf(&mol, &basis, &backend, &cfg, None, |_| {}).unwrap();
            assert!(
                res.converged,
                "{} / {basis_name} did not converge",
                mol.name
            );
            assert!(res.total_energy_ha.is_finite());

            // Total Mulliken charge must equal net molecular charge
            let q_sum: f64 = res.mulliken_charges.iter().sum();
            assert!(
                (q_sum - f64::from(mol.charge.0)).abs() < 1e-10,
                "{} / {basis_name} Mulliken sum {q_sum} != {}",
                mol.name,
                mol.charge.0
            );
        }

        // Verify .fchk and .cub generation on H2O / STO-3G (integrated density ~ 10 electrons)
        let mol = h2o().unwrap();
        let basis = load_builtin_basis("STO-3G", &mol, None).unwrap();
        let res = scf_core::run_rhf(&mol, &basis, &backend, &cfg, None, |_| {}).unwrap();
        let fchk = output_writer::format_fchk("H2O test", "STO-3G", &mol, &basis, &res);
        assert!(fchk.contains("Total Energy"));
        assert!(fchk.contains("Alpha MO coefficients"));

        let tmp_cube = std::env::temp_dir().join("openqc_phase3_h2o_density_test.cub");
        let (_dims, n_elec_int) = output_writer::evaluate_and_write_cube(
            &tmp_cube,
            &mol,
            &basis,
            &res,
            output_writer::CubeKind::Density,
            output_writer::CubeGridQuality::Medium,
        )
        .unwrap();
        let _ = std::fs::remove_file(&tmp_cube);
        assert!(
            (n_elec_int - 10.0).abs() < 0.1,
            "integrated H2O electron density {n_elec_int} far from 10.0"
        );
    }

    #[test]
    fn phase4a_uhf_converges_on_o2_triplet_and_broken_symmetry_h2() {
        let backend = CpuReferenceBackend::detect();
        let cfg = scf_core::UhfConfig::default();
        let mol_o2 = o2_triplet().unwrap();
        let basis_o2 = load_builtin_basis("STO-3G", &mol_o2, None).unwrap();
        let res_o2 = scf_core::run_uhf(&mol_o2, &basis_o2, &backend, &cfg, None, |_| {}).unwrap();
        assert!(res_o2.converged);
        // Triplet exact <S^2> = 2.0, UHF slight spin contamination >= 2.0
        assert!((res_o2.s_squared_exact - 2.0).abs() < 1e-12);
        assert!(res_o2.s_squared_expectation >= 1.9999);
        assert!((res_o2.mulliken_spin_densities.iter().sum::<f64>() - 2.0).abs() < 1e-10);

        // Stretched H2 (R = 4.0 Bohr) with Guess=Mix must break spin symmetry lower than RHF
        let h = el("H");
        let h2_stretched = Molecule::new(
            "H2-4Bohr",
            vec![
                Atom::from_bohr(h, Bohr3::new(0.0, 0.0, 0.0)),
                Atom::from_bohr(h, Bohr3::new(0.0, 0.0, 4.0)),
            ],
            Charge(0),
            SpinMultiplicity(1),
        )
        .unwrap();
        let basis_h2 = load_builtin_basis("STO-3G", &h2_stretched, None).unwrap();
        let rhf_res = scf_core::run_rhf(
            &h2_stretched,
            &basis_h2,
            &backend,
            &scf_core::RhfConfig::default(),
            None,
            |_| {},
        )
        .unwrap();
        let uhf_mix = scf_core::run_uhf(
            &h2_stretched,
            &basis_h2,
            &backend,
            &scf_core::UhfConfig {
                mix_homo_lumo: true,
                ..Default::default()
            },
            None,
            |_| {},
        )
        .unwrap();
        assert!(uhf_mix.total_energy_ha < rhf_res.total_energy_ha - 0.05);
        assert!(uhf_mix.s_squared_expectation > 0.5);
    }
}

use basis_sets::{BasisConvention, load_builtin_basis};
use linear_algebra::Matrix64;
use molecular_integrals::{
    SchwarzMatrix, build_jk_direct, compute_one_electron_integrals, nuclear_repulsion_gradient,
    one_electron_gradient_contraction, two_electron_gradient_contraction,
};
use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};

fn make_h2o_shifted(atom_idx: usize, coord_idx: usize, delta: f64) -> Molecule {
    let mut coords = [
        [0.0, 0.0, 0.22166],
        [0.0, 1.4309, -0.8866],
        [0.0, -1.4309, -0.8866],
    ];
    coords[atom_idx][coord_idx] += delta;
    Molecule::new(
        "H2O",
        vec![
            Atom::from_bohr(Element::from_symbol("O").expect("O"), Bohr3(coords[0])),
            Atom::from_bohr(Element::from_symbol("H").expect("H"), Bohr3(coords[1])),
            Atom::from_bohr(Element::from_symbol("H").expect("H"), Bohr3(coords[2])),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("valid H2O")
}

fn pseudo_density(n: usize, seed: f64) -> Matrix64 {
    let mut m = Matrix64::zeros(n, n);
    for i in 0..n {
        for j in 0..=i {
            let v = (((i * 7 + j * 13 + 3) as f64) * seed).sin() * 0.15;
            let val = if i == j { v.abs() + 0.2 } else { v };
            m.set(i, j, val);
            m.set(j, i, val);
        }
    }
    m
}

#[test]
fn integral_gradients_match_central_finite_differences_cartesian_and_spherical() {
    let step = 1.0e-5;
    for (basis_name, conv) in [
        ("6-31g(d)", Some(BasisConvention::Cartesian)),
        ("def2-svp", Some(BasisConvention::Spherical)),
    ] {
        let mol = make_h2o_shifted(0, 0, 0.0);
        let basis = load_builtin_basis(basis_name, &mol, conv).expect("basis");
        let n = basis.n_basis();
        let pa = pseudo_density(n, 0.37);
        let pb = pseudo_density(n, 0.71);
        let mut p_tot = Matrix64::zeros(n, n);
        for i in 0..n {
            for j in 0..n {
                p_tot.set(i, j, pa.get(i, j) + pb.get(i, j));
            }
        }
        let w = pseudo_density(n, 1.13);

        let g_nn = nuclear_repulsion_gradient(&mol);
        let g_1e = one_electron_gradient_contraction(&mol, &basis, &p_tot, &w).expect("1e grad");
        let schwarz = SchwarzMatrix::compute(&basis).expect("schwarz");
        let g_2e = two_electron_gradient_contraction(
            mol.atoms.len(),
            &basis,
            &schwarz,
            &pa,
            &pb,
            0.25,
            1.0e-14,
        )
        .expect("2e grad");

        for atom in 0..3 {
            for q in 0..3 {
                let mp = make_h2o_shifted(atom, q, step);
                let mm = make_h2o_shifted(atom, q, -step);
                let bp = load_builtin_basis(basis_name, &mp, conv).expect("bp");
                let bm = load_builtin_basis(basis_name, &mm, conv).expect("bm");

                let fd_nn =
                    (mp.nuclear_repulsion_energy() - mm.nuclear_repulsion_energy()) / (2.0 * step);
                assert!(
                    (g_nn[atom][q] - fd_nn).abs() < 1.0e-9,
                    "nn mismatch atom {atom} q {q}: {} vs {fd_nn}",
                    g_nn[atom][q]
                );

                let ep = compute_one_electron_integrals(&mp, &bp).expect("ep");
                let em = compute_one_electron_integrals(&mm, &bm).expect("em");
                let val_1e = |ei: &molecular_integrals::OneElectronIntegrals| {
                    p_tot
                        .frobenius_dot(&ei.core_hamiltonian)
                        .expect("dot1")
                        - w.frobenius_dot(&ei.overlap).expect("dot2")
                };
                let fd_1e = (val_1e(&ep) - val_1e(&em)) / (2.0 * step);
                assert!(
                    (g_1e[atom][q] - fd_1e).abs() < 1.0e-8,
                    "{basis_name} 1e grad mismatch atom {atom} q {q}: {} vs {fd_1e}",
                    g_1e[atom][q]
                );

                let sp = SchwarzMatrix::compute(&bp).expect("sp");
                let sm = SchwarzMatrix::compute(&bm).expect("sm");
                let eval_2e = |b: &basis_sets::BasisSet, s: &SchwarzMatrix| {
                    let (j_tot, _) = build_jk_direct(b, s, &p_tot, 1.0e-14).expect("j");
                    let (_, ka) = build_jk_direct(b, s, &pa, 1.0e-14).expect("ka");
                    let (_, kb) = build_jk_direct(b, s, &pb, 1.0e-14).expect("kb");
                    0.5 * p_tot.frobenius_dot(&j_tot).expect("jdot")
                        - 0.5
                            * 0.25
                            * (pa.frobenius_dot(&ka).expect("kad")
                                + pb.frobenius_dot(&kb).expect("kbd"))
                };
                let fd_2e = (eval_2e(&bp, &sp) - eval_2e(&bm, &sm)) / (2.0 * step);
                assert!(
                    (g_2e[atom][q] - fd_2e).abs() < 1.0e-8,
                    "{basis_name} 2e grad mismatch atom {atom} q {q}: {} vs {fd_2e}",
                    g_2e[atom][q]
                );
            }
        }
    }
}

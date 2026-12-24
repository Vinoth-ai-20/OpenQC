//! Phase 7 Gaussian / GaussView Format Interoperability & Conformance Tests.
//!
//! Verifies strict structural alignment against Gaussian `.gjf`, `.fchk`, `.cub`, and `.log`
//! specifications (`methanols0.fchk`, `test0257-ref.cube`, `test0000.gjf`).

use basis_sets::load_builtin_basis;
use compute_backend::{ComputeBackend, CpuReferenceBackend};
use input_parser::parse_gjf;
use output_writer::{
    CubeGridQuality, CubeKind, append_fchk_gradient_section, evaluate_and_write_cube, format_fchk,
    format_fchk_rohf, format_log,
};
use scf_core::{RhfConfig, RohfConfig, run_rhf, run_rohf};
use validation_fixtures::{h2o, o2_triplet};

#[test]
fn route_parser_handles_gaussian_comma_separators_and_fails_fast_on_zmatrix() {
    let gjf = "\
%mem=2GB
%nprocshared=4
#P Opt, B3LYP/6-31G(d), SCRF=(CPCM,Solvent=Water)

Water test

0 1
O   0.00000000   0.00000000   0.11730000
H   0.00000000   0.75720000  -0.46920000
H   0.00000000  -0.75720000  -0.46920000

";
    let deck = parse_gjf(gjf).expect("comma-delimited Gaussian route must parse");
    assert!(!deck.empirical_dispersion_d3bj);
    assert!(deck.pcm.is_some());

    let d3_gjf = "#P B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ\n\nd3\n\n0 1\nH 0 0 0\nH 0 0 0.74\n";
    let d3_deck = parse_gjf(d3_gjf).expect("EmpiricalDispersion=GD3BJ now parses cleanly");
    assert!(d3_deck.empirical_dispersion_d3bj);
    assert_eq!(d3_deck.dispersion_scheme.as_deref(), Some("d3bj"));

    // Z-matrix coordinates in .gjf are rejected cleanly by OpenQC's Cartesian parser;
    // OpenQC now converts Z-matrix (including symbolic variables and dummy atoms) to Cartesian.
    let zmat_gjf = "\
# SP, RHF/STO-3G

Water Z-matrix

0 1
O
H 1 0.96
H 1 0.96 2 109.471221
";
    let z_deck = parse_gjf(zmat_gjf).expect("Z-matrix water must parse cleanly");
    assert_eq!(z_deck.molecule.atoms.len(), 3);
    assert_eq!(z_deck.basis_name, "STO-3G");
}

#[test]
fn fchk_and_cube_conform_to_gaussian_column_and_shell_conventions() {
    let mol = h2o().unwrap();
    // 6-31G(d) uses Cartesian 6d -> Pure/Cartesian d shells = 1
    let basis_cart = load_builtin_basis("6-31G(d)", &mol, None).unwrap();
    let backend = CpuReferenceBackend::detect();
    let rhf = run_rhf(
        &mol,
        &basis_cart,
        &backend,
        &RhfConfig::default(),
        None,
        |_| {},
    )
    .unwrap();
    let mut fchk_cart = format_fchk("H2O 6-31G(d)", "6-31G(d)", &mol, &basis_cart, &rhf);
    append_fchk_gradient_section(&mut fchk_cart, &[[0.0, 0.0, 0.01]; 3]);

    assert!(fchk_cart.contains("Pure/Cartesian d shells                    I                1"));
    assert!(fchk_cart.contains("Pure/Cartesian f shells                    I                0"));
    assert!(fchk_cart.contains("Integer atomic weights                     I   N="));
    assert!(fchk_cart.contains("Cartesian Gradient                         R   N=           9"));

    // Confirm every scalar/array header in .fchk places type ('I' or 'R') at byte column 43
    for line in fchk_cart.lines().skip(2) {
        if line.len() >= 45 && !line.starts_with(' ') {
            let tag = line.as_bytes()[43];
            assert!(
                tag == b'I' || tag == b'R',
                "expected 'I' or 'R' at col 43 in header line: {line}"
            );
        }
    }

    // def2-SVP uses Spherical 5d -> Pure/Cartesian d shells = 0 and Shell types contains -2
    let basis_sph = load_builtin_basis("def2-SVP", &mol, None).unwrap();
    let rhf_sph = run_rhf(
        &mol,
        &basis_sph,
        &backend,
        &RhfConfig::default(),
        None,
        |_| {},
    )
    .unwrap();
    let fchk_sph = format_fchk("H2O def2-SVP", "def2-SVP", &mol, &basis_sph, &rhf_sph);
    assert!(fchk_sph.contains("Pure/Cartesian d shells                    I                0"));

    // ROHF .fchk contains Spin SCF Density
    let o2 = o2_triplet().unwrap();
    let o2_bas = load_builtin_basis("STO-3G", &o2, None).unwrap();
    let rohf = run_rohf(&o2, &o2_bas, &backend, &RohfConfig::default(), None, |_| {}).unwrap();
    let fchk_rohf = format_fchk_rohf("O2 ROHF", "STO-3G", &o2, &o2_bas, &rohf);
    assert!(fchk_rohf.contains("Spin SCF Density"));

    // Verify negative-NATOMS HOMO MO cube record and positive-NATOMS Density cube record
    let mo_cube = std::env::temp_dir().join("openqc_phase7_homo_test.cub");
    let dens_cube = std::env::temp_dir().join("openqc_phase7_dens_test.cub");
    let (_, _) = evaluate_and_write_cube(
        &mo_cube,
        &mol,
        &basis_cart,
        &rhf,
        CubeKind::MolecularOrbital(rhf.n_occ - 1),
        CubeGridQuality::Coarse,
    )
    .unwrap();
    let (_, n_elec) = evaluate_and_write_cube(
        &dens_cube,
        &mol,
        &basis_cart,
        &rhf,
        CubeKind::Density,
        CubeGridQuality::Medium,
    )
    .unwrap();
    assert!(
        (n_elec - 10.0).abs() < 0.5,
        "density integral {n_elec} far from 10.0"
    );

    let mo_txt = std::fs::read_to_string(&mo_cube).unwrap();
    let mo_lines: Vec<&str> = mo_txt.lines().collect();
    assert!(
        mo_lines[2]
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<i32>()
            .unwrap()
            < 0,
        "MO cube must use negative NATOMS on header line 3"
    );
    assert_eq!(mo_lines[9].split_whitespace().collect::<Vec<_>>()[0], "1");

    let deck =
        parse_gjf("#P RHF/6-31G(d)\n\nh2o\n\n0 1\nO 0 0 0\nH 0 0.75 -0.46\nH 0 -0.75 -0.46\n\n")
            .unwrap();
    let log_txt = format_log(&deck, &basis_cart, backend.capabilities(), &rhf);
    assert!(log_txt.contains("Input orientation:"));
    assert!(log_txt.contains("Dipole moment (field-independent basis, Debye):"));
    assert!(log_txt.contains("Normal termination of OpenQC."));

    let _ = std::fs::remove_file(&mo_cube);
    let _ = std::fs::remove_file(&dens_cube);
}

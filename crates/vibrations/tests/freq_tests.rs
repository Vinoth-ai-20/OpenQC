use basis_sets::{BasisConvention, load_builtin_basis};
use compute_backend::CpuReferenceBackend;
use gradients::rhf_gradient;
use molecule_model::{Atom, Molecule};
use quantum_types::{Charge, Element, SpinMultiplicity};
use scf_core::{RhfConfig, compute_static_polarizability, run_rhf};
use vibrations::{
    FreqConfig, compute_anharmonic_vpt2, compute_frequencies, compute_raman_spectrum,
};

#[test]
fn h2o_rhf_sto3g_frequencies_and_thermochemistry() {
    let backend = CpuReferenceBackend::detect();
    // Pre-optimized RHF/STO-3G H2O geometry (Angstrom)
    let mol = Molecule::new(
        "H2O",
        vec![
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.0, 0.0, 0.129267]),
            Atom::from_angstrom(
                Element::from_symbol("H").expect("H"),
                [0.0, 0.753610, -0.517069],
            ),
            Atom::from_angstrom(
                Element::from_symbol("H").expect("H"),
                [0.0, -0.753610, -0.517069],
            ),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("H2O");

    let rhf_cfg = RhfConfig {
        energy_tol: 1.0e-11,
        density_rms_tol: 1.0e-10,
        ..Default::default()
    };
    let basis0 =
        load_builtin_basis("sto-3g", &mol, Some(BasisConvention::Cartesian)).expect("basis");
    let scf0 = run_rhf(&mol, &basis0, &backend, &rhf_cfg, None, |_| {}).expect("scf0");

    let fcfg = FreqConfig {
        symmetry_number: 2,
        ..Default::default()
    };
    let freq = compute_frequencies(&mol, scf0.total_energy_ha, &fcfg, |m| {
        let b = load_builtin_basis("sto-3g", m, Some(BasisConvention::Cartesian))?;
        let s = run_rhf(m, &b, &backend, &rhf_cfg, None, |_| {})?;
        let g = rhf_gradient(m, &b, &s, rhf_cfg.eri_threshold)?;
        Ok((g, s.dipole_au))
    })
    .expect("Freq");

    assert_eq!(freq.modes.len(), 3, "H2O has 3N-6 = 3 vibrational modes");
    assert_eq!(
        freq.n_imaginary, 0,
        "minimum should have 0 imaginary frequencies"
    );
    // RHF/STO-3G H2O harmonic frequencies are ~2170, ~4140, ~4390 cm^-1
    assert!(freq.modes[0].frequency_cm1 > 1900.0 && freq.modes[0].frequency_cm1 < 2400.0);
    assert!(freq.modes[1].frequency_cm1 > 3900.0 && freq.modes[1].frequency_cm1 < 4600.0);
    assert!(freq.modes[2].frequency_cm1 > 3900.0 && freq.modes[2].frequency_cm1 < 4600.0);
    assert!(freq.thermochemistry.zero_point_energy_ha > 0.02);
    assert!(freq.thermochemistry.entropy_total_cal_per_mol_k > 35.0);

    // Raman activities via normal-mode CPHF polarizability derivatives
    let raman = compute_raman_spectrum(&mol, &freq, 0.005, |m| {
        let b = load_builtin_basis("sto-3g", m, Some(BasisConvention::Cartesian))?;
        let s = run_rhf(m, &b, &backend, &rhf_cfg, None, |_| {})?;
        let pol = compute_static_polarizability(m, &b, &s)?;
        Ok(pol.tensor_au)
    })
    .expect("Raman");
    assert_eq!(raman.modes.len(), 3);
    assert!(raman.modes[1].raman_activity_a4_per_amu > 1.0);
    assert!(
        raman.modes[1].depolarization_ratio_u >= 0.0
            && raman.modes[1].depolarization_ratio_u <= 0.86
    );

    // VPT2 anharmonic frequencies
    let anharm = compute_anharmonic_vpt2(&mol, &freq, |m| {
        let b = load_builtin_basis("sto-3g", m, Some(BasisConvention::Cartesian))?;
        let s = run_rhf(m, &b, &backend, &rhf_cfg, None, |_| {})?;
        rhf_gradient(m, &b, &s, rhf_cfg.eri_threshold)
    })
    .expect("Anharmonic VPT2");
    assert_eq!(anharm.modes.len(), 3);
    assert!(
        anharm.modes[1].anharmonic_shift_cm1 < 0.0,
        "modes={:?}, zpe={}",
        anharm.modes,
        anharm.anharmonic_zpe_ha
    );
    assert!(
        anharm.anharmonic_zpe_ha > 0.015,
        "modes={:?}, chi={:?}, harm_zpe={}, anharm_zpe={}",
        anharm.modes,
        anharm.chi_matrix_cm1,
        anharm.harmonic_zpe_ha,
        anharm.anharmonic_zpe_ha
    );
}

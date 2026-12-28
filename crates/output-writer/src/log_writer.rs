//! Human-readable scientific `.log` formatter for OpenQC.

use std::fmt::Write as _;

use basis_sets::BasisSet;
use compute_backend::DeviceCapabilities;
use correlation_methods::{CasscfResult, CcsdResult, CisResult, Mp2Result};
use dft_core::DftResult;
use geometry_optimizer::{IrcResult, OptResult, ScanResult, TsOptResult};
use gradients::NuclearGradient;
use input_parser::ParsedJobDeck;
use molecule_model::Molecule;
use quantum_types::HARTREE_TO_EV;
use quantum_types::constants::AU_TO_DEBYE;
use scf_core::{NboAnalysisResult, NmrResult, RhfResult, RohfResult, UhfResult};
use solvation::SmdNonElectrostaticResult;
use vibrations::{AnharmonicResult, FrequencyResult, RamanResult};

use crate::charges::EspChargeResult;

fn write_banner(out: &mut String, deck: &ParsedJobDeck, caps: &DeviceCapabilities) {
    let _ = writeln!(
        out,
        "========================================================================"
    );
    let _ = writeln!(
        out,
        " OpenQC v{} -- Independent Open-Source Quantum Chemistry Engine",
        env!("CARGO_PKG_VERSION")
    );
    let _ = writeln!(
        out,
        " Backend: {:?} ({}) | Threads: {} | FP64: {}",
        caps.backend, caps.device_name, caps.logical_threads, caps.supports_fp64
    );
    let _ = writeln!(
        out,
        "========================================================================"
    );
    let _ = writeln!(out, " # {}", deck.route_line);
    let _ = writeln!(out, "Title:      {}", deck.title);
    let _ = writeln!(out, "Route:      # {}", deck.route_line);
    if let Some(banner) = input_parser::format_experimental_banner(deck) {
        let _ = writeln!(out, " {banner}");
    }
    if deck.nmr {
        let _ = writeln!(
            out,
            " Note: NMR shielding uses a common gauge origin, not GIAO."
        );
        if deck.nmr_giao_requested {
            let _ = writeln!(
                out,
                " Note: NMR=GIAO was requested, but GIAO is not implemented; using common gauge origin."
            );
        }
    }
}

fn write_orientation_table(out: &mut String, label: &str, molecule: &Molecule) {
    let _ = writeln!(out, "\n                         {label}:");
    let _ = writeln!(
        out,
        " ---------------------------------------------------------------------"
    );
    let _ = writeln!(
        out,
        " Center     Atomic      Atomic             Coordinates (Angstroms)"
    );
    let _ = writeln!(
        out,
        " Number     Number       Type             X           Y           Z"
    );
    let _ = writeln!(
        out,
        " ---------------------------------------------------------------------"
    );
    for (idx, atom) in molecule.atoms.iter().enumerate() {
        let [x, y, z] = atom.position_bohr.to_angstrom();
        let _ = writeln!(
            out,
            " {:6} {:10} {:11}    {:12.6}{:12.6}{:12.6}",
            idx + 1,
            atom.element.atomic_number,
            0,
            x,
            y,
            z
        );
    }
    let _ = writeln!(
        out,
        " ---------------------------------------------------------------------"
    );
}

/// Ensure `"Input orientation:"` reports the initial input geometry and
/// `"Final orientation (input frame; not reoriented):"` reports the final/current geometry
/// when optimization, scan, TS, or IRC moved the atoms.
pub fn rewrite_orientations(log_text: &mut String, initial_mol: &Molecule, final_mol: &Molecule) {
    const MARKER: &str = "\n                         Input orientation:\n";
    let Some(start) = log_text.find(MARKER) else {
        return;
    };
    let after_header = &log_text[start + MARKER.len()..];
    let Some(sep1) = after_header.find('\n') else {
        return;
    };
    let after_sep1 = &after_header[sep1 + 1..];
    let Some(hdr1) = after_sep1.find('\n') else {
        return;
    };
    let after_hdr1 = &after_sep1[hdr1 + 1..];
    let Some(hdr2) = after_hdr1.find('\n') else {
        return;
    };
    let after_hdr2 = &after_hdr1[hdr2 + 1..];
    let Some(sep2) = after_hdr2.find('\n') else {
        return;
    };
    let body = &after_hdr2[sep2 + 1..];
    let Some(end_rel) =
        body.find(" ---------------------------------------------------------------------")
    else {
        return;
    };
    let table_end = start
        + MARKER.len()
        + (sep1 + 1)
        + (hdr1 + 1)
        + (hdr2 + 1)
        + (sep2 + 1)
        + end_rel
        + " ---------------------------------------------------------------------".len();
    let table_end = if log_text.as_bytes().get(table_end) == Some(&b'\n') {
        table_end + 1
    } else {
        table_end
    };

    let mut replacement = String::new();
    write_orientation_table(&mut replacement, "Input orientation", initial_mol);
    write_orientation_table(
        &mut replacement,
        "Final orientation (input frame; not reoriented)",
        final_mol,
    );
    log_text.replace_range(start..table_end, &replacement);
}

fn write_mulliken_section(out: &mut String, molecule: &Molecule, charges: &[f64]) {
    let _ = writeln!(out, "\n Mulliken charges:");
    let _ = writeln!(out, "               1");
    let mut sum = 0.0;
    for (idx, (atom, &q)) in molecule.atoms.iter().zip(charges.iter()).enumerate() {
        sum += q;
        let _ = writeln!(
            out,
            "  {:4}  {:2}   {:10.6}",
            idx + 1,
            atom.element.symbol,
            q
        );
    }
    let _ = writeln!(out, " Sum of Mulliken charges = {:10.5}", sum);
}

fn write_dipole_section(out: &mut String, dipole_au: &[f64; 3], dipole_debye: f64) {
    let dx = dipole_au[0] * AU_TO_DEBYE;
    let dy = dipole_au[1] * AU_TO_DEBYE;
    let dz = dipole_au[2] * AU_TO_DEBYE;
    let _ = writeln!(out, "\n Dipole moment (field-independent basis, Debye):");
    let _ = writeln!(
        out,
        "    X= {:10.4}    Y= {:10.4}    Z= {:10.4}  Tot= {:10.4}",
        dx, dy, dz, dipole_debye
    );
}

/// Format a complete OpenQC `.log` report.
#[must_use]
pub fn format_log(
    deck: &ParsedJobDeck,
    basis: &BasisSet,
    caps: &DeviceCapabilities,
    rhf: &RhfResult,
) -> String {
    let mut out = String::with_capacity(4096);
    write_banner(&mut out, deck, caps);
    let _ = writeln!(
        out,
        "Basis:      {} ({:?}, {} functions, {} shells, {} primitives)",
        basis.name,
        basis.convention,
        basis.n_basis(),
        basis.shells.len(),
        basis.n_primitives()
    );
    let _ = writeln!(
        out,
        "Charge = {}  Multiplicity = {}  Electrons = {} (NBasis={}, NIndep={})",
        deck.molecule.charge.0,
        deck.molecule.multiplicity.0,
        rhf.n_electrons,
        rhf.n_basis,
        rhf.n_independent
    );

    write_orientation_table(&mut out, "Input orientation", &deck.molecule);

    let _ = writeln!(
        out,
        "\nNuclear Repulsion Energy = {:18.12} Hartree",
        rhf.nuclear_repulsion_ha
    );

    let _ = writeln!(out, "\nSCF Iteration Convergence (RHF / Pulay DIIS):");
    let _ = writeln!(
        out,
        "  Cycle       Total Energy (Eh)          Delta E      RMS(dP)     Max(DIIS)"
    );
    for c in &rhf.cycles {
        let _ = writeln!(
            out,
            "  {:5}  {:22.12}  {:14.6e}  {:11.4e}  {:11.4e}",
            c.cycle, c.total_energy_ha, c.delta_energy_ha, c.rms_density_change, c.max_diis_error
        );
    }

    let _ = writeln!(
        out,
        "\n SCF Done:  E(RHF) = {:18.12} A.U. after {:3} cycles",
        rhf.total_energy_ha,
        rhf.cycles.len()
    );
    write_scf_criteria_and_achieved(&mut out, &deck.scf_config, rhf.cycles.last());
    let _ = writeln!(
        out,
        "            Electronic Energy = {:18.12} A.U. | -V/T = {:.6}",
        rhf.electronic_energy_ha, rhf.virial_ratio
    );

    let _ = writeln!(out, "\nMolecular Orbital Energies:");
    for (i, &eps) in rhf.orbital_energies_ha.iter().enumerate() {
        let occ = if i < rhf.n_occ { "Occ" } else { "Vir" };
        let _ = writeln!(
            out,
            "  MO {:4} ({occ}): {:14.8} Eh  ({:10.4} eV)",
            i + 1,
            eps,
            eps * HARTREE_TO_EV
        );
    }

    if deck.print_population {
        write_mulliken_section(&mut out, &deck.molecule, &rhf.mulliken_charges);
    }

    write_dipole_section(&mut out, &rhf.dipole_au, rhf.dipole_debye);
    let _ = writeln!(out, "\nNormal termination of OpenQC.");
    out
}

/// Format a complete OpenQC `.log` report for a UHF calculation.
#[must_use]
pub fn format_log_uhf(
    deck: &ParsedJobDeck,
    basis: &BasisSet,
    caps: &DeviceCapabilities,
    uhf: &UhfResult,
) -> String {
    let mut out = String::with_capacity(4096);
    write_banner(&mut out, deck, caps);
    let _ = writeln!(
        out,
        "Basis:      {} ({:?}, {} functions) | Method: UHF",
        basis.name,
        basis.convention,
        basis.n_basis()
    );
    let _ = writeln!(
        out,
        "Charge = {}  Multiplicity = {}  Alpha = {}  Beta = {}",
        deck.molecule.charge.0, deck.molecule.multiplicity.0, uhf.n_alpha, uhf.n_beta
    );
    write_orientation_table(&mut out, "Input orientation", &deck.molecule);
    let _ = writeln!(
        out,
        "\n SCF Done:  E(UHF) = {:18.12} A.U. after {:3} cycles",
        uhf.total_energy_ha,
        uhf.cycles.len()
    );
    write_scf_criteria_and_achieved(&mut out, &deck.scf_config, uhf.cycles.last());
    let _ = writeln!(
        out,
        "            <S^2> = {:.6} (exact {:.6})",
        uhf.s_squared_expectation, uhf.s_squared_exact
    );
    if deck.print_population {
        write_mulliken_section(&mut out, &deck.molecule, &uhf.mulliken_charges);
        let _ = writeln!(out, "\nMulliken Spin Densities:");
        for (idx, (atom, &s)) in deck
            .molecule
            .atoms
            .iter()
            .zip(uhf.mulliken_spin_densities.iter())
            .enumerate()
        {
            let _ = writeln!(
                out,
                "  {:4} {:2}  spin={:10.6}",
                idx + 1,
                atom.element.symbol,
                s
            );
        }
    }
    write_dipole_section(&mut out, &uhf.dipole_au, uhf.dipole_debye);
    let _ = writeln!(out, "\nNormal termination of OpenQC.");
    out
}

/// Format a complete OpenQC `.log` report for an ROHF calculation.
#[must_use]
pub fn format_log_rohf(
    deck: &ParsedJobDeck,
    basis: &BasisSet,
    caps: &DeviceCapabilities,
    rohf: &RohfResult,
) -> String {
    let mut out = String::with_capacity(4096);
    write_banner(&mut out, deck, caps);
    let _ = writeln!(
        out,
        "Basis:      {} ({:?}, {} functions) | Method: ROHF",
        basis.name,
        basis.convention,
        basis.n_basis()
    );
    let _ = writeln!(
        out,
        "Charge = {}  Multiplicity = {}  Alpha = {}  Beta = {}",
        deck.molecule.charge.0, deck.molecule.multiplicity.0, rohf.n_alpha, rohf.n_beta
    );
    write_orientation_table(&mut out, "Input orientation", &deck.molecule);
    let _ = writeln!(
        out,
        "\n SCF Done:  E(ROHF) = {:18.12} A.U. after {:3} cycles",
        rohf.total_energy_ha,
        rohf.cycles.len()
    );
    write_scf_criteria_and_achieved(&mut out, &deck.scf_config, rohf.cycles.last());
    let _ = writeln!(
        out,
        "            <S^2> = {:.6} (exact {:.6})",
        rohf.s_squared_expectation, rohf.s_squared_exact
    );
    if deck.print_population {
        write_mulliken_section(&mut out, &deck.molecule, &rohf.mulliken_charges);
    }
    write_dipole_section(&mut out, &rohf.dipole_au, rohf.dipole_debye);
    let _ = writeln!(out, "\nNormal termination of OpenQC.");
    out
}

/// Format a complete OpenQC `.log` report for a Kohn-Sham DFT calculation.
#[must_use]
pub fn format_log_dft(
    deck: &ParsedJobDeck,
    basis: &BasisSet,
    caps: &DeviceCapabilities,
    dft: &DftResult,
) -> String {
    let mut out = String::with_capacity(4096);
    write_banner(&mut out, deck, caps);
    let _ = writeln!(
        out,
        "Functional: {} | Grid points: {} (N_elec_grid={:.6})",
        dft.functional.name(),
        dft.grid_points,
        dft.grid_integrated_electrons
    );
    let _ = writeln!(
        out,
        "Basis:      {} ({:?}, {} functions)",
        basis.name,
        basis.convention,
        basis.n_basis()
    );
    let _ = writeln!(
        out,
        "Charge = {}  Multiplicity = {}  Electrons = {}",
        deck.molecule.charge.0, deck.molecule.multiplicity.0, dft.n_electrons
    );
    write_orientation_table(&mut out, "Input orientation", &deck.molecule);
    let _ = writeln!(
        out,
        "\n SCF Done:  E({}) = {:18.12} A.U. after {:3} cycles",
        dft.functional.name(),
        dft.total_energy_ha,
        dft.cycles.len()
    );
    write_scf_criteria_and_achieved(&mut out, &deck.scf_config, dft.cycles.last());
    let _ = writeln!(out, "            E_xc = {:18.12} A.U.", dft.xc_energy_ha);
    if deck.print_population {
        write_mulliken_section(&mut out, &deck.molecule, &dft.mulliken_charges);
    }
    write_dipole_section(&mut out, &dft.dipole_au, dft.dipole_debye);
    let _ = writeln!(out, "\nNormal termination of OpenQC.");
    out
}

fn write_scf_criteria_and_achieved(
    out: &mut String,
    cfg: &scf_core::RhfConfig,
    last: Option<&scf_core::ScfCycleRecord>,
) {
    let rms_str = if cfg.require_density_rms {
        format!("{:.1e}", cfg.density_rms_tol)
    } else {
        "off".to_string()
    };
    let comm_str = cfg
        .commutator_tol
        .map_or_else(|| "off".to_string(), |v| format!("{v:.1e}"));
    let _ = writeln!(
        out,
        "            SCF Criteria: |dE| < {:.1e} | RMS(dP) < {} | max|[F,D]| < {}",
        cfg.energy_tol, rms_str, comm_str
    );
    if let Some(c) = last {
        let _ = writeln!(
            out,
            "            SCF Achieved: |dE| = {:.3e} | RMS(dP) = {:.2e} | max|[F,D]| = {:.2e}",
            c.delta_energy_ha.abs(),
            c.rms_density_change,
            c.max_diis_error
        );
    }
}

fn splice_before_termination(log_text: &mut String, section: &str) {
    let marker = "\nNormal termination of OpenQC.";
    if let Some(pos) = log_text.rfind(marker) {
        let tail = log_text[pos..].to_string();
        log_text.truncate(pos);
        log_text.push_str(section);
        log_text.push_str(&tail);
    } else {
        log_text.push_str(section);
    }
}

/// Append Gaussian-style Cartesian Forces (`-grad`) table to `.log`.
pub fn append_gradient_section(log_text: &mut String, molecule: &Molecule, grad: &NuclearGradient) {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "\n ***** Analytical Nuclear Forces (Hartrees/Bohr) *****"
    );
    let _ = writeln!(s, "  Center  Atomic              Forces (Hartrees/Bohr)");
    let _ = writeln!(
        s,
        "  Number  Number              X              Y              Z"
    );
    for (idx, (atom, g)) in molecule
        .atoms
        .iter()
        .zip(grad.gradient_ha_per_bohr.iter())
        .enumerate()
    {
        // Gaussian Prints Forces = -Gradient
        let _ = writeln!(
            s,
            "  {:6}  {:6}     {:13.8}  {:13.8}  {:13.8}",
            idx + 1,
            atom.element.atomic_number,
            -g[0],
            -g[1],
            -g[2]
        );
    }
    let _ = writeln!(
        s,
        "  Cartesian Gradient Norms: Max={:.6e}  RMS={:.6e} Eh/Bohr",
        grad.max_abs_component, grad.rms_component
    );
    splice_before_termination(log_text, &s);
}

/// Append Geometry Optimization trajectory and stationary geometry to `.log`.
pub fn append_opt_section(log_text: &mut String, opt: &OptResult) {
    let mut s = String::new();
    let _ = writeln!(s, "\n ***** Geometry Optimization Summary *****");
    let _ = writeln!(
        s,
        "  Step        Energy (Eh)       MaxForce     RMSForce      MaxDisp      RMSDisp  Conv"
    );
    for st in &opt.steps {
        let _ = writeln!(
            s,
            "  {:4}  {:18.10}  {:11.4e}  {:11.4e}  {:11.4e}  {:11.4e}   {}",
            st.step,
            st.energy_ha,
            st.max_force,
            st.rms_force,
            st.max_disp,
            st.rms_disp,
            if st.converged { "YES" } else { "NO" }
        );
        let conv_f = if st.converged { "YES" } else { "NO" };
        let _ = writeln!(
            s,
            " Maximum Force            {:10.6}     0.000450     {conv_f}",
            st.max_force
        );
        let _ = writeln!(
            s,
            " RMS     Force            {:10.6}     0.000300     {conv_f}",
            st.rms_force
        );
    }
    if opt.converged {
        let _ = writeln!(s, "  Stationary point found.");
    } else {
        let _ = writeln!(
            s,
            "  WARNING: Maximum optimization steps reached without full convergence."
        );
    }
    write_orientation_table(
        &mut s,
        "Final orientation (input frame; not reoriented)",
        &opt.final_molecule,
    );
    splice_before_termination(log_text, &s);
}

/// Append harmonic frequencies, IR intensities, and RRHO thermochemistry to `.log`.
pub fn append_freq_section(log_text: &mut String, molecule: &Molecule, freq: &FrequencyResult) {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "\n Harmonic frequencies (cm**-1), IR intensities (KM/Mole), Raman scattering activities (A**4/AMU):"
    );
    for chunk in freq.modes.chunks(3) {
        let _ = write!(s, "                     ");
        for m in chunk {
            let _ = write!(s, "{:12}", m.mode_index);
        }
        let _ = writeln!(s);
        let _ = write!(s, " Frequencies --  ");
        for m in chunk {
            let _ = write!(s, "{:12.4}", m.frequency_cm1);
        }
        let _ = writeln!(s);
        let _ = write!(s, " Red. masses --  ");
        for m in chunk {
            let _ = write!(s, "{:12.4}", m.reduced_mass_amu);
        }
        let _ = writeln!(s);
        let _ = write!(s, " Frc consts  --  ");
        for m in chunk {
            let _ = write!(s, "{:12.4}", m.force_constant_mdyne_per_a);
        }
        let _ = writeln!(s);
        let _ = write!(s, " IR Inten    --  ");
        for m in chunk {
            let _ = write!(s, "{:12.4}", m.ir_intensity_km_per_mol);
        }
        let _ = writeln!(s);
        let _ = write!(s, "  Atom  AN");
        for _ in chunk {
            let _ = write!(s, "      X      Y      Z");
        }
        let _ = writeln!(s);
        for (a_idx, atom) in molecule.atoms.iter().enumerate() {
            let _ = write!(s, "  {:4} {:3}", a_idx + 1, atom.element.atomic_number);
            for m in chunk {
                let d = m
                    .displacement_vectors
                    .get(a_idx)
                    .copied()
                    .unwrap_or([0.0; 3]);
                let _ = write!(s, "  {:5.2}  {:5.2}  {:5.2}", d[0], d[1], d[2]);
            }
            let _ = writeln!(s);
        }
        let _ = writeln!(s);
    }
    let _ = writeln!(s, " -------------------");
    let t = &freq.thermochemistry;
    let _ = writeln!(
        s,
        "\n  Temperature = {:.2} K | Pressure = {:.4} atm | Symmetry = {} | Imaginary = {}",
        t.temperature_k, t.pressure_atm, t.rotational_symmetry_number, freq.n_imaginary
    );
    let _ = writeln!(
        s,
        "  Zero-point correction=                           {:14.6} (Hartree/Particle)",
        t.zero_point_energy_ha
    );
    let _ = writeln!(
        s,
        "  Thermal correction to Energy=                    {:14.6}",
        t.thermal_correction_energy_ha
    );
    let _ = writeln!(
        s,
        "  Thermal correction to Enthalpy=                  {:14.6}",
        t.thermal_correction_enthalpy_ha
    );
    let _ = writeln!(
        s,
        "  Thermal correction to Gibbs Free Energy=         {:14.6}",
        t.thermal_correction_gibbs_ha
    );
    let _ = writeln!(
        s,
        "  Total Entropy=                                   {:14.4} cal/mol-K",
        t.entropy_total_cal_per_mol_k
    );
    let _ = writeln!(
        s,
        "  Sum of electronic and zero-point Energies=       {:16.8}",
        t.sum_electronic_and_zpe_ha
    );
    let _ = writeln!(
        s,
        "  Sum of electronic and thermal Energies=          {:16.8}",
        t.sum_electronic_and_thermal_energy_ha
    );
    let _ = writeln!(
        s,
        "  Sum of electronic and thermal Enthalpies=        {:16.8}",
        t.sum_electronic_and_thermal_enthalpy_ha
    );
    let _ = writeln!(
        s,
        "  Sum of electronic and thermal Free Energies=     {:16.8}",
        t.sum_electronic_and_thermal_gibbs_ha
    );
    splice_before_termination(log_text, &s);
}

/// Append Restricted MP2 correlation energy summary to `.log`.
pub fn append_mp2_section(log_text: &mut String, mp2: &Mp2Result) {
    let mut s = String::new();
    let _ = writeln!(s, "\n ***** Restricted MP2 Energy *****");
    let _ = writeln!(
        s,
        "  E2 = {:18.12}   E(SS) = {:16.12}   E(OS) = {:16.12}",
        mp2.mp2_correlation_energy_ha, mp2.same_spin_energy_ha, mp2.opposite_spin_energy_ha
    );
    let _ = writeln!(s, "  EUMP2 = {:20.12} A.U.", mp2.total_energy_ha);
    splice_before_termination(log_text, &s);
}

/// Append Singlet CIS vertical excited states table to `.log`.
pub fn append_cis_section(log_text: &mut String, cis: &CisResult) {
    let mut s = String::new();
    let _ = writeln!(s, "\n ***** Singlet CIS Excited States *****");
    for st in &cis.states {
        let nm = if st.excitation_energy_ev > 1.0e-8 {
            1_239.841_984 / st.excitation_energy_ev
        } else {
            0.0
        };
        let _ = writeln!(
            s,
            "  Excited State {:3}:  Singlet  {:10.4} eV  {:9.2} nm  f={:.4}  E={:16.10} Eh",
            st.state_index, st.excitation_energy_ev, nm, st.oscillator_strength, st.total_energy_ha
        );
        for &(occ, virt, coeff) in st.dominant_transitions.iter().take(4) {
            let _ = writeln!(s, "      MO {:4} -> {:4}    {:10.5}", occ, virt, coeff);
        }
    }
    splice_before_termination(log_text, &s);
}

pub fn append_ccsd_section(log_text: &mut String, cc: &CcsdResult) {
    let mut s = String::new();
    let _ = writeln!(s, "\n ***** Coupled-Cluster CCSD / CCSD(T) *****");
    let _ = writeln!(
        s,
        "  E(MP2_init) = {:18.12}   E(CCSD_corr) = {:18.12}   T1_diag = {:.6}",
        cc.mp2_correlation_energy_ha, cc.ccsd_correlation_energy_ha, cc.t1_diagnostic
    );
    if let Some(et) = cc.triples_correction_ha {
        let _ = writeln!(s, "  E(T)        = {:18.12}", et);
        let _ = writeln!(s, "  CCSD(T)=      {:20.12} A.U.", cc.total_energy_ha);
    } else {
        let _ = writeln!(s, "  E(Corr)=      {:20.12} A.U.", cc.total_energy_ha);
    }
    splice_before_termination(log_text, &s);
}

pub fn append_casscf_section(log_text: &mut String, cas: &CasscfResult) {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "\n ***** CASSCF({},{}) Active-Space MCSCF ({} determinants) *****",
        cas.n_active_electrons, cas.n_active_orbitals, cas.n_determinants
    );
    let _ = writeln!(
        s,
        "  E(CASSCF) = {:20.12} A.U.   ||g_orb|| = {:.3e}   ({} macro iters)",
        cas.total_energy_ha, cas.gradient_norm, cas.macro_iterations
    );
    let _ = write!(s, "  Natural Orbital Occupations:");
    for n in &cas.natural_orbital_occupations {
        let _ = write!(s, " {n:.5}");
    }
    let _ = writeln!(s);
    splice_before_termination(log_text, &s);
}

pub fn append_nmr_section(log_text: &mut String, nmr: &NmrResult) {
    let mut s = String::new();
    let mode = if nmr.is_giao {
        "HF GIAO (pending external PySCF validation)"
    } else {
        "common gauge origin, not GIAO"
    };
    let _ = writeln!(
        s,
        "\n ***** EXPERIMENTAL: SCF Magnetic Shielding Tensor ({mode}) (ppm) *****"
    );
    for sh in &nmr.atom_shieldings {
        let _ = writeln!(
            s,
            "  {:4} {:2}  Isotropic = {:10.4} ppm   Anisotropy = {:10.4} ppm   (Dia={:9.3}, Para={:9.3})",
            sh.atom_index + 1,
            sh.symbol,
            sh.isotropic_ppm,
            sh.anisotropy_ppm,
            sh.diamagnetic_iso_ppm,
            sh.paramagnetic_iso_ppm
        );
        let _ = writeln!(
            s,
            "          Eigenvalues: {:10.4} {:10.4} {:10.4}",
            sh.eigenvalues_ppm[0], sh.eigenvalues_ppm[1], sh.eigenvalues_ppm[2]
        );
        let _ = writeln!(
            s,
            "          Tensor: [{:9.4} {:9.4} {:9.4}; {:9.4} {:9.4} {:9.4}; {:9.4} {:9.4} {:9.4}]",
            sh.tensor_ppm[0],
            sh.tensor_ppm[1],
            sh.tensor_ppm[2],
            sh.tensor_ppm[3],
            sh.tensor_ppm[4],
            sh.tensor_ppm[5],
            sh.tensor_ppm[6],
            sh.tensor_ppm[7],
            sh.tensor_ppm[8]
        );
    }
    splice_before_termination(log_text, &s);
}

pub fn append_nbo_section(log_text: &mut String, nbo: &NboAnalysisResult) {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "\n ***** EXPERIMENTAL: NBO-style in-house population analysis; not output of the NBO program *****"
    );
    let _ = writeln!(
        s,
        "  Atom  No    Natural Charge     Core       Valence     Rydberg      Total"
    );
    for p in &nbo.atom_populations {
        let _ = writeln!(
            s,
            "  {:2}  {:4}    {:12.5}    {:8.5}    {:8.5}    {:8.5}    {:8.5}",
            p.symbol,
            p.atom_index + 1,
            p.natural_charge,
            p.core_population,
            p.valence_population,
            p.rydberg_population,
            p.total_population
        );
    }
    let _ = writeln!(
        s,
        "  Lewis Structures: {} LP / BD localized orbitals detected.",
        nbo.lewis_orbitals.len()
    );
    for lb in &nbo.lewis_orbitals {
        let atoms_s: Vec<String> = lb.atoms.iter().map(|a| (a + 1).to_string()).collect();
        let _ = writeln!(
            s,
            "    {} ({})  occ = {:.5}",
            lb.kind,
            atoms_s.join("-"),
            lb.occupancy
        );
    }
    splice_before_termination(log_text, &s);
}

pub fn append_esp_charges_section(
    log_text: &mut String,
    molecule: &Molecule,
    esp: &EspChargeResult,
) {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "\n ***** Electrostatic Potential Fitted Charges ({:?}, {} points) *****",
        esp.kind, esp.n_grid_points
    );
    for (i, (&q, atom)) in esp.atomic_charges.iter().zip(&molecule.atoms).enumerate() {
        let _ = writeln!(s, "  {:4} {:2}   {:12.6}", i + 1, atom.element.symbol, q);
    }
    let _ = writeln!(
        s,
        "  ESP Fit RMS={:.6e} Eh  RRMS={:.4}  | Dipole_Fit={:.4} D vs QM={:.4} D",
        esp.rms_esp_error_ha, esp.rrms, esp.fitted_dipole_debye, esp.qm_dipole_debye
    );
    splice_before_termination(log_text, &s);
}

pub fn append_raman_section(log_text: &mut String, raman: &RamanResult) {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "\n ***** Raman Scattering Activities (alpha_iso = {:.4} a0^3) *****",
        raman.isotropic_polarizability_au
    );
    let _ = writeln!(
        s,
        "  Mode   Freq(cm^-1)   Activity(A^4/amu)   Depolar(P)   Depolar(U)"
    );
    for m in &raman.modes {
        let _ = writeln!(
            s,
            "  {:4}   {:10.3}     {:14.4}     {:9.4}    {:9.4}",
            m.mode_index,
            m.frequency_cm1,
            m.raman_activity_a4_per_amu,
            m.depolarization_ratio_p,
            m.depolarization_ratio_u
        );
    }
    splice_before_termination(log_text, &s);
}

pub fn append_anharmonic_section(log_text: &mut String, anharm: &AnharmonicResult) {
    let mut s = String::new();
    let _ = writeln!(s, "\n ***** VPT2 Anharmonic Vibrational Analysis *****");
    let _ = writeln!(
        s,
        "  Mode   E(harm,cm^-1)   E(anharm,cm^-1)    Shift       X_ii"
    );
    for m in &anharm.modes {
        let _ = writeln!(
            s,
            "  {:4}    {:11.3}      {:11.3}      {:8.3}   {:8.3}",
            m.mode_index, m.harmonic_cm1, m.anharmonic_cm1, m.anharmonic_shift_cm1, m.x_ii_cm1
        );
    }
    let _ = writeln!(
        s,
        "  Harmonic ZPE = {:.6} Eh   |   Anharmonic ZPE = {:.6} Eh",
        anharm.harmonic_zpe_ha, anharm.anharmonic_zpe_ha
    );
    splice_before_termination(log_text, &s);
}

pub fn append_scan_section(log_text: &mut String, scan: &ScanResult) {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "\n ***** Potential Energy Surface Scan ({:?}) *****",
        scan.mode
    );
    let _ = writeln!(
        s,
        "  Step      Coord(au)          Energy (Eh)        RMS Force    Conv"
    );
    for pt in &scan.points {
        let q0 = pt.parameter_values_au.first().copied().unwrap_or(0.0);
        let _ = writeln!(
            s,
            "  {:4}   {:12.6}   {:18.12}   {:10.4e}   {}",
            pt.step,
            q0,
            pt.energy_ha,
            pt.rms_force,
            if pt.converged { "YES" } else { "NO" }
        );
    }
    splice_before_termination(log_text, &s);
}

pub fn append_ts_section(log_text: &mut String, ts: &TsOptResult) {
    let mut s = String::new();
    let _ = writeln!(s, "\n ***** Transition State (Opt=TS) Summary *****");
    let _ = writeln!(
        s,
        "  Converged: {} | Steps: {} | E(TS) = {:18.12} Eh | Negative Hessian Modes = {} (min eig = {:.5})",
        ts.converged,
        ts.steps.len(),
        ts.final_energy_ha,
        ts.n_negative_eigenvalues,
        ts.ts_frequency_eigenvalue_ha_bohr2
    );
    write_orientation_table(&mut s, "Transition state orientation", &ts.final_molecule);
    splice_before_termination(log_text, &s);
}

pub fn append_irc_section(log_text: &mut String, irc: &IrcResult) {
    let mut s = String::new();
    let _ = writeln!(s, "\n ***** Intrinsic Reaction Coordinate (IRC) Path *****");
    let _ = writeln!(
        s,
        "  Pt   RxnCoord(amu^1/2*Bohr)      Energy (Eh)        RMS Force"
    );
    for pt in &irc.points {
        let _ = writeln!(
            s,
            "  {:3}   {:18.6}      {:18.12}   {:10.4e}",
            pt.step_index, pt.reaction_coord_amu_sqrt_bohr, pt.energy_ha, pt.rms_force
        );
    }
    splice_before_termination(log_text, &s);
}

pub fn append_smd_section(log_text: &mut String, solvent: &str, smd: &SmdNonElectrostaticResult) {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "\n ***** SMD (experimental) Non-Electrostatic Solvation ({solvent}) *****"
    );
    let _ = writeln!(
        s,
        "  SASA = {:.3} A^2   G_CDS = {:.4} kcal/mol ({:.8} Eh)",
        smd.sasa_total_ang2, smd.cds_energy_kcal_mol, smd.cds_energy_ha
    );
    splice_before_termination(log_text, &s);
}

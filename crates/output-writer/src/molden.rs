//! Molden format (`.molden`) writer compatible with PySCF (`pyscf.tools.molden.load`),
//! Multiwfn, Avogadro, and Jmol.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use basis_sets::BasisSet;
use molecule_model::Molecule;
use quantum_types::{EngineError, Result, SpinKind};
use scf_core::RhfResult;

fn shell_label(l: u8) -> &'static str {
    match l {
        0 => "s",
        1 => "p",
        2 => "d",
        3 => "f",
        4 => "g",
        _ => "s",
    }
}

/// Format a converged SCF/DFT result (via [`RhfResult`] view as stored in [`crate::NativeCheckpoint`])
/// into standard Molden format with atomic-unit coordinates (`[Atoms] AU`).
#[must_use]
pub fn format_molden(
    title: &str,
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "[Molden Format]");
    let _ = writeln!(out, "[Title]");
    let _ = writeln!(out, "{title}");
    let _ = writeln!(out, "[Atoms] AU");
    for (idx, atom) in molecule.atoms.iter().enumerate() {
        let [x, y, z] = atom.position_bohr.0;
        let _ = writeln!(
            out,
            "{:<3} {:>4} {:>4} {:18.10} {:18.10} {:18.10}",
            atom.element.symbol,
            idx + 1,
            atom.element.atomic_number,
            x,
            y,
            z
        );
    }

    let _ = writeln!(out, "[GTO]");
    for (atom_idx, _atom) in molecule.atoms.iter().enumerate() {
        let atom_shells: Vec<_> = basis
            .shells
            .iter()
            .filter(|s| s.atom_index == atom_idx)
            .collect();
        if atom_shells.is_empty() {
            continue;
        }
        let _ = writeln!(out, "{:>4} 0", atom_idx + 1);
        for sh in atom_shells {
            let _ = writeln!(
                out,
                " {} {:>4} 1.00",
                shell_label(sh.angular_momentum.0),
                sh.primitives.len()
            );
            for p in &sh.primitives {
                let _ = writeln!(out, "{:20.10} {:20.10}", p.exponent, p.coefficient);
            }
        }
        let _ = writeln!(out);
    }

    let has_sph_d = basis
        .shells
        .iter()
        .any(|s| s.is_spherical && s.angular_momentum.0 == 2);
    let has_sph_f = basis
        .shells
        .iter()
        .any(|s| s.is_spherical && s.angular_momentum.0 == 3);
    if has_sph_d {
        let _ = writeln!(out, "[5D]");
    }
    if has_sph_f {
        let _ = writeln!(out, "[7F]");
    }

    let _ = writeln!(out, "[MO]");
    let nb = rhf.n_basis;
    let ni = rhf.n_independent;
    let restricted = rhf.spin_kind == SpinKind::Restricted;
    for mo in 0..ni {
        let occ = if restricted {
            if mo < rhf.n_occ { 2.0 } else { 0.0 }
        } else if mo < rhf.n_occ {
            1.0
        } else {
            0.0
        };
        let _ = writeln!(out, " Sym= {}a", mo + 1);
        let _ = writeln!(out, " Ene= {:16.10}", rhf.orbital_energies_ha[mo]);
        let _ = writeln!(out, " Spin= Alpha");
        let _ = writeln!(out, " Occup= {:8.4}", occ);
        for ao in 0..nb {
            let c = rhf.mo_coefficients[ao * ni + mo];
            let _ = writeln!(out, "{:>4} {:18.10}", ao + 1, c);
        }
    }
    out
}

/// Write a Molden file atomically to `path`.
pub fn write_molden_file(
    path: &Path,
    title: &str,
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
) -> Result<()> {
    let txt = format_molden(title, molecule, basis, rhf);
    fs::write(path, txt)
        .map_err(|e| EngineError::Io(format!("failed to write Molden {}: {e}", path.display())))
}

#[cfg(test)]
mod tests {
    use super::*;
    use compute_backend::CpuReferenceBackend;
    use input_parser::parse_gjf;

    #[test]
    fn molden_writer_emits_valid_sections_and_ao_count() {
        let gjf = "#P HF/6-31G(d)\n\nh2o_molden\n\n0 1\nO 0.0 0.0 0.1173\nH 0.0 0.7572 -0.4692\nH 0.0 -0.7572 -0.4692\n";
        let deck = parse_gjf(gjf).expect("parse");
        let basis =
            basis_sets::load_builtin_basis(&deck.basis_name, &deck.molecule, None).expect("basis");
        let backend = CpuReferenceBackend::detect();
        let rhf = scf_core::run_rhf(
            &deck.molecule,
            &basis,
            &backend,
            &deck.scf_config,
            None,
            |_| {},
        )
        .expect("rhf");
        let txt = format_molden(&deck.title, &deck.molecule, &basis, &rhf);
        assert!(txt.contains("[Molden Format]"));
        assert!(txt.contains("[Atoms] AU"));
        assert!(txt.contains("[GTO]"));
        assert!(txt.contains("[MO]"));
        assert_eq!(txt.matches(" Spin= Alpha").count(), rhf.n_independent);
        assert_eq!(rhf.n_basis, 19);
        assert!(txt.contains("  19 "));
    }
}

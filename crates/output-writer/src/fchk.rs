//! Formatted checkpoint (`.fchk`) exporter compatible with OpenQB and standard visualizers.

use std::fmt::Write as _;

use basis_sets::{BasisSet, ContractedShell};
use dft_core::DftResult;
use molecule_model::Molecule;
use scf_core::{RhfResult, RohfResult, UhfResult};
use vibrations::FrequencyResult;

/// Format an RHF calculation as a standard ASCII `.fchk` formatted checkpoint.
///
/// Permutes internal CCA Cartesian `d` (`xx,xy,xz,yy,yz,zz`) and spherical `5d` (`m=-2..+2`)
/// AO indices into documented Gaussian `.fchk` ordering (`xx,yy,zz,xy,xz,yz` and `m=0,+1,-1,+2,-2`).
#[must_use]
pub fn format_fchk(
    title: &str,
    basis_name: &str,
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
) -> String {
    format_fchk_inner(
        title,
        "RHF",
        basis_name,
        molecule,
        basis,
        rhf.n_electrons,
        rhf.n_occ,
        rhf.n_occ,
        rhf.n_basis,
        rhf.n_independent,
        rhf.total_energy_ha,
        &rhf.orbital_energies_ha,
        None,
        &rhf.mo_coefficients,
        None,
        &rhf.density_matrix,
        None,
        &rhf.mulliken_charges,
        &rhf.dipole_au,
    )
}

/// Format a UHF calculation as a standard ASCII `.fchk` with Alpha/Beta orbitals and Spin SCF Density.
#[must_use]
pub fn format_fchk_uhf(
    title: &str,
    basis_name: &str,
    molecule: &Molecule,
    basis: &BasisSet,
    uhf: &UhfResult,
) -> String {
    let total_dens: Vec<f64> = uhf
        .alpha_density_matrix
        .iter()
        .zip(uhf.beta_density_matrix.iter())
        .map(|(a, b)| a + b)
        .collect();
    let spin_dens: Vec<f64> = uhf
        .alpha_density_matrix
        .iter()
        .zip(uhf.beta_density_matrix.iter())
        .map(|(a, b)| a - b)
        .collect();
    format_fchk_inner(
        title,
        "UHF",
        basis_name,
        molecule,
        basis,
        uhf.n_electrons,
        uhf.n_alpha,
        uhf.n_beta,
        uhf.n_basis,
        uhf.n_independent,
        uhf.total_energy_ha,
        &uhf.alpha_orbital_energies_ha,
        Some(&uhf.beta_orbital_energies_ha),
        &uhf.alpha_mo_coefficients,
        Some(&uhf.beta_mo_coefficients),
        &total_dens,
        Some(&spin_dens),
        &uhf.mulliken_charges,
        &uhf.dipole_au,
    )
}

/// Format an ROHF calculation as a standard ASCII `.fchk` with Spin SCF Density.
#[must_use]
pub fn format_fchk_rohf(
    title: &str,
    basis_name: &str,
    molecule: &Molecule,
    basis: &BasisSet,
    rohf: &RohfResult,
) -> String {
    let total_dens: Vec<f64> = rohf
        .alpha_density_matrix
        .iter()
        .zip(rohf.beta_density_matrix.iter())
        .map(|(a, b)| a + b)
        .collect();
    let spin_dens: Vec<f64> = rohf
        .alpha_density_matrix
        .iter()
        .zip(rohf.beta_density_matrix.iter())
        .map(|(a, b)| a - b)
        .collect();
    format_fchk_inner(
        title,
        "ROHF",
        basis_name,
        molecule,
        basis,
        rohf.n_electrons,
        rohf.n_alpha,
        rohf.n_beta,
        rohf.n_basis,
        rohf.n_independent,
        rohf.total_energy_ha,
        &rohf.orbital_energies_ha,
        None,
        &rohf.mo_coefficients,
        None,
        &total_dens,
        Some(&spin_dens),
        &rohf.mulliken_charges,
        &rohf.dipole_au,
    )
}

/// Format a DFT (`RKS` or `UKS`) calculation as a standard ASCII `.fchk`.
#[must_use]
pub fn format_fchk_dft(
    title: &str,
    basis_name: &str,
    molecule: &Molecule,
    basis: &BasisSet,
    dft: &DftResult,
) -> String {
    let (total_dens, spin_dens) = match &dft.beta_density_matrix {
        Some(pb) => {
            let tot: Vec<f64> = dft
                .alpha_density_matrix
                .iter()
                .zip(pb.iter())
                .map(|(a, b)| a + b)
                .collect();
            let sp: Vec<f64> = dft
                .alpha_density_matrix
                .iter()
                .zip(pb.iter())
                .map(|(a, b)| a - b)
                .collect();
            (tot, Some(sp))
        }
        None => (dft.alpha_density_matrix.clone(), None),
    };
    let label = format!(
        "{}{}",
        if dft.beta_density_matrix.is_some() {
            "U"
        } else {
            "R"
        },
        dft.functional.name()
    );
    format_fchk_inner(
        title,
        &label,
        basis_name,
        molecule,
        basis,
        dft.n_electrons,
        dft.n_alpha,
        dft.n_beta,
        dft.n_basis,
        dft.n_independent,
        dft.total_energy_ha,
        &dft.alpha_orbital_energies_ha,
        dft.beta_orbital_energies_ha.as_deref(),
        &dft.alpha_mo_coefficients,
        dft.beta_mo_coefficients.as_deref(),
        &total_dens,
        spin_density_ref(spin_dens.as_deref()),
        &dft.mulliken_charges,
        &dft.dipole_au,
    )
}

fn spin_density_ref(opt: Option<&[f64]>) -> Option<&[f64]> {
    opt
}

#[allow(clippy::too_many_arguments)]
fn format_fchk_inner(
    title: &str,
    method_label: &str,
    basis_name: &str,
    molecule: &Molecule,
    basis: &BasisSet,
    n_electrons: usize,
    n_alpha: usize,
    n_beta: usize,
    n_basis: usize,
    n_independent: usize,
    total_energy_ha: f64,
    alpha_eps: &[f64],
    beta_eps: Option<&[f64]>,
    alpha_mo: &[f64],
    beta_mo: Option<&[f64]>,
    total_density: &[f64],
    spin_density: Option<&[f64]>,
    mulliken_charges: &[f64],
    dipole_au: &[f64; 3],
) -> String {
    let mut out = String::with_capacity(8192);
    let clean_title: String = title.chars().take(72).collect();
    let _ = writeln!(out, "{clean_title}");
    let _ = writeln!(out, "{:<10}{:<30}{:>30}", "SP", method_label, basis_name);

    write_i_scalar(&mut out, "Number of atoms", molecule.atoms.len() as i64);
    write_i_scalar(&mut out, "Charge", i64::from(molecule.charge.0));
    write_i_scalar(&mut out, "Multiplicity", i64::from(molecule.multiplicity.0));
    write_i_scalar(&mut out, "Number of electrons", n_electrons as i64);
    write_i_scalar(&mut out, "Number of alpha electrons", n_alpha as i64);
    write_i_scalar(&mut out, "Number of beta electrons", n_beta as i64);
    write_i_scalar(&mut out, "Number of basis functions", n_basis as i64);
    write_i_scalar(
        &mut out,
        "Number of independent functions",
        n_independent as i64,
    );
    write_i_scalar(
        &mut out,
        "Number of contracted shells",
        basis.shells.len() as i64,
    );
    write_i_scalar(
        &mut out,
        "Number of primitive shells",
        basis.n_primitives() as i64,
    );
    let pure_cart_d = i64::from(
        basis
            .shells
            .iter()
            .any(|s| s.angular_momentum.0 == 2 && !s.is_spherical),
    );
    let pure_cart_f = i64::from(
        basis
            .shells
            .iter()
            .any(|s| s.angular_momentum.0 == 3 && !s.is_spherical),
    );
    write_i_scalar(&mut out, "Pure/Cartesian d shells", pure_cart_d);
    write_i_scalar(&mut out, "Pure/Cartesian f shells", pure_cart_f);
    let max_l = basis
        .shells
        .iter()
        .map(|s| i64::from(s.angular_momentum.0))
        .max()
        .unwrap_or(0);
    write_i_scalar(&mut out, "Highest angular momentum", max_l);
    let max_deg = basis
        .shells
        .iter()
        .map(|s| s.primitives.len() as i64)
        .max()
        .unwrap_or(1);
    write_i_scalar(&mut out, "Largest degree of contraction", max_deg);

    let atomic_numbers: Vec<i64> = molecule
        .atoms
        .iter()
        .map(|a| i64::from(a.element.atomic_number))
        .collect();
    write_i_array(&mut out, "Atomic numbers", &atomic_numbers);

    let nuclear_charges: Vec<f64> = molecule.atoms.iter().map(|a| a.nuclear_charge).collect();
    write_r_array(&mut out, "Nuclear charges", &nuclear_charges);

    let mut coords = Vec::with_capacity(molecule.atoms.len() * 3);
    for atom in &molecule.atoms {
        coords.extend_from_slice(&atom.position_bohr.0);
    }
    write_r_array(&mut out, "Current cartesian coordinates", &coords);

    let int_weights: Vec<i64> = molecule
        .atoms
        .iter()
        .map(|a| a.mass_amu.round() as i64)
        .collect();
    write_i_array(&mut out, "Integer atomic weights", &int_weights);
    let atomic_weights: Vec<f64> = molecule.atoms.iter().map(|a| a.mass_amu).collect();
    write_r_array(&mut out, "Real atomic weights", &atomic_weights);

    // Shell metadata
    let shell_types: Vec<i64> = basis.shells.iter().map(fchk_shell_type).collect();
    let n_prims: Vec<i64> = basis
        .shells
        .iter()
        .map(|s| s.primitives.len() as i64)
        .collect();
    let shell_to_atom: Vec<i64> = basis
        .shells
        .iter()
        .map(|s| (s.atom_index + 1) as i64)
        .collect();
    let mut prim_exps = Vec::with_capacity(basis.n_primitives());
    let mut prim_coeffs = Vec::with_capacity(basis.n_primitives());
    let mut shell_coords = Vec::with_capacity(basis.shells.len() * 3);
    for shell in &basis.shells {
        for p in &shell.primitives {
            prim_exps.push(p.exponent);
            prim_coeffs.push(p.coefficient);
        }
        shell_coords.extend_from_slice(&shell.center_bohr.0);
    }

    write_i_array(&mut out, "Shell types", &shell_types);
    write_i_array(&mut out, "Number of primitives per shell", &n_prims);
    write_i_array(&mut out, "Shell to atom map", &shell_to_atom);
    write_r_array(&mut out, "Primitive exponents", &prim_exps);
    write_r_array(&mut out, "Contraction coefficients", &prim_coeffs);
    write_r_array(&mut out, "Coordinates of each shell", &shell_coords);

    write_r_scalar(&mut out, "SCF Energy", total_energy_ha);
    write_r_scalar(&mut out, "Total Energy", total_energy_ha);
    write_r_array(&mut out, "Alpha Orbital Energies", alpha_eps);
    if let Some(beps) = beta_eps {
        write_r_array(&mut out, "Beta Orbital Energies", beps);
    }

    let perm = fchk_ao_permutation(basis);
    let mut mo_a_fchk = Vec::with_capacity(n_basis * n_independent);
    for mo in 0..n_independent {
        for &internal_ao in &perm {
            mo_a_fchk.push(alpha_mo[internal_ao * n_independent + mo]);
        }
    }
    write_r_array(&mut out, "Alpha MO coefficients", &mo_a_fchk);

    if let Some(bmo) = beta_mo {
        let mut mo_b_fchk = Vec::with_capacity(n_basis * n_independent);
        for mo in 0..n_independent {
            for &internal_ao in &perm {
                mo_b_fchk.push(bmo[internal_ao * n_independent + mo]);
            }
        }
        write_r_array(&mut out, "Beta MO coefficients", &mo_b_fchk);
    }

    let mut lt_dens = Vec::with_capacity(n_basis * (n_basis + 1) / 2);
    for (i, &pi) in perm.iter().enumerate() {
        for &pj in perm.iter().take(i + 1) {
            lt_dens.push(total_density[pi * n_basis + pj]);
        }
    }
    write_r_array(&mut out, "Total SCF Density", &lt_dens);

    if let Some(sd) = spin_density {
        let mut lt_spin = Vec::with_capacity(n_basis * (n_basis + 1) / 2);
        for (i, &pi) in perm.iter().enumerate() {
            for &pj in perm.iter().take(i + 1) {
                lt_spin.push(sd[pi * n_basis + pj]);
            }
        }
        write_r_array(&mut out, "Spin SCF Density", &lt_spin);
    }

    write_r_array(&mut out, "Mulliken Charges", mulliken_charges);
    write_r_array(&mut out, "Dipole Moment", dipole_au);

    out
}

/// Update the Gaussian FCHK line-2 job type field (columns 1..=10, e.g. `SP`, `FOpt`, `Freq`, `IRC`, `Scan`, `Force`, `TS`).
pub fn set_fchk_job_type(fchk_text: &mut String, job_type: &str) {
    let mut lines = fchk_text.splitn(3, '\n');
    let Some(title_line) = lines.next() else {
        return;
    };
    let Some(header_line) = lines.next() else {
        return;
    };
    let rest = lines.next().unwrap_or("");
    let suffix = header_line.get(10..).unwrap_or(header_line);
    let mut updated = String::with_capacity(fchk_text.len() + 16);
    updated.push_str(title_line);
    updated.push('\n');
    let _ = writeln!(updated, "{:<10}{suffix}", job_type);
    updated.push_str(rest);
    *fchk_text = updated;
}

/// Append Cartesian nuclear gradient (`Cartesian Gradient`, $3N$) to `.fchk`.
pub fn append_fchk_gradient_section(fchk_text: &mut String, grad: &[[f64; 3]]) {
    if !grad.is_empty() {
        let mut flat = Vec::with_capacity(grad.len() * 3);
        for g in grad {
            flat.extend_from_slice(g);
        }
        write_r_array(fchk_text, "Cartesian Gradient", &flat);
    }
}

/// Append Cartesian Hessian (`Cartesian Force Constants`), `Number of Normal Modes`,
/// `Vib-AtMass`, Gaussian-width `Vib-E2`, and `Vib-Modes` to `.fchk`.
pub fn append_fchk_freq_section(
    fchk_text: &mut String,
    molecule: &Molecule,
    freq: &FrequencyResult,
) {
    let n_dim = 3 * molecule.atoms.len();
    if freq.hessian_hartree_per_bohr2.len() == n_dim * n_dim && n_dim > 0 {
        let mut lt = Vec::with_capacity(n_dim * (n_dim + 1) / 2);
        for i in 0..n_dim {
            for j in 0..=i {
                lt.push(freq.hessian_hartree_per_bohr2[i * n_dim + j]);
            }
        }
        write_r_array(fchk_text, "Cartesian Force Constants", &lt);
    }

    if !freq.modes.is_empty() {
        let n_modes = freq.modes.len();
        write_i_scalar(fchk_text, "Number of Normal Modes", n_modes as i64);
        let at_masses: Vec<f64> = molecule.atoms.iter().map(|a| a.mass_amu).collect();
        write_r_array(fchk_text, "Vib-AtMass", &at_masses);

        let mut vib_e2 = vec![0.0; n_modes * 14];
        for (i, m) in freq.modes.iter().enumerate() {
            vib_e2[i] = m.frequency_cm1;
            vib_e2[n_modes + i] = m.reduced_mass_amu;
            vib_e2[2 * n_modes + i] = m.force_constant_mdyne_per_a;
            vib_e2[3 * n_modes + i] = m.ir_intensity_km_per_mol;
        }
        write_r_array(fchk_text, "Vib-E2", &vib_e2);

        let mut vib_modes = Vec::with_capacity(n_modes * n_dim);
        for m in &freq.modes {
            for disp in &m.displacement_vectors {
                vib_modes.extend_from_slice(disp);
            }
        }
        write_r_array(fchk_text, "Vib-Modes", &vib_modes);
    }
}

fn fchk_shell_type(s: &ContractedShell) -> i64 {
    let l = i64::from(s.angular_momentum.0);
    if l >= 2 && s.is_spherical { -l } else { l }
}

/// Map `fchk_ao_index -> internal_ao_index`.
fn fchk_ao_permutation(basis: &BasisSet) -> Vec<usize> {
    let mut perm = Vec::with_capacity(basis.n_basis());
    for (s_idx, shell) in basis.shells.iter().enumerate() {
        let off = basis.shell_ao_offsets[s_idx];
        let l = shell.angular_momentum.0;
        match (l, shell.is_spherical) {
            (0, _) => perm.push(off),
            (1, _) => perm.extend([off, off + 1, off + 2]), // x, y, z match
            (2, false) => {
                // Internal CCA: 0:xx, 1:xy, 2:xz, 3:yy, 4:yz, 5:zz
                // Gaussian fchk: xx, yy, zz, xy, xz, yz -> [0, 3, 5, 1, 2, 4]
                perm.extend([off, off + 3, off + 5, off + 1, off + 2, off + 4]);
            }
            (2, true) => {
                // Internal m=-2..+2: 0:xy, 1:yz, 2:z2, 3:xz, 4:x2-y2
                // Gaussian fchk 5d: m=0, +1, -1, +2, -2 -> [2, 3, 1, 4, 0]
                perm.extend([off + 2, off + 3, off + 1, off + 4, off]);
            }
            (3, true) => {
                // Internal m=-3..+3 (0..7), Gaussian 7f: m=0, +1, -1, +2, -2, +3, -3
                perm.extend([off + 3, off + 4, off + 2, off + 5, off + 1, off + 6, off]);
            }
            _ => {
                for k in 0..shell.n_functions() {
                    perm.push(off + k);
                }
            }
        }
    }
    perm
}

fn write_i_scalar(out: &mut String, label: &str, val: i64) {
    let _ = writeln!(out, "{label:<43}I     {val:>12}");
}

fn write_r_scalar(out: &mut String, label: &str, val: f64) {
    let _ = writeln!(out, "{label:<43}R     {val:22.15E}");
}

fn write_i_array(out: &mut String, label: &str, vals: &[i64]) {
    let _ = writeln!(out, "{label:<43}I   N={:>12}", vals.len());
    for (idx, v) in vals.iter().enumerate() {
        let _ = write!(out, "{v:>12}");
        if idx % 6 == 5 || idx + 1 == vals.len() {
            out.push('\n');
        }
    }
}

fn write_r_array(out: &mut String, label: &str, vals: &[f64]) {
    let _ = writeln!(out, "{label:<43}R   N={:>12}", vals.len());
    for (idx, v) in vals.iter().enumerate() {
        let _ = write!(out, "{v:16.8E}");
        if idx % 5 == 4 || idx + 1 == vals.len() {
            out.push('\n');
        }
    }
}

/// Summary & extracted checkpoint data parsed from a Gaussian `.fchk` file (`ChkChk` / `FreqChk` / `UnFchk`).
#[derive(Debug, Clone, Default)]
pub struct FchkSummary {
    pub title: String,
    pub method_basis_line: String,
    pub n_atoms: usize,
    pub n_electrons: usize,
    pub charge: i32,
    pub multiplicity: u16,
    pub n_basis: usize,
    pub total_energy_ha: Option<f64>,
    pub atomic_numbers: Vec<u16>,
    pub coords_bohr: Vec<[f64; 3]>,
    pub atomic_masses_amu: Vec<f64>,
    pub has_gradient: bool,
    pub has_hessian: bool,
    pub hessian_full: Option<Vec<f64>>,
    pub dipole_au: Option<[f64; 3]>,
    pub alpha_orbital_energies_ha: Vec<f64>,
}

/// Inspect and parse summary metadata, geometry, orbitals, and Cartesian Force Constants from `.fchk`.
pub fn inspect_fchk(text: &str) -> quantum_types::Result<FchkSummary> {
    let mut lines = text.lines();
    let title = lines.next().unwrap_or("").trim().to_string();
    let method_basis_line = lines.next().unwrap_or("").trim().to_string();
    let mut sum = FchkSummary {
        title,
        method_basis_line,
        ..Default::default()
    };

    let all_lines: Vec<&str> = lines.collect();
    let mut i = 0usize;
    let mut hess_lt = Vec::new();
    let mut coords_flat = Vec::new();

    while i < all_lines.len() {
        let line = all_lines[i];
        i += 1;
        if line.len() < 45 {
            continue;
        }
        let label = line[..43].trim();
        let rest = line[43..].trim();
        if rest.starts_with("I   N=") || rest.starts_with("R   N=") {
            let is_real = rest.starts_with('R');
            let count: usize = rest
                .split("N=")
                .nth(1)
                .and_then(|s| s.trim().parse().ok())
                .unwrap_or(0);
            let mut vals_f = Vec::with_capacity(if is_real { count } else { 0 });
            let mut vals_i = Vec::with_capacity(if is_real { 0 } else { count });
            while (if is_real { vals_f.len() } else { vals_i.len() }) < count && i < all_lines.len()
            {
                for tok in all_lines[i].split_whitespace() {
                    if is_real {
                        if let Ok(v) = tok.parse::<f64>() {
                            vals_f.push(v);
                        }
                    } else if let Ok(v) = tok.parse::<i64>() {
                        vals_i.push(v);
                    }
                }
                i += 1;
            }
            match label {
                "Atomic numbers" => {
                    sum.atomic_numbers = vals_i.into_iter().map(|z| z.max(1) as u16).collect();
                }
                "Current cartesian coordinates" => coords_flat = vals_f,
                "Real atomic weights" => sum.atomic_masses_amu = vals_f,
                "Cartesian Gradient" => sum.has_gradient = !vals_f.is_empty(),
                "Cartesian Force Constants" => {
                    sum.has_hessian = !vals_f.is_empty();
                    hess_lt = vals_f;
                }
                "Dipole Moment" if vals_f.len() >= 3 => {
                    sum.dipole_au = Some([vals_f[0], vals_f[1], vals_f[2]]);
                }
                "Alpha Orbital Energies" => sum.alpha_orbital_energies_ha = vals_f,
                _ => {}
            }
        } else if let Some(val_str) = rest.strip_prefix('I').map(str::trim) {
            if let Ok(v) = val_str.parse::<i64>() {
                match label {
                    "Number of atoms" => sum.n_atoms = v.max(0) as usize,
                    "Charge" => sum.charge = v as i32,
                    "Multiplicity" => sum.multiplicity = v.max(1) as u16,
                    "Number of electrons" => sum.n_electrons = v.max(0) as usize,
                    "Number of basis functions" => sum.n_basis = v.max(0) as usize,
                    _ => {}
                }
            }
        } else if let Some(val_str) = rest.strip_prefix('R').map(str::trim)
            && label == "Total Energy"
            && let Ok(v) = val_str.parse::<f64>()
        {
            sum.total_energy_ha = Some(v);
        }
    }

    for &chunk in coords_flat.as_chunks::<3>().0 {
        sum.coords_bohr.push(chunk);
    }
    let n_dim = 3 * sum.coords_bohr.len();
    if hess_lt.len() == n_dim * (n_dim + 1) / 2 && n_dim > 0 {
        let mut full = vec![0.0_f64; n_dim * n_dim];
        let mut idx = 0;
        for row in 0..n_dim {
            for col in 0..=row {
                let v = hess_lt[idx];
                full[row * n_dim + col] = v;
                full[col * n_dim + row] = v;
                idx += 1;
            }
        }
        sum.hessian_full = Some(full);
    }

    Ok(sum)
}

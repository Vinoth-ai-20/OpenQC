//! Gaussian `.cub` volumetric evaluator for electron density, spin density,
//! electrostatic potential (`Potential=SCF`), and molecular orbitals.

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use molecular_integrals::{cartesian_to_spherical_matrix, evaluate_esp_at_points};
use molecule_model::Molecule;
use quantum_types::{EngineError, Result};
use rayon::prelude::*;
use scf_core::RhfResult;
use std::path::Path;

use crate::cubman::CubeData;

/// Preset grid spacing in Bohr.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CubeGridQuality {
    Coarse,
    Medium,
    Fine,
}

impl CubeGridQuality {
    #[must_use]
    pub const fn spacing_bohr(self) -> f64 {
        match self {
            Self::Coarse => 0.35,
            Self::Medium => 0.20,
            Self::Fine => 0.12,
        }
    }
}

/// Property to evaluate onto the 3D volumetric grid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CubeKind {
    Density,
    SpinDensity,
    PotentialScf,
    MolecularOrbital(usize), // 0-based MO index
}

/// Evaluate the requested scalar field in parallel and write a standard Bohr `.cub` file.
///
/// Returns `[nx, ny, nz]` grid dimensions and the integrated scalar sum ($\sum v \cdot dV$).
pub fn evaluate_and_write_cube(
    path: &Path,
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
    kind: CubeKind,
    quality: CubeGridQuality,
) -> Result<([usize; 3], f64)> {
    evaluate_and_write_cube_with_spin(path, molecule, basis, rhf, None, kind, quality)
}

/// Evaluate total density, spin density, electrostatic potential, or MO volumetric cube onto disk.
pub fn evaluate_and_write_cube_with_spin(
    path: &Path,
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
    spin_density: Option<&[f64]>,
    kind: CubeKind,
    quality: CubeGridQuality,
) -> Result<([usize; 3], f64)> {
    let cube = evaluate_cube_data_with_spin(molecule, basis, rhf, spin_density, kind, quality)?;
    let integral = cube.stats().integral;
    let dims = cube.dims;
    cube.to_file(path)?;
    Ok((dims, integral))
}

/// Evaluate total density, spin density, ESP, or MO volumetric cube into an in-memory [`CubeData`].
pub fn evaluate_cube_data_with_spin(
    molecule: &Molecule,
    basis: &BasisSet,
    rhf: &RhfResult,
    spin_density: Option<&[f64]>,
    kind: CubeKind,
    quality: CubeGridQuality,
) -> Result<CubeData> {
    if let CubeKind::MolecularOrbital(mo_idx) = kind
        && mo_idx >= rhf.n_independent
    {
        return Err(EngineError::InvalidGeometry(format!(
            "MO index {mo_idx} out of bounds (n_independent={})",
            rhf.n_independent
        )));
    }
    let density_ptr = match kind {
        CubeKind::SpinDensity => match spin_density {
            Some(sd) => sd,
            None => &[],
        },
        _ => rhf.density_matrix.as_slice(),
    };

    let padding = 5.0_f64;
    let mut min_xyz = [f64::INFINITY; 3];
    let mut max_xyz = [f64::NEG_INFINITY; 3];
    for atom in &molecule.atoms {
        for k in 0..3 {
            min_xyz[k] = min_xyz[k].min(atom.position_bohr.0[k] - padding);
            max_xyz[k] = max_xyz[k].max(atom.position_bohr.0[k] + padding);
        }
    }

    let step = quality.spacing_bohr();
    let nx = (((max_xyz[0] - min_xyz[0]) / step).ceil() as usize).max(8) + 1;
    let ny = (((max_xyz[1] - min_xyz[1]) / step).ceil() as usize).max(8) + 1;
    let nz = (((max_xyz[2] - min_xyz[2]) / step).ceil() as usize).max(8) + 1;

    let values: Vec<f64> = if matches!(kind, CubeKind::PotentialScf) {
        let mut pts = Vec::with_capacity(nx * ny * nz);
        for ix in 0..nx {
            let x = min_xyz[0] + (ix as f64) * step;
            for iy in 0..ny {
                let y = min_xyz[1] + (iy as f64) * step;
                for iz in 0..nz {
                    let z = min_xyz[2] + (iz as f64) * step;
                    pts.push([x, y, z]);
                }
            }
        }
        evaluate_esp_at_points(molecule, basis, density_ptr, &pts)?
    } else {
        let n_basis = basis.n_basis();
        let n_ind = rhf.n_independent;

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

        let cols: Vec<Vec<f64>> = (0..nx)
            .flat_map(|ix| (0..ny).map(move |iy| (ix, iy)))
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|(ix, iy)| {
                let x = min_xyz[0] + (ix as f64) * step;
                let y = min_xyz[1] + (iy as f64) * step;
                let mut ao_vals = vec![0.0; n_basis];
                let mut z_vals = Vec::with_capacity(nz);
                for iz in 0..nz {
                    let z = min_xyz[2] + (iz as f64) * step;
                    eval_all_aos([x, y, z], basis, &sph_mats, &mut ao_vals);
                    let val = match kind {
                        CubeKind::Density | CubeKind::SpinDensity => {
                            if density_ptr.is_empty() {
                                0.0
                            } else {
                                let mut rho = 0.0;
                                for u in 0..n_basis {
                                    let au = ao_vals[u];
                                    if au.abs() < 1.0e-12 {
                                        continue;
                                    }
                                    for v in 0..n_basis {
                                        rho += density_ptr[u * n_basis + v] * au * ao_vals[v];
                                    }
                                }
                                rho
                            }
                        }
                        CubeKind::MolecularOrbital(mo) => {
                            let mut psi = 0.0;
                            for u in 0..n_basis {
                                psi += ao_vals[u] * rhf.mo_coefficients[u * n_ind + mo];
                            }
                            psi
                        }
                        CubeKind::PotentialScf => 0.0,
                    };
                    z_vals.push(val);
                }
                z_vals
            })
            .collect();
        cols.into_iter().flatten().collect()
    };

    let (comment2, mo_ids) = match kind {
        CubeKind::Density => ("Total SCF Electron Density".to_string(), Vec::new()),
        CubeKind::SpinDensity => (
            "Spin SCF Electron Density (Alpha - Beta)".to_string(),
            Vec::new(),
        ),
        CubeKind::PotentialScf => (
            "Total SCF Electrostatic Potential (Hartree/e)".to_string(),
            Vec::new(),
        ),
        CubeKind::MolecularOrbital(mo) => (format!("Molecular Orbital {}", mo + 1), vec![mo + 1]),
    };
    let atoms = molecule
        .atoms
        .iter()
        .map(|a| {
            (
                i32::from(a.element.atomic_number),
                a.nuclear_charge,
                a.position_bohr.0,
            )
        })
        .collect();

    Ok(CubeData {
        comment1: "OpenQC Volumetric Cube File".to_string(),
        comment2,
        origin_bohr: min_xyz,
        voxel_axes_bohr: [[step, 0.0, 0.0], [0.0, step, 0.0], [0.0, 0.0, step]],
        dims: [nx, ny, nz],
        atoms,
        mo_ids,
        values,
    })
}

fn eval_all_aos(
    r: [f64; 3],
    basis: &BasisSet,
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    out: &mut [f64],
) {
    for (s_idx, shell) in basis.shells.iter().enumerate() {
        let off = basis.shell_ao_offsets[s_idx];
        eval_shell(
            r,
            shell,
            sph_mats[s_idx].as_ref(),
            &mut out[off..off + shell.n_functions()],
        );
    }
}

fn eval_shell(
    r: [f64; 3],
    shell: &ContractedShell,
    sph: Option<&(usize, usize, Vec<f64>)>,
    out: &mut [f64],
) {
    let dx = r[0] - shell.center_bohr.0[0];
    let dy = r[1] - shell.center_bohr.0[1];
    let dz = r[2] - shell.center_bohr.0[2];
    let r2 = dx * dx + dy * dy + dz * dz;

    let tuples = cartesian_tuples(shell.angular_momentum.0);
    let n_cart = tuples.len();
    let mut cart_vals = vec![0.0; n_cart];

    for prim in &shell.primitives {
        let radial = prim.coefficient * (-prim.exponent * r2).exp();
        if radial.abs() < 1.0e-18 {
            continue;
        }
        for (ic, &[lx, ly, lz]) in tuples.iter().enumerate() {
            let norm = cartesian_normalization(prim.exponent, lx, ly, lz);
            let poly = dx.powi(i32::from(lx)) * dy.powi(i32::from(ly)) * dz.powi(i32::from(lz));
            cart_vals[ic] += radial * norm * poly;
        }
    }

    if let Some((n_sph, _, mat)) = sph {
        for i in 0..*n_sph {
            let mut acc = 0.0;
            for j in 0..n_cart {
                acc += mat[i * n_cart + j] * cart_vals[j];
            }
            out[i] = acc;
        }
    } else {
        out.copy_from_slice(&cart_vals);
    }
}

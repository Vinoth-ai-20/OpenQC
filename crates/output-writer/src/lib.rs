//! Output writers for OpenQC: `.log` scientific report, `.fchk` formatted checkpoint,
//! `.cub` volumetric density/MO/ESP grids, `CubMan` operations, and native `.ochk` checkpoint persistence.

pub mod charges;
pub mod cube;
pub mod cubman;
pub mod fchk;
pub mod log_writer;
pub mod molden;

use std::fs;
use std::path::Path;

use basis_sets::BasisSet;
use dft_core::DftResult;
use geometry_optimizer::OptStepRecord;
use molecule_model::Molecule;
use quantum_types::{EngineError, Result, SpinKind};
use scf_core::{RhfResult, RohfResult, UhfResult};
use serde::{Deserialize, Serialize};
use vibrations::FrequencyResult;

pub use charges::{EspChargeResult, EspGridKind, compute_esp_charges};
pub use cube::{
    CubeGridQuality, CubeKind, evaluate_and_write_cube, evaluate_and_write_cube_with_spin,
    evaluate_cube_data_with_spin,
};
pub use cubman::{CubManOp, CubeData, CubeStats, cubman_operate};
pub use fchk::{
    FchkSummary, append_fchk_freq_section, append_fchk_gradient_section, format_fchk,
    format_fchk_dft, format_fchk_rohf, format_fchk_uhf, inspect_fchk, set_fchk_job_type,
};
pub use log_writer::{
    append_anharmonic_section, append_casscf_section, append_ccsd_section, append_cis_section,
    append_esp_charges_section, append_freq_section, append_gradient_section, append_irc_section,
    append_mp2_section, append_nbo_section, append_nmr_section, append_opt_section,
    append_raman_section, append_scan_section, append_smd_section, append_ts_section, format_log,
    format_log_dft, format_log_rohf, format_log_uhf, rewrite_orientations,
};
pub use molden::{format_molden, write_molden_file};

/// Native OpenQC lossless checkpoint (`.ochk`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NativeCheckpoint {
    pub schema_version: u32,
    pub engine_version: String,
    pub title: String,
    pub route_line: String,
    pub basis_name: String,
    pub molecule: Molecule,
    pub basis: BasisSet,
    pub rhf: RhfResult,
    /// Optional open-shell spin density matrix $P_\alpha - P_\beta$ (`N_basis x N_basis`).
    #[serde(default)]
    pub spin_density_matrix: Option<Vec<f64>>,
    /// Optional saved geometry optimization trajectory (`Opt` / `OptFreq`).
    #[serde(default)]
    pub opt_steps: Vec<OptStepRecord>,
    /// Optional saved Hessian and frequency results (`Freq` / `OptFreq`) for `FreqChk` & 3D modes.
    #[serde(default)]
    pub frequency_result: Option<FrequencyResult>,
}

impl NativeCheckpoint {
    pub const CURRENT_SCHEMA: u32 = 1;

    #[must_use]
    pub fn new(
        title: impl Into<String>,
        route_line: impl Into<String>,
        basis_name: impl Into<String>,
        molecule: Molecule,
        basis: BasisSet,
        rhf: RhfResult,
    ) -> Self {
        Self {
            schema_version: Self::CURRENT_SCHEMA,
            engine_version: env!("CARGO_PKG_VERSION").to_string(),
            title: title.into(),
            route_line: route_line.into(),
            basis_name: basis_name.into(),
            molecule,
            basis,
            rhf,
            spin_density_matrix: None,
            opt_steps: Vec::new(),
            frequency_result: None,
        }
    }

    /// Construct a checkpoint from a UHF calculation (storing total density and spin density).
    #[must_use]
    pub fn from_uhf(
        title: impl Into<String>,
        route_line: impl Into<String>,
        basis_name: impl Into<String>,
        molecule: Molecule,
        basis: BasisSet,
        uhf: &UhfResult,
    ) -> Self {
        let total_density: Vec<f64> = uhf
            .alpha_density_matrix
            .iter()
            .zip(uhf.beta_density_matrix.iter())
            .map(|(a, b)| a + b)
            .collect();
        let spin_density: Vec<f64> = uhf
            .alpha_density_matrix
            .iter()
            .zip(uhf.beta_density_matrix.iter())
            .map(|(a, b)| a - b)
            .collect();
        let rhf = RhfResult {
            spin_kind: uhf.spin_kind,
            n_electrons: uhf.n_electrons,
            n_occ: uhf.n_alpha,
            n_basis: uhf.n_basis,
            n_independent: uhf.n_independent,
            nuclear_repulsion_ha: uhf.nuclear_repulsion_ha,
            electronic_energy_ha: uhf.electronic_energy_ha,
            total_energy_ha: uhf.total_energy_ha,
            kinetic_energy_ha: uhf.kinetic_energy_ha,
            virial_ratio: 0.0,
            converged: uhf.converged,
            cycles: uhf.cycles.clone(),
            orbital_energies_ha: uhf.alpha_orbital_energies_ha.clone(),
            mo_coefficients: uhf.alpha_mo_coefficients.clone(),
            density_matrix: total_density,
            mulliken_charges: uhf.mulliken_charges.clone(),
            dipole_au: uhf.dipole_au,
            dipole_debye: uhf.dipole_debye,
        };
        let mut chk = Self::new(title, route_line, basis_name, molecule, basis, rhf);
        chk.spin_density_matrix = Some(spin_density);
        chk
    }

    /// Construct a checkpoint from an ROHF calculation.
    #[must_use]
    pub fn from_rohf(
        title: impl Into<String>,
        route_line: impl Into<String>,
        basis_name: impl Into<String>,
        molecule: Molecule,
        basis: BasisSet,
        rohf: &RohfResult,
    ) -> Self {
        let total_density: Vec<f64> = rohf
            .alpha_density_matrix
            .iter()
            .zip(rohf.beta_density_matrix.iter())
            .map(|(a, b)| a + b)
            .collect();
        let spin_density: Vec<f64> = rohf
            .alpha_density_matrix
            .iter()
            .zip(rohf.beta_density_matrix.iter())
            .map(|(a, b)| a - b)
            .collect();
        let rhf = RhfResult {
            spin_kind: rohf.spin_kind,
            n_electrons: rohf.n_electrons,
            n_occ: rohf.n_alpha,
            n_basis: rohf.n_basis,
            n_independent: rohf.n_independent,
            nuclear_repulsion_ha: rohf.nuclear_repulsion_ha,
            electronic_energy_ha: rohf.electronic_energy_ha,
            total_energy_ha: rohf.total_energy_ha,
            kinetic_energy_ha: rohf.kinetic_energy_ha,
            virial_ratio: 0.0,
            converged: rohf.converged,
            cycles: rohf.cycles.clone(),
            orbital_energies_ha: rohf.orbital_energies_ha.clone(),
            mo_coefficients: rohf.mo_coefficients.clone(),
            density_matrix: total_density,
            mulliken_charges: rohf.mulliken_charges.clone(),
            dipole_au: rohf.dipole_au,
            dipole_debye: rohf.dipole_debye,
        };
        let mut chk = Self::new(title, route_line, basis_name, molecule, basis, rhf);
        chk.spin_density_matrix = Some(spin_density);
        chk
    }

    /// Construct a checkpoint from a DFT (`RKS` or `UKS`) calculation.
    #[must_use]
    pub fn from_dft(
        title: impl Into<String>,
        route_line: impl Into<String>,
        basis_name: impl Into<String>,
        molecule: Molecule,
        basis: BasisSet,
        dft: &DftResult,
    ) -> Self {
        let (total_density, spin_density) = match &dft.beta_density_matrix {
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
        let rhf = RhfResult {
            spin_kind: dft.spin_kind,
            n_electrons: dft.n_electrons,
            n_occ: dft.n_alpha,
            n_basis: dft.n_basis,
            n_independent: dft.n_independent,
            nuclear_repulsion_ha: dft.nuclear_repulsion_ha,
            electronic_energy_ha: dft.total_energy_ha - dft.nuclear_repulsion_ha,
            total_energy_ha: dft.total_energy_ha,
            kinetic_energy_ha: 0.0,
            virial_ratio: 0.0,
            converged: dft.converged,
            cycles: dft.cycles.clone(),
            orbital_energies_ha: dft.alpha_orbital_energies_ha.clone(),
            mo_coefficients: dft.alpha_mo_coefficients.clone(),
            density_matrix: total_density,
            mulliken_charges: dft.mulliken_charges.clone(),
            dipole_au: dft.dipole_au,
            dipole_debye: dft.dipole_debye,
        };
        let _keep_import = SpinKind::Restricted;
        let mut chk = Self::new(title, route_line, basis_name, molecule, basis, rhf);
        chk.spin_density_matrix = spin_density;
        chk
    }

    pub fn save_to_file(&self, path: &Path) -> Result<()> {
        let json = serde_json::to_string_pretty(self)
            .map_err(|e| EngineError::Io(format!("failed to serialize checkpoint: {e}")))?;
        fs::write(path, json).map_err(|e| {
            EngineError::Io(format!(
                "failed to write checkpoint {}: {e}",
                path.display()
            ))
        })
    }

    pub fn load_from_file(path: &Path) -> Result<Self> {
        let raw = fs::read_to_string(path).map_err(|e| {
            EngineError::Io(format!("failed to read checkpoint {}: {e}", path.display()))
        })?;
        serde_json::from_str(&raw).map_err(|e| {
            EngineError::Io(format!("invalid .ochk checkpoint {}: {e}", path.display()))
        })
    }
}

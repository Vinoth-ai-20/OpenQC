//! Core physical constants, periodic table metadata, units, and typed error definitions.

pub mod constants;
pub mod element;
pub mod error;
pub mod units;

pub use constants::{ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, HARTREE_TO_EV, HARTREE_TO_KCAL_MOL};
pub use element::{Element, elements};
pub use error::{EngineError, Result};
pub use units::{Bohr3, Charge, SpinKind, SpinMultiplicity};

/// External density-dependent electrostatic potential hook (e.g., continuum PCM solvation).
pub trait ExternalPotential: Send + Sync {
    /// Given the current total density matrix in row-major order (`n_basis * n_basis`),
    /// returns `(interaction_energy_ha, potential_matrix_row_major)`.
    fn evaluate(&self, total_density_row_major: &[f64], n_basis: usize) -> Result<(f64, Vec<f64>)>;
}

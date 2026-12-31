//! Core physical constants, periodic table metadata, units, and typed error definitions.

pub mod constants;
pub mod element;
pub mod error;
pub mod heartbeat;
pub mod stage_timers;
pub mod units;

pub use constants::{ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, HARTREE_TO_EV, HARTREE_TO_KCAL_MOL};
pub use element::{Element, elements};
pub use error::{EngineError, Result};
pub use units::{Bohr3, Charge, SpinKind, SpinMultiplicity};

use std::sync::atomic::{AtomicBool, Ordering};

static GLOBAL_CANCEL: AtomicBool = AtomicBool::new(false);

/// Signal cooperative cancellation across all active hot loops in this process.
pub fn request_global_cancel() {
    GLOBAL_CANCEL.store(true, Ordering::SeqCst);
}

/// Clear the process-wide cancellation flag when starting a new job.
pub fn clear_global_cancel() {
    GLOBAL_CANCEL.store(false, Ordering::SeqCst);
}

/// Returns `true` if a process-wide cancellation signal has been received.
pub fn is_global_cancelled() -> bool {
    GLOBAL_CANCEL.load(Ordering::Relaxed)
}

/// Returns `Err(EngineError::Cancelled)` if either `cancel` or the process-wide signal is set.
pub fn check_cancelled(cancel: Option<&AtomicBool>) -> Result<()> {
    if is_global_cancelled() || cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
        return Err(EngineError::Cancelled);
    }
    Ok(())
}

/// External density-dependent electrostatic potential hook (e.g., continuum PCM solvation).
pub trait ExternalPotential: Send + Sync {
    /// Given the current total density matrix in row-major order (`n_basis * n_basis`),
    /// returns `(interaction_energy_ha, potential_matrix_row_major)`.
    fn evaluate(&self, total_density_row_major: &[f64], n_basis: usize) -> Result<(f64, Vec<f64>)>;
}

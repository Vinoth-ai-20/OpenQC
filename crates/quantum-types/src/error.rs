//! Typed error definitions for OpenQC.

use thiserror::Error;

/// Convenience result alias using [`EngineError`].
pub type Result<T> = std::result::Result<T, EngineError>;

/// Top-level typed errors across parsing, geometry, basis sets, linear algebra, and integrals.
#[derive(Debug, Error)]
pub enum EngineError {
    #[error("unknown element symbol or atomic number: {0}")]
    UnknownElement(String),

    #[error("invalid molecular geometry: {0}")]
    InvalidGeometry(String),

    #[error(
        "spin multiplicity {multiplicity} is incompatible with {electrons} electrons \
         (parity mismatch: electrons mod 2 != (multiplicity - 1) mod 2)"
    )]
    SpinParityMismatch { electrons: i32, multiplicity: u16 },

    #[error("invalid basis set '{basis}': {reason}")]
    InvalidBasisSet { basis: String, reason: String },

    #[error(
        "basis set '{basis}' does not contain parameters for element '{element}' (Z={atomic_number})"
    )]
    MissingElementBasis {
        basis: String,
        element: String,
        atomic_number: u8,
    },

    #[error("linear algebra error: {0}")]
    LinearAlgebra(String),

    #[error("numerical error: {0}")]
    Numerical(String),

    #[error("unsupported feature: {0}")]
    UnsupportedFeature(String),

    #[error("calculation cancelled by user")]
    Cancelled,

    #[error("I/O or serialization error: {0}")]
    Io(String),
}

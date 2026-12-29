//! Basis set abstractions, Gaussian primitive/shell normalization, BSE JSON loading,
//! and basis-set validation.

pub mod bse;
pub mod builtin;
pub mod gen_basis;
pub mod shell;

pub use bse::parse_bse_json;
pub use builtin::{
    builtin_aux_basis_role, builtin_basis_summary, default_aux_basis_for, load_builtin_aux_basis,
    load_builtin_basis, supported_builtin_aux_bases, supported_builtin_bases,
};
pub use gen_basis::parse_gen_basis_and_ecp;
pub use shell::{
    AngularMomentum, AtomicEcp, BasisConvention, BasisFunction, BasisSet, ContractedShell,
    EcpChannel, EcpGaussianTerm, PrimitiveGaussian, cartesian_normalization, cartesian_tuples,
    radial_self_overlap,
};

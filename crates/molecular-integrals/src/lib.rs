//! Pure-Rust analytical one- and two-electron molecular integral engine.

pub mod boys;
pub mod df;
pub mod ecp;
pub mod giao;
pub mod gradients;
pub mod hermite;
pub mod nmr;
pub mod one_electron;
pub mod spherical;
pub mod two_electron;

pub use boys::boys_array;
pub use df::{
    DEFAULT_DF_METRIC_CUTOFF, DEFAULT_DF_SCHWARZ_TOL, DfIntegrals, compute_df_2c_metric,
    metric_inv_sqrt, packed_pair_index,
};
pub use ecp::{compute_ecp_integrals, ecp_gradient_contraction};
pub use giao::{
    GiaoOneElectronDerivs, compute_giao_dia_integrals, compute_giao_fock_deriv_exchange,
    compute_giao_one_electron_derivs,
};
pub use gradients::{
    nuclear_repulsion_gradient, one_electron_gradient_contraction,
    two_electron_gradient_contraction, two_electron_gradient_contraction_rsh,
    two_electron_gradient_contraction_with_2pdm,
};
pub use nmr::{NmrIntegrals, compute_nmr_integrals};
pub use one_electron::{
    OneElectronIntegrals, compute_gaussian_charge_potentials, compute_one_electron_integrals,
    evaluate_esp_at_points,
};
pub use spherical::cartesian_to_spherical_matrix;
pub use two_electron::{
    EriCacheMode, InCoreEriCache, SchwarzMatrix, SemiDirectEriCache, SemiDirectFilter,
    build_jk_direct, build_jk_direct_screened, build_jk_direct_screened_filtered,
    build_k_antisym_direct_batch, build_k_lr_direct, compute_eri_tensor, compute_eri_tensor_omega,
    probe_avx2_eri_kernel, shell_quartet_eri, shell_quartet_eri_omega, try_build_eri_cache,
    try_build_eri_cache_mode,
};

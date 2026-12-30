//! Kohn-Sham Density Functional Theory (`RKS` and `UKS`), molecular quadrature grids,
//! and analytical LDA/GGA/hybrid XC functionals.

pub mod d3bj;
mod dynlib;
pub mod fxc;
pub mod grad;
pub mod grid;
pub mod ks;
pub mod libxc;
pub mod nmr_giao;
pub mod wb97xd_disp;
pub mod xc;
pub mod xc_meta;

pub use d3bj::{D3BjParams, D3BjResult, compute_d3bj};
pub use fxc::{GridFxcData, build_fxc_grid_data, build_singlet_fxc_matrix};
pub use grad::xc_gradient_contraction;
pub use grid::{GridLevel, GridPoint, MolecularGrid, lebedev_sphere};
pub use ks::{
    CustomXc, DftConfig, DftResult, DftScfArtifacts, DftXcGridExport, export_dft_xc_grid_samples,
    run_rks, run_rks_with_artifacts, run_rks_with_artifacts_and_df, run_rks_with_ext, run_uks,
    run_uks_with_artifacts, run_uks_with_ext,
};
pub use libxc::{
    LIBXC_ALIASES, LIBXC_PLATFORM_LIB_NAMES, LibxcFunctional, LibxcInfo, libxc_search_candidates,
    probe_libxc, resolve_libxc_terms,
};
pub use nmr_giao::{compute_rks_nmr_shielding_giao, compute_vxc_giao_b};
pub use wb97xd_disp::{
    GRIMME_D2_C6_JNM6, GRIMME_D2_R0_SCALED_ANG, J_NM6_MOL_TO_AU, WB97XD_A, WB97XD_S6,
    Wb97xdDispResult, compute_wb97xd_dispersion,
};
pub use xc::{
    XcFunctional, XcFunctionalSpec, XcPointOutput, evaluate_xc_point, evaluate_xc_point_meta,
};

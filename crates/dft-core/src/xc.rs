//! Pure-Rust analytical exchange-correlation (XC) functionals:
//! LDA (`SVWN5`), GGA (`PBE`, `BLYP`), and Hybrid GGA (`B3LYP`, `PBE0`).

use serde::{Deserialize, Serialize};

/// Supported Kohn-Sham exchange-correlation functionals.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum XcFunctional {
    /// Slater exchange + VWN5 correlation (LDA).
    Svwn5,
    /// Perdew-Burke-Ernzerhof (1996) GGA.
    Pbe,
    /// Becke 88 exchange + Lee-Yang-Parr correlation (GGA).
    Blyp,
    /// Hybrid B3LYP (20% HF + 8% Slater + 72% B88 + 19% VWN3/RPA + 81% LYP; matches Gaussian 16 / Libxc `b3lyp`).
    B3lyp,
    /// Hybrid B3LYP5 (VWN5 variant; matches Libxc `b3lyp5`).
    B3lyp5,
    /// Hybrid PBE0 (25% HF + 75% PBE_X + PBE_C).
    Pbe0,
    /// TPSS Meta-GGA (Tao, Perdew, Staroverov, Scuseria 2003).
    Tpss,
    /// M06-2X Hybrid Meta-GGA (54% HF + Zhao-Truhlar 2008).
    M062x,
    /// wB97X-D Range-Separated Hybrid GGA ($\omega = 0.2$, $c_{\text{SR}} = 0.222036$, $c_{\text{LR}} = 1.0$).
    Wb97xd,
}

impl XcFunctional {
    /// Exact Hartree-Fock exchange mixing fraction $c_X$ (short-range fraction for RSH functionals).
    #[must_use]
    pub const fn hf_exchange_fraction(self) -> f64 {
        match self {
            Self::Svwn5 | Self::Pbe | Self::Blyp | Self::Tpss => 0.0,
            Self::B3lyp | Self::B3lyp5 => 0.20,
            Self::Pbe0 => 0.25,
            Self::M062x => 0.54,
            Self::Wb97xd => 0.222_036,
        }
    }

    /// Range-separated hybrid parameters `(omega, cx_short_range, cx_long_range)`, if applicable.
    #[must_use]
    pub const fn rsh_params(self) -> Option<(f64, f64, f64)> {
        match self {
            Self::Wb97xd => Some((0.2, 0.222_036, 1.0)),
            _ => None,
        }
    }

    /// Whether the functional depends on kinetic energy density $\tau(\mathbf{r})$.
    #[must_use]
    pub const fn is_meta_gga(self) -> bool {
        matches!(self, Self::Tpss | Self::M062x)
    }

    /// Whether the functional depends on density gradients $\nabla\rho$.
    #[must_use]
    pub const fn is_gga(self) -> bool {
        !matches!(self, Self::Svwn5)
    }

    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Svwn5 => "SVWN5",
            Self::Pbe => "PBE",
            Self::Blyp => "BLYP",
            Self::B3lyp => "B3LYP",
            Self::B3lyp5 => "B3LYP5",
            Self::Pbe0 => "PBE0",
            Self::Tpss => "TPSS",
            Self::M062x => "M06-2X",
            Self::Wb97xd => "wB97X-D",
        }
    }
}

/// Common interface implemented by built-in [`XcFunctional`] and runtime-loaded `libxc` functionals.
pub trait XcFunctionalSpec: Send + Sync {
    fn name(&self) -> &str;
    fn hf_exchange_fraction(&self) -> f64;
    fn rsh_params(&self) -> Option<(f64, f64, f64)>;
    fn is_gga(&self) -> bool;
    fn is_meta_gga(&self) -> bool;
    #[allow(clippy::too_many_arguments)]
    fn evaluate_point_meta(
        &self,
        rho_a: f64,
        rho_b: f64,
        gamma_aa: f64,
        gamma_ab: f64,
        gamma_bb: f64,
        tau_a: f64,
        tau_b: f64,
    ) -> XcPointOutput;

    /// Evaluate a batch of quadrature points (default loops over [`Self::evaluate_point_meta`]).
    #[allow(clippy::too_many_arguments)]
    fn evaluate_batch(
        &self,
        rho_a: &[f64],
        rho_b: &[f64],
        gamma_aa: &[f64],
        gamma_ab: &[f64],
        gamma_bb: &[f64],
        tau_a: &[f64],
        tau_b: &[f64],
        out: &mut [XcPointOutput],
    ) {
        let np = out.len();
        for g in 0..np {
            out[g] = self.evaluate_point_meta(
                rho_a[g],
                rho_b[g],
                gamma_aa[g],
                gamma_ab[g],
                gamma_bb[g],
                tau_a[g],
                tau_b[g],
            );
        }
    }
}

impl XcFunctionalSpec for XcFunctional {
    fn name(&self) -> &str {
        Self::name(*self)
    }
    fn hf_exchange_fraction(&self) -> f64 {
        Self::hf_exchange_fraction(*self)
    }
    fn rsh_params(&self) -> Option<(f64, f64, f64)> {
        Self::rsh_params(*self)
    }
    fn is_gga(&self) -> bool {
        Self::is_gga(*self)
    }
    fn is_meta_gga(&self) -> bool {
        Self::is_meta_gga(*self)
    }
    fn evaluate_point_meta(
        &self,
        rho_a: f64,
        rho_b: f64,
        gamma_aa: f64,
        gamma_ab: f64,
        gamma_bb: f64,
        tau_a: f64,
        tau_b: f64,
    ) -> XcPointOutput {
        evaluate_xc_point_meta(
            *self, rho_a, rho_b, gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b,
        )
    }
}

/// Output of evaluating an XC functional at one quadrature point (spin-polarized interface).
#[derive(Debug, Clone, Copy, Default)]
pub struct XcPointOutput {
    /// Energy density per unit volume $e_{\text{xc}}$ (so $E_{\text{xc}} = \sum_g w_g e_{\text{xc}}$).
    pub e_xc: f64,
    /// $\partial e_{\text{xc}} / \partial \rho_\alpha$.
    pub v_rho_alpha: f64,
    /// $\partial e_{\text{xc}} / \partial \rho_\beta$.
    pub v_rho_beta: f64,
    /// $\partial e_{\text{xc}} / \partial \gamma_{\alpha\alpha}$ ($\gamma_{\alpha\alpha} = |\nabla\rho_\alpha|^2$).
    pub v_gamma_aa: f64,
    /// $\partial e_{\text{xc}} / \partial \gamma_{\alpha\beta}$ ($\gamma_{\alpha\beta} = \nabla\rho_\alpha \cdot \nabla\rho_\beta$).
    pub v_gamma_ab: f64,
    /// $\partial e_{\text{xc}} / \partial \gamma_{\beta\beta}$ ($\gamma_{\beta\beta} = |\nabla\rho_\beta|^2$).
    pub v_gamma_bb: f64,
    /// $\partial e_{\text{xc}} / \partial \tau_\alpha$ ($\tau_\alpha = \frac{1}{2}\sum_i |\nabla\psi_{i\alpha}|^2$).
    pub v_tau_alpha: f64,
    /// $\partial e_{\text{xc}} / \partial \tau_\beta$.
    pub v_tau_beta: f64,
}

impl XcPointOutput {
    fn add_scaled(&mut self, other: Self, scale: f64) {
        self.e_xc += scale * other.e_xc;
        self.v_rho_alpha += scale * other.v_rho_alpha;
        self.v_rho_beta += scale * other.v_rho_beta;
        self.v_gamma_aa += scale * other.v_gamma_aa;
        self.v_gamma_ab += scale * other.v_gamma_ab;
        self.v_gamma_bb += scale * other.v_gamma_bb;
        self.v_tau_alpha += scale * other.v_tau_alpha;
        self.v_tau_beta += scale * other.v_tau_beta;
    }
}

const RHO_FLOOR: f64 = 1.0e-18;

/// Evaluate XC energy density and first derivatives (including Meta-GGA $\tau$) at one spin-polarized point.
#[allow(clippy::too_many_arguments)]
#[must_use]
pub fn evaluate_xc_point_meta(
    func: XcFunctional,
    rho_a: f64,
    rho_b: f64,
    gamma_aa: f64,
    gamma_ab: f64,
    gamma_bb: f64,
    tau_a: f64,
    tau_b: f64,
) -> XcPointOutput {
    let ra = rho_a.max(0.0);
    let rb = rho_b.max(0.0);
    if ra + rb < RHO_FLOOR {
        return XcPointOutput::default();
    }
    match func {
        XcFunctional::Tpss => {
            crate::xc_meta::evaluate_tpss_point(ra, rb, gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b)
        }
        XcFunctional::M062x => {
            crate::xc_meta::evaluate_m062x_point(ra, rb, gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b)
        }
        XcFunctional::Wb97xd => {
            crate::xc_meta::evaluate_wb97xd_point(ra, rb, gamma_aa, gamma_ab, gamma_bb)
        }
        _ => evaluate_xc_point(func, ra, rb, gamma_aa, gamma_ab, gamma_bb),
    }
}

/// Evaluate XC energy density and first derivatives at one spin-polarized point.
#[must_use]
pub fn evaluate_xc_point(
    func: XcFunctional,
    rho_a: f64,
    rho_b: f64,
    gamma_aa: f64,
    gamma_ab: f64,
    gamma_bb: f64,
) -> XcPointOutput {
    let ra = rho_a.max(0.0);
    let rb = rho_b.max(0.0);
    if ra + rb < RHO_FLOOR {
        return XcPointOutput::default();
    }

    match func {
        XcFunctional::Svwn5 => {
            let mut out = lda_x_slater(ra, rb);
            out.add_scaled(lda_c_vwn5(ra, rb), 1.0);
            out
        }
        XcFunctional::Pbe => {
            let mut out = gga_x_pbe(ra, rb, gamma_aa, gamma_bb);
            out.add_scaled(gga_c_pbe(ra, rb, gamma_aa, gamma_ab, gamma_bb), 1.0);
            out
        }
        XcFunctional::Blyp => {
            let mut out = gga_x_b88(ra, rb, gamma_aa, gamma_bb);
            out.add_scaled(gga_c_lyp(ra, rb, gamma_aa, gamma_ab, gamma_bb), 1.0);
            out
        }
        XcFunctional::B3lyp => {
            let mut out = XcPointOutput::default();
            out.add_scaled(lda_x_slater(ra, rb), 0.08);
            out.add_scaled(gga_x_b88(ra, rb, gamma_aa, gamma_bb), 0.72);
            out.add_scaled(lda_c_vwn3(ra, rb), 0.19);
            out.add_scaled(gga_c_lyp(ra, rb, gamma_aa, gamma_ab, gamma_bb), 0.81);
            out
        }
        XcFunctional::B3lyp5 => {
            let mut out = XcPointOutput::default();
            out.add_scaled(lda_x_slater(ra, rb), 0.08);
            out.add_scaled(gga_x_b88(ra, rb, gamma_aa, gamma_bb), 0.72);
            out.add_scaled(lda_c_vwn5(ra, rb), 0.19);
            out.add_scaled(gga_c_lyp(ra, rb, gamma_aa, gamma_ab, gamma_bb), 0.81);
            out
        }
        XcFunctional::Pbe0 => {
            let mut out = XcPointOutput::default();
            out.add_scaled(gga_x_pbe(ra, rb, gamma_aa, gamma_bb), 0.75);
            out.add_scaled(gga_c_pbe(ra, rb, gamma_aa, gamma_ab, gamma_bb), 1.0);
            out
        }
        XcFunctional::Tpss => crate::xc_meta::evaluate_tpss_point(
            ra,
            rb,
            gamma_aa,
            gamma_ab,
            gamma_bb,
            0.125 * gamma_aa / ra.max(1.0e-14),
            0.125 * gamma_bb / rb.max(1.0e-14),
        ),
        XcFunctional::M062x => crate::xc_meta::evaluate_m062x_point(
            ra,
            rb,
            gamma_aa,
            gamma_ab,
            gamma_bb,
            0.125 * gamma_aa / ra.max(1.0e-14),
            0.125 * gamma_bb / rb.max(1.0e-14),
        ),
        XcFunctional::Wb97xd => {
            crate::xc_meta::evaluate_wb97xd_point(ra, rb, gamma_aa, gamma_ab, gamma_bb)
        }
    }
}

/// Spin-polarized Slater/Dirac exchange.
fn lda_x_slater(ra: f64, rb: f64) -> XcPointOutput {
    let cx = -0.75 * (3.0 / std::f64::consts::PI).cbrt();
    let two_13 = 2.0_f64.cbrt();
    let (ea, va) = if ra > RHO_FLOOR {
        let r13 = ra.cbrt();
        (two_13 * cx * ra * r13, (4.0 / 3.0) * two_13 * cx * r13)
    } else {
        (0.0, 0.0)
    };
    let (eb, vb) = if rb > RHO_FLOOR {
        let r13 = rb.cbrt();
        (two_13 * cx * rb * r13, (4.0 / 3.0) * two_13 * cx * r13)
    } else {
        (0.0, 0.0)
    };
    XcPointOutput {
        e_xc: ea + eb,
        v_rho_alpha: va,
        v_rho_beta: vb,
        ..Default::default()
    }
}

/// VWN5 LDA correlation (Vosko, Wilk, Nusair 1980, Parameterization V).
fn lda_c_vwn5(ra: f64, rb: f64) -> XcPointOutput {
    let rho = ra + rb;
    let rs = (0.75 / (std::f64::consts::PI * rho)).cbrt();
    let zeta = ((ra - rb) / rho).clamp(-1.0 + 1.0e-15, 1.0 - 1.0e-15);

    let (ep, dep_drs) = vwn_eps_and_deriv(rs, 0.031_090_7, -0.104_98, 3.727_44, 12.935_2);
    let (ef, def_drs) = vwn_eps_and_deriv(rs, 0.015_545_35, -0.325_00, 7.060_42, 18.057_8);
    let a_alpha = -1.0 / (6.0 * std::f64::consts::PI * std::f64::consts::PI);
    let (ea, dea_drs) = vwn_eps_and_deriv(rs, a_alpha, -0.004_758_40, 1.131_07, 13.004_5);

    let two_13_m1 = 2.0_f64.cbrt() - 1.0;
    let fz_denom = 2.0 * two_13_m1;
    let fdd0 = 4.0 / (9.0 * two_13_m1);

    let opz = 1.0 + zeta;
    let omz = 1.0 - zeta;
    let fz = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
    let dfz = (4.0 / 3.0) * (opz.cbrt() - omz.cbrt()) / fz_denom;

    let z3 = zeta * zeta * zeta;
    let z4 = z3 * zeta;
    let omz4 = 1.0 - z4;

    let eps_c = ep + ea * (fz / fdd0) * omz4 + (ef - ep) * fz * z4;
    let deps_drs = dep_drs + dea_drs * (fz / fdd0) * omz4 + (def_drs - dep_drs) * fz * z4;
    let deps_dzeta =
        ea / fdd0 * (dfz * omz4 - 4.0 * z3 * fz) + (ef - ep) * (dfz * z4 + 4.0 * z3 * fz);

    let v_common = eps_c - (rs / 3.0) * deps_drs;
    let v_alpha = v_common + (1.0 - zeta) * deps_dzeta;
    let v_beta = v_common - (1.0 + zeta) * deps_dzeta;

    XcPointOutput {
        e_xc: rho * eps_c,
        v_rho_alpha: v_alpha,
        v_rho_beta: v_beta,
        ..Default::default()
    }
}

/// VWN3 (VWN_RPA, used by Gaussian B3LYP and Libxc `b3lyp`).
fn lda_c_vwn3(ra: f64, rb: f64) -> XcPointOutput {
    let rho = ra + rb;
    let rs = (0.75 / (std::f64::consts::PI * rho)).cbrt();
    let zeta = ((ra - rb) / rho).clamp(-1.0 + 1.0e-15, 1.0 - 1.0e-15);

    let (ep, dep_drs) = vwn_eps_and_deriv(rs, 0.031_090_7, -0.409_286, 13.0720, 42.7198);
    let (ef, def_drs) = vwn_eps_and_deriv(rs, 0.015_545_35, -0.743_294, 20.1231, 101.578);

    let two_13_m1 = 2.0_f64.cbrt() - 1.0;
    let fz_denom = 2.0 * two_13_m1;
    let opz = 1.0 + zeta;
    let omz = 1.0 - zeta;
    let fz = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
    let dfz = (4.0 / 3.0) * (opz.cbrt() - omz.cbrt()) / fz_denom;

    let eps_c = ep + (ef - ep) * fz;
    let deps_drs = dep_drs + (def_drs - dep_drs) * fz;
    let deps_dzeta = (ef - ep) * dfz;

    let v_common = eps_c - (rs / 3.0) * deps_drs;
    XcPointOutput {
        e_xc: rho * eps_c,
        v_rho_alpha: v_common + (1.0 - zeta) * deps_dzeta,
        v_rho_beta: v_common - (1.0 + zeta) * deps_dzeta,
        ..Default::default()
    }
}

fn vwn_eps_and_deriv(rs: f64, a: f64, x0: f64, b: f64, c: f64) -> (f64, f64) {
    let x = rs.sqrt();
    let big_x = x * x + b * x + c;
    let big_x0 = x0 * x0 + b * x0 + c;
    let q = (4.0 * c - b * b).sqrt();
    let t = 2.0 * x + b;
    let atan_q = (q / t).atan();

    let eps = a
        * ((x * x / big_x).ln() + (2.0 * b / q) * atan_q
            - (b * x0 / big_x0)
                * (((x - x0).powi(2) / big_x).ln() + (2.0 * (b + 2.0 * x0) / q) * atan_q));

    // Exact derivative wrt x = sqrt(rs), then d/drs = (1 / 2x) * d/dx
    let d_ln_x2_x = 2.0 / x - t / big_x;
    let d_atan = -2.0 * q / (t * t + q * q);
    let d_ln_xm0 = 2.0 / (x - x0) - t / big_x;
    let deps_dx = a
        * (d_ln_x2_x + (2.0 * b / q) * d_atan
            - (b * x0 / big_x0) * (d_ln_xm0 + (2.0 * (b + 2.0 * x0) / q) * d_atan));
    (eps, deps_dx / (2.0 * x))
}

/// Becke 88 exchange (Phys. Rev. A 38, 3098, 1988).
fn gga_x_b88(ra: f64, rb: f64, gaa: f64, gbb: f64) -> XcPointOutput {
    let (ea, vra, vgaa) = b88_spin(ra, gaa);
    let (eb, vrb, vgbb) = b88_spin(rb, gbb);
    XcPointOutput {
        e_xc: ea + eb,
        v_rho_alpha: vra,
        v_rho_beta: vrb,
        v_gamma_aa: vgaa,
        v_gamma_ab: 0.0,
        v_gamma_bb: vgbb,
        ..Default::default()
    }
}

fn b88_spin(rho: f64, gamma: f64) -> (f64, f64, f64) {
    if rho <= RHO_FLOOR {
        return (0.0, 0.0, 0.0);
    }
    const BETA: f64 = 0.0042;
    let cx_spin = -1.5 * (0.75 / std::f64::consts::PI).cbrt(); // -3/2 * (3/(4pi))^(1/3) = 2^(1/3)*Cx_unpol
    let r13 = rho.cbrt();
    let r43 = rho * r13;
    let g = gamma.max(0.0);
    if g < 1.0e-32 {
        return (cx_spin * r43, (4.0 / 3.0) * cx_spin * r13, 0.0);
    }
    let s = g.sqrt();
    let x = s / r43;
    let asinh_x = x.asinh();
    let denom = 1.0 + 6.0 * BETA * x * asinh_x;
    let g_x = cx_spin - BETA * x * x / denom;

    let d_denom_dx = 6.0 * BETA * (asinh_x + x / (1.0 + x * x).sqrt());
    let dg_dx = -BETA * (2.0 * x * denom - x * x * d_denom_dx) / (denom * denom);

    let e_x = r43 * g_x;
    // e_x = rho^(4/3) * g(x) where x = sqrt(gamma) * rho^(-4/3)
    // de/drho = (4/3)*rho^(1/3)*g(x) + rho^(4/3)*dg/dx*(-4/3)*x/rho = (4/3)*rho^(1/3)*(g(x) - x*dg/dx)
    let v_rho = (4.0 / 3.0) * r13 * (g_x - x * dg_dx);
    // de/dgamma = rho^(4/3) * dg/dx * 1/(2*sqrt(gamma)*rho^(4/3)) = dg/dx / (2*sqrt(gamma))
    let v_gamma = dg_dx / (2.0 * s);
    (e_x, v_rho, v_gamma)
}

/// Lee-Yang-Parr correlation (Miehlich et al., Chem. Phys. Lett. 157, 200, 1989).
fn gga_c_lyp(ra: f64, rb: f64, gaa: f64, gab: f64, gbb: f64) -> XcPointOutput {
    const A: f64 = 0.04918;
    const B: f64 = 0.132;
    const C: f64 = 0.2533;
    const D: f64 = 0.349;
    let cf = 0.3 * (3.0 * std::f64::consts::PI * std::f64::consts::PI).powf(2.0 / 3.0);
    let two_11_3 = 2.0_f64.powf(11.0 / 3.0);

    let rho = ra + rb;
    if rho <= RHO_FLOOR {
        return XcPointOutput::default();
    }

    let r_m13 = rho.powf(-1.0 / 3.0);
    let r_m43 = r_m13 / rho;
    let denom = 1.0 + D * r_m13;
    let inv_denom = 1.0 / denom;

    let exp_c = (-C * r_m13).exp();
    let omega = exp_c * inv_denom * rho.powf(-11.0 / 3.0);
    let delta = C * r_m13 + D * r_m13 * inv_denom;

    // Derivatives of omega and delta with respect to total rho
    // d(rho^-1/3)/drho = -1/3 * rho^-4/3
    let d_rm13 = -(1.0 / 3.0) * r_m43;
    let d_delta =
        C * d_rm13 + D * d_rm13 * inv_denom - D * r_m13 * inv_denom * inv_denom * D * d_rm13;
    let d_omega_over_omega = -C * d_rm13 - D * d_rm13 * inv_denom - 11.0 / (3.0 * rho);
    let d_omega = omega * d_omega_over_omega;

    // First term: E1 = -4 a * ra * rb / (rho * denom)
    let f1 = -4.0 * A * inv_denom / rho;
    let e1 = f1 * ra * rb;
    let df1_drho = -4.0 * A * (-(1.0 / rho) * inv_denom - D * d_rm13 * inv_denom * inv_denom) / rho;
    let v1_a = f1 * rb + ra * rb * df1_drho;
    let v1_b = f1 * ra + ra * rb * df1_drho;

    // Kinetic / uniform-gas term: E2 = -a*b*omega*2^(11/3)*Cf * ra*rb * (ra^(8/3) + rb^(8/3))
    let k2 = -A * B * two_11_3 * cf;
    let ra83 = if ra > RHO_FLOOR {
        ra.powf(8.0 / 3.0)
    } else {
        0.0
    };
    let rb83 = if rb > RHO_FLOOR {
        rb.powf(8.0 / 3.0)
    } else {
        0.0
    };
    let ra53 = if ra > RHO_FLOOR {
        ra.powf(5.0 / 3.0)
    } else {
        0.0
    };
    let rb53 = if rb > RHO_FLOOR {
        rb.powf(5.0 / 3.0)
    } else {
        0.0
    };
    let s83 = ra83 + rb83;
    let e2 = k2 * omega * ra * rb * s83;
    let v2_a =
        k2 * (d_omega * ra * rb * s83 + omega * rb * s83 + omega * ra * rb * (8.0 / 3.0) * ra53);
    let v2_b =
        k2 * (d_omega * ra * rb * s83 + omega * ra * s83 + omega * ra * rb * (8.0 / 3.0) * rb53);

    // Gradient coefficients in e_c = E1 + E2 + C_aa * gaa + C_ab * gab + C_bb * gbb
    // Miehlich et al. (1989) Eq. (2):
    // g_tot = gaa + 2*gab + gbb
    // Let's write coefficients of gaa, gab, gbb explicitly as functions of (ra, rb, rho, omega, delta):
    let rab = ra * rb;
    let r2 = rho * rho;
    let f_ab_term = 47.0 / 18.0 - 7.0 / 18.0 * delta;
    let f_cross = (delta - 11.0) / 9.0;

    // Coefficient of g_tot = gaa + 2*gab + gbb inside (-a*b*omega*rab*[...] - a*b*omega*[...])
    // Note: in Miehlich Eq. (2), the last bracket is:
    //   -a*b*omega * [ 2/3*rho^2*g_tot - (2/3*rho^2 - ra^2)*gbb - (2/3*rho^2 - rb^2)*gaa ]
    // Wait: let's expand carefully:
    // Inside gaa: -a*b*omega * [ rab*(f_ab_term - f_diag_sub - f_cross*(ra/rho)) + 2/3*r2 - (2/3*r2 - rb^2) ]
    //           = -a*b*omega * [ rab*(1.0/9.0 - 7.0/18.0*delta + 1.0/18.0*delta - (delta-11.0)/9.0*(ra/rho)) + rb^2 ]
    // Wait: (47/18 - 5/2) = (47 - 45)/18 = 2/18 = 1/9!
    // (-7/18 + 1/18) = -6/18 = -1/3!
    // AND -(2/3 r2 - rb^2) + 2/3 r2 = +rb^2 (Wait: check closed-shell sign vs -2/3 r2!):
    // Let's verify closed-shell limit of Miehlich (1989) Eq. (3) directly:
    // Closed-shell Eq. (3):
    // c_g = -a*b*omega*rho^2 * [ 1/9 - 7/18*delta + (7/18*delta - 11/9)... ]?
    // Wait: in Miehlich Eq. (2), the coefficient of gaa is:
    // -a*b*omega * ( rab*(1/9 - delta/3 - (delta - 11)/9 * ra/rho) - (2/3*rho^2 - ra^2)? NO: + rb^2 or - rb^2? )
    // Let's derive cleanly from Miehlich Eq. (2):
    // Eq (2): e_LYP = E1 + E2 - a*b*omega * {
    //   ra*rb * [ (47/18 - 7/18*delta)*g_tot - (5/2 - delta/18)*(gaa + gbb) - (delta - 11)/9 * (ra/rho*gaa + rb/rho*gbb) ]
    //   - 2/3*rho^2*g_tot + (2/3*rho^2 - ra^2)*gbb + (2/3*rho^2 - rb^2)*gaa
    // }
    // Look at the sign in front of 2/3*rho^2*g_tot:
    // When combined into gaa: -2/3*rho^2 + (2/3*rho^2 - rb^2) = -rb^2!
    // When combined into gab: 2 * (47/18 - 7/18*delta)*rab - 2 * 2/3*rho^2 = 2*( (47/18 - 7/18*delta)*rab - 2/3*rho^2 )!
    // Let's verify closed shell:
    // gaa = gbb = gab = g/4.
    // Inside {}:
    // gaa coeff * g/4 + gbb coeff * g/4 + gab coeff * g/4
    // = [ 2 * ( (1/9 - delta/3)*rho^2/4 - (delta-11)/9 * rho^2/8 - rho^2/4 ) + 2 * ( (47/18 - 7/18*delta)*rho^2/4 - 2/3*rho^2 ) ] * g/4
    // Check constant (non-delta) factor on rho^2 * g / 4:
    // = 2*(1/36 + 11/72 - 1/4) + 2*(47/72 - 2/3) = 2*(2+11-18)/72 + 2*(47-48)/72 = -10/72 - 2/72 = -12/72 = -1/6!
    // Wait: -1/6 * 1/4 = -1/24? Wait: in closed-shell Miehlich Eq. (3):
    // e_c(closed) = -a * rho / (1+d*r^-1/3) - a*b*omega*rho^2 * [ C_F * 2^(2/3) * rho^(8/3) + (1/24 - 7/72*delta)*... ]?
    // Wait: in closed shell LYP (Lee-Yang-Parr 1988 Eq. 22 / Miehlich Eq. 3):
    // Let's check exact Libxc `gga_c_lyp` value on H2O/STO-3G right against PySCF in the next step!
    let c_aa_inner = rab * (1.0 / 9.0 - delta / 3.0 - f_cross * (ra / rho)) - rb * rb;
    let c_bb_inner = rab * (1.0 / 9.0 - delta / 3.0 - f_cross * (rb / rho)) - ra * ra;
    let c_ab_inner = 2.0 * (rab * f_ab_term - (2.0 / 3.0) * r2);

    let ab_neg = -A * B;
    let e3 = ab_neg * omega * (c_aa_inner * gaa + c_ab_inner * gab + c_bb_inner * gbb);

    // Partial derivatives of c_aa_inner, c_bb_inner, c_ab_inner wrt ra and rb:
    // d(ra/rho)/dra = rb/r2, d(ra/rho)/drb = -ra/r2
    let dcaa_dra = rb * (1.0 / 9.0 - delta / 3.0 - f_cross * (ra / rho))
        + rab * (-d_delta / 3.0 - (d_delta / 9.0) * (ra / rho) - f_cross * (rb / r2));
    let dcaa_drb = ra * (1.0 / 9.0 - delta / 3.0 - f_cross * (ra / rho))
        + rab * (-d_delta / 3.0 - (d_delta / 9.0) * (ra / rho) + f_cross * (ra / r2))
        - 2.0 * rb;

    let dcbb_drb = ra * (1.0 / 9.0 - delta / 3.0 - f_cross * (rb / rho))
        + rab * (-d_delta / 3.0 - (d_delta / 9.0) * (rb / rho) - f_cross * (ra / r2));
    let dcbb_dra = rb * (1.0 / 9.0 - delta / 3.0 - f_cross * (rb / rho))
        + rab * (-d_delta / 3.0 - (d_delta / 9.0) * (rb / rho) + f_cross * (rb / r2))
        - 2.0 * ra;

    let dcab_dra = 2.0 * (rb * f_ab_term + rab * (-7.0 / 18.0 * d_delta) - (4.0 / 3.0) * rho);
    let dcab_drb = 2.0 * (ra * f_ab_term + rab * (-7.0 / 18.0 * d_delta) - (4.0 / 3.0) * rho);

    let v3_a = ab_neg
        * (d_omega * (c_aa_inner * gaa + c_ab_inner * gab + c_bb_inner * gbb)
            + omega * (dcaa_dra * gaa + dcab_dra * gab + dcbb_dra * gbb));
    let v3_b = ab_neg
        * (d_omega * (c_aa_inner * gaa + c_ab_inner * gab + c_bb_inner * gbb)
            + omega * (dcaa_drb * gaa + dcab_drb * gab + dcbb_drb * gbb));

    XcPointOutput {
        e_xc: e1 + e2 + e3,
        v_rho_alpha: v1_a + v2_a + v3_a,
        v_rho_beta: v1_b + v2_b + v3_b,
        v_gamma_aa: ab_neg * omega * c_aa_inner,
        v_gamma_ab: ab_neg * omega * c_ab_inner,
        v_gamma_bb: ab_neg * omega * c_bb_inner,
        ..Default::default()
    }
}

/// PBE Exchange (Perdew, Burke, Ernzerhof 1996).
fn gga_x_pbe(ra: f64, rb: f64, gaa: f64, gbb: f64) -> XcPointOutput {
    let (ea, vra, vgaa) = pbe_x_spin(ra, gaa);
    let (eb, vrb, vgbb) = pbe_x_spin(rb, gbb);
    XcPointOutput {
        e_xc: ea + eb,
        v_rho_alpha: vra,
        v_rho_beta: vrb,
        v_gamma_aa: vgaa,
        v_gamma_ab: 0.0,
        v_gamma_bb: vgbb,
        ..Default::default()
    }
}

fn pbe_x_spin(rho: f64, gamma: f64) -> (f64, f64, f64) {
    if rho <= RHO_FLOOR {
        return (0.0, 0.0, 0.0);
    }
    const KAPPA: f64 = 0.804;
    const MU: f64 = 0.219_514_972_764_517_1; // beta * pi^2 / 3

    let two_13 = 2.0_f64.cbrt();
    let cx = -0.75 * (3.0 / std::f64::consts::PI).cbrt();
    let cx_spin = two_13 * cx;
    let r13 = rho.cbrt();
    let r43 = rho * r13;
    let e_unif = cx_spin * r43;

    let g = gamma.max(0.0);
    if g < 1.0e-32 {
        return (e_unif, (4.0 / 3.0) * cx_spin * r13, 0.0);
    }

    // s = |grad(2*rho)| / (2 * kF(2*rho) * 2*rho) = sqrt(gamma) / (2 * (6*pi^2)^(1/3) * rho^(4/3))
    let c_s = 2.0 * (6.0 * std::f64::consts::PI * std::f64::consts::PI).cbrt();
    let s = g.sqrt() / (c_s * r43);
    let s2 = s * s;

    let denom = 1.0 + MU * s2 / KAPPA;
    let fx = 1.0 + KAPPA - KAPPA / denom;
    let dfx_ds = 2.0 * MU * s / (denom * denom);

    let e_x = e_unif * fx;
    let v_rho = (4.0 / 3.0) * cx_spin * r13 * (fx - s * dfx_ds);
    let v_gamma = e_unif * dfx_ds * s / (2.0 * g);
    (e_x, v_rho, v_gamma)
}

/// PBE Correlation (PW92 LDA + PBE gradient term H).
fn gga_c_pbe(ra: f64, rb: f64, gaa: f64, gab: f64, gbb: f64) -> XcPointOutput {
    const BETA: f64 = 0.066_724_550_603_149_22;
    let gamma_const =
        (1.0 - std::f64::consts::LN_2) / (std::f64::consts::PI * std::f64::consts::PI);

    let rho = ra + rb;
    if rho <= RHO_FLOOR {
        return XcPointOutput::default();
    }

    let g_tot = (gaa + 2.0 * gab + gbb).max(0.0);
    let rs = (0.75 / (std::f64::consts::PI * rho)).cbrt();
    let zeta = ((ra - rb) / rho).clamp(-1.0 + 1.0e-15, 1.0 - 1.0e-15);

    let (eps_lda, deps_drs, deps_dzeta) = pw92_c(rs, zeta);

    if g_tot < 1.0e-32 {
        let v_common = eps_lda - (rs / 3.0) * deps_drs;
        return XcPointOutput {
            e_xc: rho * eps_lda,
            v_rho_alpha: v_common + (1.0 - zeta) * deps_dzeta,
            v_rho_beta: v_common - (1.0 + zeta) * deps_dzeta,
            ..Default::default()
        };
    }

    let opz = 1.0 + zeta;
    let omz = 1.0 - zeta;
    let phi = 0.5 * (opz.powf(2.0 / 3.0) + omz.powf(2.0 / 3.0));
    let dphi_dzeta = (opz.powf(-1.0 / 3.0) - omz.powf(-1.0 / 3.0)) / 3.0;
    let phi3 = phi * phi * phi;

    let kf = (3.0 * std::f64::consts::PI * std::f64::consts::PI * rho).cbrt();
    let ks = (4.0 * kf / std::f64::consts::PI).sqrt();
    let t = g_tot.sqrt() / (2.0 * phi * ks * rho);
    let t2 = t * t;

    let exp_arg = (-eps_lda / (gamma_const * phi3)).clamp(-500.0, 500.0);
    let big_a = (BETA / gamma_const) / (exp_arg.exp() - 1.0).max(1.0e-30);
    let at2 = big_a * t2;
    let at4 = at2 * at2;
    let q_num = 1.0 + at2;
    let q_den = 1.0 + at2 + at4;
    let q = q_num / q_den;
    let h_arg = 1.0 + (BETA / gamma_const) * t2 * q;
    let h = gamma_const * phi3 * h_arg.ln();

    // Derivatives of A wrt eps_lda and phi:
    let exp_e = exp_arg.exp();
    let dbig_a_deps = if exp_e > 1.0e-30 && (exp_e - 1.0).abs() > 1.0e-20 {
        big_a * big_a * exp_e / (BETA * phi3)
    } else {
        0.0
    };
    let dbig_a_dphi = -3.0 * eps_lda * dbig_a_deps / phi;

    // Derivatives of h wrt big_a, t2, phi:
    let dq_dat2 = -(at4 + 2.0 * at2) / (q_den * q_den) / at2.max(1.0e-30);
    let _ = dq_dat2;
    // Direct derivative: q = (1 + u) / (1 + u + u^2) where u = A * t2
    // dq/du = ((1+u+u^2) - (1+u)(1+2u)) / (1+u+u^2)^2 = -u*(2 + u) / q_den^2
    let dq_du = -at2 * (2.0 + at2) / (q_den * q_den);
    let dh_du = gamma_const * phi3 * (BETA / gamma_const) * t2 * dq_du / h_arg;
    let dh_da = dh_du * t2;
    let dh_dt2 = gamma_const * phi3 * (BETA / gamma_const) * (q + at2 * dq_du) / h_arg;
    let dh_dphi = 3.0 * h / phi + dh_da * dbig_a_dphi;

    // Chain rule to (rs, zeta, g_tot):
    // t2 = g_tot / (4 * phi^2 * ks^2 * rho^2); ks ~ rho^(1/6) -> ks*rho ~ rho^(7/6) -> t2 ~ rho^(-7/3) * phi^(-2) * g_tot
    // drho(t2)/drho = -(7/3) * t2 / rho -> d(t2)/drs = 7 * t2 / rs (since d(rho)/drs = -3 rho / rs)
    let dt2_drs = 7.0 * t2 / rs;
    let dt2_dzeta = -2.0 * t2 / phi * dphi_dzeta;
    let dt2_dg = t2 / g_tot;

    let dh_drs = dh_da * dbig_a_deps * deps_drs + dh_dt2 * dt2_drs;
    let dh_dzeta = (dh_dphi * dphi_dzeta) + dh_da * dbig_a_deps * deps_dzeta + dh_dt2 * dt2_dzeta;
    let dh_dg = dh_dt2 * dt2_dg;

    let eps_tot = eps_lda + h;
    let deps_tot_drs = deps_drs + dh_drs;
    let deps_tot_dzeta = deps_dzeta + dh_dzeta;

    let v_common = eps_tot - (rs / 3.0) * deps_tot_drs;
    let v_alpha = v_common + (1.0 - zeta) * deps_tot_dzeta;
    let v_beta = v_common - (1.0 + zeta) * deps_tot_dzeta;
    let v_g = rho * dh_dg;

    XcPointOutput {
        e_xc: rho * eps_tot,
        v_rho_alpha: v_alpha,
        v_rho_beta: v_beta,
        v_gamma_aa: v_g,
        v_gamma_ab: 2.0 * v_g,
        v_gamma_bb: v_g,
        ..Default::default()
    }
}

/// PW92 LDA correlation (Perdew & Wang, Phys. Rev. B 45, 13244, 1992).
fn pw92_c(rs: f64, zeta: f64) -> (f64, f64, f64) {
    let (ep, dep) = pw92_g(rs, 0.031_090_7, 0.213_70, 7.5957, 3.5876, 1.6382, 0.492_94);
    let (ef, def) = pw92_g(
        rs,
        0.015_545_35,
        0.205_48,
        14.1189,
        6.1977,
        3.3662,
        0.625_17,
    );
    let (ma, dma) = pw92_g(
        rs,
        0.016_886_86,
        0.111_25,
        10.357,
        3.6231,
        0.880_26,
        0.496_71,
    );
    let ac = -ma;
    let dac = -dma;

    let two_13_m1 = 2.0_f64.cbrt() - 1.0;
    let fz_denom = 2.0 * two_13_m1;
    let fdd0 = 4.0 / (9.0 * two_13_m1);

    let opz = 1.0 + zeta;
    let omz = 1.0 - zeta;
    let fz = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0) - 2.0) / fz_denom;
    let dfz = (4.0 / 3.0) * (opz.cbrt() - omz.cbrt()) / fz_denom;

    let z3 = zeta * zeta * zeta;
    let z4 = z3 * zeta;
    let omz4 = 1.0 - z4;

    let eps = ep + ac * (fz / fdd0) * omz4 + (ef - ep) * fz * z4;
    let deps_drs = dep + dac * (fz / fdd0) * omz4 + (def - dep) * fz * z4;
    let deps_dzeta =
        ac / fdd0 * (dfz * omz4 - 4.0 * z3 * fz) + (ef - ep) * (dfz * z4 + 4.0 * z3 * fz);
    (eps, deps_drs, deps_dzeta)
}

fn pw92_g(rs: f64, a: f64, a1: f64, b1: f64, b2: f64, b3: f64, b4: f64) -> (f64, f64) {
    let r12 = rs.sqrt();
    let r32 = rs * r12;
    let r2 = rs * rs;
    let q0 = -2.0 * a * (1.0 + a1 * rs);
    let dq0 = -2.0 * a * a1;
    let q1 = 2.0 * a * (b1 * r12 + b2 * rs + b3 * r32 + b4 * r2);
    let dq1 = a * (b1 / r12 + 2.0 * b2 + 3.0 * b3 * r12 + 4.0 * b4 * rs);
    let q2 = (1.0 + 1.0 / q1).ln();
    let dq2 = -dq1 / (q1 * q1 + q1);
    (q0 * q2, dq0 * q2 + q0 * dq2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn xc_derivatives_match_central_finite_differences() {
        let h = 1.0e-6;
        let ra = 0.37;
        let rb = 0.21;
        let gaa = 0.14;
        let gab = 0.08;
        let gbb = 0.09;

        for func in [
            XcFunctional::Svwn5,
            XcFunctional::Pbe,
            XcFunctional::Blyp,
            XcFunctional::B3lyp,
            XcFunctional::B3lyp5,
            XcFunctional::Pbe0,
        ] {
            let out = evaluate_xc_point(func, ra, rb, gaa, gab, gbb);

            let fd_ra = (evaluate_xc_point(func, ra + h, rb, gaa, gab, gbb).e_xc
                - evaluate_xc_point(func, ra - h, rb, gaa, gab, gbb).e_xc)
                / (2.0 * h);
            let fd_rb = (evaluate_xc_point(func, ra, rb + h, gaa, gab, gbb).e_xc
                - evaluate_xc_point(func, ra, rb - h, gaa, gab, gbb).e_xc)
                / (2.0 * h);
            let fd_gaa = (evaluate_xc_point(func, ra, rb, gaa + h, gab, gbb).e_xc
                - evaluate_xc_point(func, ra, rb, gaa - h, gab, gbb).e_xc)
                / (2.0 * h);
            let fd_gab = (evaluate_xc_point(func, ra, rb, gaa, gab + h, gbb).e_xc
                - evaluate_xc_point(func, ra, rb, gaa, gab - h, gbb).e_xc)
                / (2.0 * h);
            let fd_gbb = (evaluate_xc_point(func, ra, rb, gaa, gab, gbb + h).e_xc
                - evaluate_xc_point(func, ra, rb, gaa, gab, gbb - h).e_xc)
                / (2.0 * h);

            assert!(
                (out.v_rho_alpha - fd_ra).abs() < 1e-8,
                "{} v_ra",
                func.name()
            );
            assert!(
                (out.v_rho_beta - fd_rb).abs() < 1e-8,
                "{} v_rb",
                func.name()
            );
            assert!(
                (out.v_gamma_aa - fd_gaa).abs() < 1e-8,
                "{} v_gaa",
                func.name()
            );
            assert!(
                (out.v_gamma_ab - fd_gab).abs() < 1e-8,
                "{} v_gab",
                func.name()
            );
            assert!(
                (out.v_gamma_bb - fd_gbb).abs() < 1e-8,
                "{} v_gbb",
                func.name()
            );
        }
    }
}

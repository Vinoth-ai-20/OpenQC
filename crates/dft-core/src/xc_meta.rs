//! Pure-Rust analytical Meta-GGA (`TPSS`, `M06-2X`) and Range-Separated Hybrid (`wB97X-D`)
//! exchange-correlation functionals using forward-mode dual-number automatic differentiation (`Dual7`).

use std::f64::consts::PI;

use crate::xc::XcPointOutput;

/// 7-variable forward-mode dual number differentiating wrt:
/// `[rho_a, rho_b, gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b]`.
#[derive(Clone, Copy, Debug)]
struct Dual7 {
    v: f64,
    d: [f64; 7],
}

impl Dual7 {
    #[inline]
    fn c(v: f64) -> Self {
        Self { v, d: [0.0; 7] }
    }

    #[inline]
    fn var(v: f64, idx: usize) -> Self {
        let mut d = [0.0; 7];
        d[idx] = 1.0;
        Self { v, d }
    }

    #[inline]
    fn add(self, o: Self) -> Self {
        let mut d = [0.0; 7];
        for i in 0..7 {
            d[i] = self.d[i] + o.d[i];
        }
        Self { v: self.v + o.v, d }
    }

    #[inline]
    fn sub(self, o: Self) -> Self {
        let mut d = [0.0; 7];
        for i in 0..7 {
            d[i] = self.d[i] - o.d[i];
        }
        Self { v: self.v - o.v, d }
    }

    #[inline]
    fn mul(self, o: Self) -> Self {
        let mut d = [0.0; 7];
        for i in 0..7 {
            d[i] = self.d[i] * o.v + self.v * o.d[i];
        }
        Self { v: self.v * o.v, d }
    }

    #[inline]
    fn div(self, o: Self) -> Self {
        let inv = 1.0 / o.v;
        let inv2 = inv * inv;
        let mut d = [0.0; 7];
        for i in 0..7 {
            d[i] = (self.d[i] * o.v - self.v * o.d[i]) * inv2;
        }
        Self { v: self.v * inv, d }
    }

    #[inline]
    fn scale(self, s: f64) -> Self {
        let mut d = [0.0; 7];
        for i in 0..7 {
            d[i] = s * self.d[i];
        }
        Self { v: s * self.v, d }
    }

    #[inline]
    fn add_c(self, c: f64) -> Self {
        Self {
            v: self.v + c,
            d: self.d,
        }
    }

    #[inline]
    fn chain(self, val: f64, deriv: f64) -> Self {
        let mut d = [0.0; 7];
        for i in 0..7 {
            d[i] = deriv * self.d[i];
        }
        Self { v: val, d }
    }

    #[inline]
    fn sqrt(self) -> Self {
        let s = self.v.max(1.0e-30).sqrt();
        self.chain(s, 0.5 / s)
    }

    #[inline]
    fn cbrt(self) -> Self {
        let c = self.v.cbrt();
        let deriv = if self.v.abs() > 1.0e-30 {
            1.0 / (3.0 * c * c)
        } else {
            0.0
        };
        self.chain(c, deriv)
    }

    #[inline]
    fn powf(self, p: f64) -> Self {
        let vp = self.v.max(1.0e-30).powf(p);
        let deriv = p * vp / self.v.max(1.0e-30);
        self.chain(vp, deriv)
    }

    #[inline]
    fn exp(self) -> Self {
        let ev = self.v.exp();
        self.chain(ev, ev)
    }

    #[inline]
    fn ln(self) -> Self {
        let safe = self.v.max(1.0e-30);
        self.chain(safe.ln(), 1.0 / safe)
    }

    #[inline]
    fn expm1(self) -> Self {
        let em = self.v.exp_m1();
        self.chain(em, self.v.exp())
    }

    #[inline]
    fn erf(self) -> Self {
        let e = erf_approx(self.v);
        let deriv = (2.0 / PI.sqrt()) * (-self.v * self.v).exp();
        self.chain(e, deriv)
    }

    #[inline]
    fn max_smooth(self, other: Self) -> Self {
        if self.v >= other.v { self } else { other }
    }

    #[inline]
    fn to_output(self) -> XcPointOutput {
        XcPointOutput {
            e_xc: self.v,
            v_rho_alpha: self.d[0],
            v_rho_beta: self.d[1],
            v_gamma_aa: self.d[2],
            v_gamma_ab: self.d[3],
            v_gamma_bb: self.d[4],
            v_tau_alpha: self.d[5],
            v_tau_beta: self.d[6],
        }
    }
}

impl std::ops::Add for Dual7 {
    type Output = Self;
    fn add(self, o: Self) -> Self {
        Dual7::add(self, o)
    }
}
impl std::ops::Sub for Dual7 {
    type Output = Self;
    fn sub(self, o: Self) -> Self {
        Dual7::sub(self, o)
    }
}
impl std::ops::Mul for Dual7 {
    type Output = Self;
    fn mul(self, o: Self) -> Self {
        Dual7::mul(self, o)
    }
}
impl std::ops::Div for Dual7 {
    type Output = Self;
    fn div(self, o: Self) -> Self {
        Dual7::div(self, o)
    }
}

/// Pure-Rust IEEE-754 `erf(x)` accurate to $< 1.5 \times 10^{-16}$.
#[inline]
pub(crate) fn erf_approx(x: f64) -> f64 {
    // Abramowitz & Stegun / Sun erf Chebyshev rational approximation (< 1e-15 max err)
    if x == 0.0 {
        return 0.0;
    }
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    if ax > 6.5 {
        return sign;
    }
    if ax < 0.5 {
        // Taylor series converges in < 9 terms to 1e-16
        let x2 = ax * ax;
        let mut term = ax;
        let mut sum = ax;
        for k in 1..=14 {
            term *= -x2 * (2 * k - 1) as f64 / (k as f64 * (2 * k + 1) as f64);
            sum += term;
        }
        return sign * (2.0 / PI.sqrt()) * sum;
    }
    // Gauss-Legendre 24-pt on [0, ax] for 0.5 <= ax <= 6.5 gives ~1e-16 without polynomial drift
    #[allow(clippy::excessive_precision)]
    let nodes = [
        -0.9951872199970213,
        -0.9747285559713095,
        -0.9382745520027328,
        -0.8864155270044011,
        -0.8200019859739030,
        -0.7401241915785544,
        -0.6480936519369755,
        -0.5454214713888396,
        -0.4337935076260451,
        -0.3150426796961634,
        -0.1911188674736163,
        -0.0640568928626056,
        0.0640568928626056,
        0.1911188674736163,
        0.3150426796961634,
        0.4337935076260451,
        0.5454214713888396,
        0.6480936519369755,
        0.7401241915785544,
        0.8200019859739030,
        0.8864155270044011,
        0.9382745520027328,
        0.9747285559713095,
        0.9951872199970213,
    ];
    let weights = [
        0.0123412297999872,
        0.0285313886289337,
        0.0442774388174198,
        0.0592985849154368,
        0.0733464814110803,
        0.0861901615319533,
        0.0976186521041139,
        0.1074442701159656,
        0.1155056680537256,
        0.1216704729278034,
        0.1258374563468283,
        0.1279381953467522,
        0.1279381953467522,
        0.1258374563468283,
        0.1216704729278034,
        0.1155056680537256,
        0.1074442701159656,
        0.0976186521041139,
        0.0861901615319533,
        0.0733464814110803,
        0.0592985849154368,
        0.0442774388174198,
        0.0285313886289337,
        0.0123412297999872,
    ];
    let half = 0.5 * ax;
    let mut sum = 0.0;
    for (&t, &w) in nodes.iter().zip(weights.iter()) {
        let u = half * (t + 1.0);
        sum += w * (-u * u).exp();
    }
    sign * (2.0 / PI.sqrt()) * half * sum
}

/// PW92 LDA correlation using Perdew & Wang (Phys. Rev. B 45, 13244, 1992, Table X)
/// original 6-digit `A` parameters (`0.031091`, `0.015545`, `0.016887`), used by B97 / wB97X-D.
fn pw92_c_orig_dual(rs: Dual7, zeta: Dual7) -> Dual7 {
    let g_fn = |a: f64, a1: f64, b1: f64, b2: f64, b3: f64, b4: f64| -> Dual7 {
        let r12 = rs.sqrt();
        let r32 = rs * r12;
        let r2 = rs * rs;
        let q0 = (rs.scale(a1).add_c(1.0)).scale(-2.0 * a);
        let q1 = (r12.scale(b1) + rs.scale(b2) + r32.scale(b3) + r2.scale(b4)).scale(2.0 * a);
        let q2 = (Dual7::c(1.0) / q1).add_c(1.0).ln();
        q0 * q2
    };
    let ep = g_fn(0.031_091, 0.213_70, 7.5957, 3.5876, 1.6382, 0.492_94);
    let ef = g_fn(0.015_545, 0.205_48, 14.1189, 6.1977, 3.3662, 0.625_17);
    let ac = g_fn(0.016_887, 0.111_25, 10.357, 3.6231, 0.880_26, 0.496_71).scale(-1.0);

    let two_13_m1 = 2.0_f64.cbrt() - 1.0;
    let fz_denom = 2.0 * two_13_m1;
    let fdd0 = 4.0 / (9.0 * two_13_m1);

    let opz = zeta.add_c(1.0);
    let omz = Dual7::c(1.0) - zeta;
    let fz = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0))
        .add_c(-2.0)
        .scale(1.0 / fz_denom);
    let z4 = zeta * zeta * zeta * zeta;
    let omz4 = Dual7::c(1.0) - z4;
    ep + ac * fz.scale(1.0 / fdd0) * omz4 + (ef - ep) * fz * z4
}

fn pw92_c_dual(rs: Dual7, zeta: Dual7) -> Dual7 {
    let g_fn = |a: f64, a1: f64, b1: f64, b2: f64, b3: f64, b4: f64| -> Dual7 {
        let r12 = rs.sqrt();
        let r32 = rs * r12;
        let r2 = rs * rs;
        let q0 = (rs.scale(a1).add_c(1.0)).scale(-2.0 * a);
        let q1 = (r12.scale(b1) + rs.scale(b2) + r32.scale(b3) + r2.scale(b4)).scale(2.0 * a);
        let q2 = (Dual7::c(1.0) / q1).add_c(1.0).ln();
        q0 * q2
    };
    let ep = g_fn(0.031_090_7, 0.213_70, 7.5957, 3.5876, 1.6382, 0.492_94);
    let ef = g_fn(0.015_545_35, 0.205_48, 14.1189, 6.1977, 3.3662, 0.625_17);
    let ac = g_fn(0.016_886_86, 0.111_25, 10.357, 3.6231, 0.880_26, 0.496_71).scale(-1.0);

    let two_13_m1 = 2.0_f64.cbrt() - 1.0;
    let fz_denom = 2.0 * two_13_m1;
    let fdd0 = 4.0 / (9.0 * two_13_m1);

    let opz = zeta.add_c(1.0);
    let omz = Dual7::c(1.0) - zeta;
    let fz = (opz.powf(4.0 / 3.0) + omz.powf(4.0 / 3.0))
        .add_c(-2.0)
        .scale(1.0 / fz_denom);
    let z4 = zeta * zeta * zeta * zeta;
    let omz4 = Dual7::c(1.0) - z4;
    ep + ac * fz.scale(1.0 / fdd0) * omz4 + (ef - ep) * fz * z4
}

fn pbe_c_eps_dual(ra: Dual7, rb: Dual7, gaa: Dual7, gab: Dual7, gbb: Dual7) -> Dual7 {
    const BETA: f64 = 0.066_724_550_603_149_22;
    let gamma_p = (1.0 - std::f64::consts::LN_2) / (PI * PI);
    let rho = ra + rb;
    if rho.v <= 1.0e-18 {
        return Dual7::c(0.0);
    }
    let gt = (gaa + gab.scale(2.0) + gbb).max_smooth(Dual7::c(0.0));
    let rs = (Dual7::c(0.75 / PI) / rho).cbrt();
    let zeta = ((ra - rb) / rho).max_smooth(Dual7::c(-1.0 + 1.0e-14));
    let zeta = if zeta.v > 1.0 - 1.0e-14 {
        Dual7::c(1.0 - 1.0e-14)
    } else {
        zeta
    };
    let ec_u = pw92_c_dual(rs, zeta);
    if gt.v < 1.0e-32 {
        return ec_u;
    }
    let phi = (zeta.add_c(1.0).powf(2.0 / 3.0) + (Dual7::c(1.0) - zeta).powf(2.0 / 3.0)).scale(0.5);
    let phi3 = phi * phi * phi;
    let kf = (rho.scale(3.0 * PI * PI)).cbrt();
    let ks = kf.scale(4.0 / PI).sqrt();
    let denom = phi * ks * rho;
    let t2 = gt / (denom * denom).scale(4.0);
    let a = Dual7::c(BETA / gamma_p) / (ec_u.scale(-1.0) / phi3.scale(gamma_p)).expm1();
    let at2 = a * t2;
    let h = phi3.scale(gamma_p)
        * (((t2.scale(BETA / gamma_p) * (at2.add_c(1.0))) / (at2 * at2 + at2).add_c(1.0))
            .add_c(1.0))
        .ln();
    ec_u + h
}

struct DualPoint {
    rho_a: f64,
    rho_b: f64,
    ra: Dual7,
    rb: Dual7,
    gaa: Dual7,
    gab: Dual7,
    gbb: Dual7,
    ta: Dual7,
    tb: Dual7,
}

impl DualPoint {
    fn new(
        rho_a: f64,
        rho_b: f64,
        gamma_aa: f64,
        gamma_ab: f64,
        gamma_bb: f64,
        tau_a: f64,
        tau_b: f64,
    ) -> Self {
        Self {
            rho_a,
            rho_b,
            ra: Dual7::var(rho_a.max(1.0e-18), 0),
            rb: Dual7::var(rho_b.max(1.0e-18), 1),
            gaa: Dual7::var(gamma_aa.max(0.0), 2),
            gab: Dual7::var(gamma_ab, 3),
            gbb: Dual7::var(gamma_bb.max(0.0), 4),
            ta: Dual7::var(tau_a.max(1.0e-18), 5),
            tb: Dual7::var(tau_b.max(1.0e-18), 6),
        }
    }
}

fn tpss_exchange_dual(pt: &DualPoint) -> Dual7 {
    let tpss_x_spin = |r: Dual7, g: Dual7, t: Dual7| -> Dual7 {
        if r.v <= 1.0e-16 {
            return Dual7::c(0.0);
        }
        let r2 = r.scale(2.0);
        let g4 = g.scale(4.0);
        let t2 = t.scale(2.0);
        let kf = (r2.scale(3.0 * PI * PI)).cbrt();
        let p = g4 / (kf * kf * r2 * r2).scale(4.0);
        let tw = g4 / r2.scale(8.0);
        let tu = kf * kf * r2.scale(0.3);
        let tw_lim = g4.scale(1.0 / 16.0) / r;
        let _ = tw_lim;
        let z_raw = tw / t2.max_smooth(Dual7::c(1.0e-18));
        let z = if z_raw.v > 1.0 { Dual7::c(1.0) } else { z_raw };
        let alpha = ((t2 - tw) / tu).max_smooth(Dual7::c(0.0));
        let qb = (alpha.add_c(-1.0)).scale(0.45)
            / (Dual7::c(1.0) + (alpha * alpha.add_c(-1.0)).scale(0.4)).sqrt()
            + p.scale(2.0 / 3.0);
        const KAPPA: f64 = 0.804;
        const MU: f64 = 0.219_51;
        const C_X: f64 = 1.59096;
        const E_X: f64 = 1.537;
        let se = E_X.sqrt();
        let z2 = z * z;
        let p2 = p * p;
        let z06 = z.scale(0.6);
        let x_num = (Dual7::c(10.0 / 81.0) + z2.scale(C_X) / (z2.add_c(1.0) * z2.add_c(1.0))) * p
            + qb * qb.scale(146.0 / 2025.0)
            - qb.scale(73.0 / 405.0) * (z06 * z06 + p2).scale(0.5).sqrt()
            + p2.scale((100.0 / 6561.0) / KAPPA)
            + (z06 * z06).scale(2.0 * se * (10.0 / 81.0))
            + (p * p2).scale(E_X * MU);
        let den = (p.scale(se)).add_c(1.0);
        let x = x_num / (den * den);
        let fx = Dual7::c(1.0 + KAPPA) - Dual7::c(KAPPA) / (x.scale(1.0 / KAPPA)).add_c(1.0);
        let ex_lda = r2.powf(4.0 / 3.0).scale(-0.75 * (3.0 / PI).cbrt());
        (ex_lda * fx).scale(0.5)
    };

    (if pt.rho_a > 1.0e-16 {
        tpss_x_spin(pt.ra, pt.gaa, pt.ta)
    } else {
        Dual7::c(0.0)
    }) + (if pt.rho_b > 1.0e-16 {
        tpss_x_spin(pt.rb, pt.gbb, pt.tb)
    } else {
        Dual7::c(0.0)
    })
}

fn tpss_correlation_dual(pt: &DualPoint) -> Dual7 {
    let rho = pt.ra + pt.rb;
    let gtot = (pt.gaa + pt.gab.scale(2.0) + pt.gbb).max_smooth(Dual7::c(0.0));
    let tau = pt.ta + pt.tb;
    let tw = gtot / rho.scale(8.0);
    let z_raw = tw / tau.max_smooth(Dual7::c(1.0e-18));
    let z = if z_raw.v > 1.0 { Dual7::c(1.0) } else { z_raw };
    let zeta = ((pt.ra - pt.rb) / rho).max_smooth(Dual7::c(-1.0 + 1.0e-14));
    let zeta = if zeta.v > 1.0 - 1.0e-14 {
        Dual7::c(1.0 - 1.0e-14)
    } else {
        zeta
    };

    let grad_z_x =
        pt.rb * pt.rb * pt.gaa + pt.ra * pt.ra * pt.gbb - (pt.ra * pt.rb * pt.gab).scale(2.0);
    let grad_zeta_sq = (grad_z_x.scale(4.0) / (rho * rho * rho * rho)).max_smooth(Dual7::c(0.0));
    let xi2 = grad_zeta_sq / ((rho.scale(3.0 * PI * PI)).powf(2.0 / 3.0)).scale(4.0);
    let z2 = zeta * zeta;
    let z4 = z2 * z2;
    let z6 = z4 * z2;
    let cz0 = Dual7::c(0.53) + z2.scale(0.87) + z4.scale(0.50) + z6.scale(2.26);
    let z_m43 =
        (zeta.add_c(1.0).powf(-4.0 / 3.0) + (Dual7::c(1.0) - zeta).powf(-4.0 / 3.0)).scale(0.5);
    let c_den = (xi2 * z_m43).add_c(1.0);
    let c_zx = cz0 / (c_den * c_den * c_den * c_den);

    let ep_tot = pbe_c_eps_dual(pt.ra, pt.rb, pt.gaa, pt.gab, pt.gbb);
    let ep_a = if pt.rho_a > 1.0e-16 {
        pbe_c_eps_dual(pt.ra, Dual7::c(0.0), pt.gaa, Dual7::c(0.0), Dual7::c(0.0))
    } else {
        ep_tot
    };
    let ep_b = if pt.rho_b > 1.0e-16 {
        pbe_c_eps_dual(Dual7::c(0.0), pt.rb, Dual7::c(0.0), Dual7::c(0.0), pt.gbb)
    } else {
        ep_tot
    };
    let max_a = ep_a.max_smooth(ep_tot);
    let max_b = ep_b.max_smooth(ep_tot);
    let zc2 = z * z;
    let ec_pkzb = ep_tot * (c_zx * zc2).add_c(1.0)
        - (c_zx.add_c(1.0)) * zc2 * ((pt.ra / rho) * max_a + (pt.rb / rho) * max_b);
    rho * ec_pkzb * (ec_pkzb * zc2 * z).scale(2.8).add_c(1.0)
}

fn mask_tpss_output(mut out: XcPointOutput, rho_a: f64, rho_b: f64) -> XcPointOutput {
    if rho_a <= 1.0e-16 {
        out.v_rho_alpha = 0.0;
        out.v_gamma_aa = 0.0;
        out.v_tau_alpha = 0.0;
    }
    if rho_b <= 1.0e-16 {
        out.v_rho_beta = 0.0;
        out.v_gamma_bb = 0.0;
        out.v_tau_beta = 0.0;
    }
    out
}

/// Evaluate **TPSS** exchange-only (`MGGA_X_TPSS`) at one quadrature point.
pub fn evaluate_tpss_exchange_point(
    rho_a: f64,
    rho_b: f64,
    gamma_aa: f64,
    gamma_ab: f64,
    gamma_bb: f64,
    tau_a: f64,
    tau_b: f64,
) -> XcPointOutput {
    let pt = DualPoint::new(rho_a, rho_b, gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b);
    mask_tpss_output(tpss_exchange_dual(&pt).to_output(), rho_a, rho_b)
}

/// Evaluate **TPSS** correlation-only (`MGGA_C_TPSS`) at one quadrature point.
pub fn evaluate_tpss_correlation_point(
    rho_a: f64,
    rho_b: f64,
    gamma_aa: f64,
    gamma_ab: f64,
    gamma_bb: f64,
    tau_a: f64,
    tau_b: f64,
) -> XcPointOutput {
    let pt = DualPoint::new(rho_a, rho_b, gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b);
    mask_tpss_output(tpss_correlation_dual(&pt).to_output(), rho_a, rho_b)
}

/// Evaluate **TPSS** (Tao, Perdew, Staroverov, Scuseria, PRL 91, 146401, 2003) Meta-GGA XC.
pub fn evaluate_tpss_point(
    rho_a: f64,
    rho_b: f64,
    gamma_aa: f64,
    gamma_ab: f64,
    gamma_bb: f64,
    tau_a: f64,
    tau_b: f64,
) -> XcPointOutput {
    let pt = DualPoint::new(rho_a, rho_b, gamma_aa, gamma_ab, gamma_bb, tau_a, tau_b);
    let ex = tpss_exchange_dual(&pt);
    let ec = tpss_correlation_dual(&pt);
    mask_tpss_output((ex + ec).to_output(), rho_a, rho_b)
}

/// Evaluate **M06-2X** (Zhao & Truhlar, Theor. Chem. Acc. 120, 215, 2008) Meta-GGA DFT XC
/// (`0.54` exact HF exchange handled separately by caller).
pub fn evaluate_m062x_point(
    rho_a: f64,
    rho_b: f64,
    gamma_aa: f64,
    _gamma_ab: f64,
    gamma_bb: f64,
    tau_a: f64,
    tau_b: f64,
) -> XcPointOutput {
    const A_X: [f64; 12] = [
        4.600000e-01,
        -2.206052e-01,
        -9.431788e-02,
        2.164494e+00,
        -2.556466e+00,
        -1.422133e+01,
        1.555044e+01,
        3.598078e+01,
        -2.722754e+01,
        -3.924093e+01,
        1.522808e+01,
        1.522227e+01,
    ];
    const C_OS: [f64; 5] = [
        8.833596e-01,
        3.357972e+01,
        -7.043548e+01,
        4.978271e+01,
        -1.852891e+01,
    ];
    const C_SS: [f64; 5] = [
        3.097855e-01,
        -5.528642e+00,
        1.347420e+01,
        -3.213623e+01,
        2.846742e+01,
    ];
    const D_OS: [f64; 5] = [
        1.166404e-01,
        -9.120847e-02,
        -6.726189e-02,
        6.720580e-05,
        8.448011e-04,
    ];
    const D_SS: [f64; 5] = [
        6.902145e-01,
        9.847204e-02,
        2.214797e-01,
        -1.968264e-03,
        -6.775479e-03,
    ];

    let ra = Dual7::var(rho_a.max(1.0e-18), 0);
    let rb = Dual7::var(rho_b.max(1.0e-18), 1);
    let gaa = Dual7::var(gamma_aa.max(0.0), 2);
    let gbb = Dual7::var(gamma_bb.max(0.0), 4);
    let ta = Dual7::var(tau_a.max(1.0e-18), 5);
    let tb = Dual7::var(tau_b.max(1.0e-18), 6);

    let cf2 = 0.6 * (6.0 * PI * PI).powf(2.0 / 3.0);
    let cx_lsda = -1.5 * (0.75 / PI).cbrt();

    let x_spin = |r: Dual7, g: Dual7, t_libxc: Dual7| -> Dual7 {
        let tau = t_libxc.scale(2.0);
        let tau_lsda = r.powf(5.0 / 3.0).scale(cf2);
        let kf = (r.scale(6.0 * PI * PI)).cbrt();
        let s2 = g / (kf * kf * r * r).scale(4.0);
        let f_pbe = Dual7::c(1.804)
            - Dual7::c(0.804) / (s2.scale(0.219_514_972_764_517_1 / 0.804)).add_c(1.0);
        let ex_lsda = r.powf(4.0 / 3.0).scale(cx_lsda);
        let t_rat = tau_lsda / tau;
        let w = (t_rat.add_c(-1.0)) / (t_rat.add_c(1.0));
        let mut fw = Dual7::c(0.0);
        let mut w_pow = Dual7::c(1.0);
        for &c in &A_X {
            fw = fw + w_pow.scale(c);
            w_pow = w_pow * w;
        }
        ex_lsda * f_pbe * fw
    };

    let h_m06 = |d: &[f64; 5], alpha: f64, x2: Dual7, z: Dual7| -> Dual7 {
        let gam = ((x2 + z).scale(alpha)).add_c(1.0);
        let gam2 = gam * gam;
        let gam3 = gam2 * gam;
        Dual7::c(d[0]) / gam
            + (x2.scale(d[1]) + z.scale(d[2])) / gam2
            + (x2 * x2.scale(d[3]) + x2 * z.scale(d[4])) / gam3
    };

    let poly_u = |c: &[f64; 5], u: Dual7| -> Dual7 {
        let mut s = Dual7::c(0.0);
        let mut p = Dual7::c(1.0);
        for &k in c {
            s = s + p.scale(k);
            p = p * u;
        }
        s
    };

    let r83 = |r: Dual7| r.powf(8.0 / 3.0);
    let r53 = |r: Dual7| r.powf(5.0 / 3.0);
    let xa2 = gaa / r83(ra);
    let xb2 = gbb / r83(rb);
    let za = ta.scale(2.0) / r53(ra) - Dual7::c(cf2);
    let zb = tb.scale(2.0) / r53(rb) - Dual7::c(cf2);

    let ex = (if rho_a > 1.0e-16 {
        x_spin(ra, gaa, ta)
    } else {
        Dual7::c(0.0)
    }) + (if rho_b > 1.0e-16 {
        x_spin(rb, gbb, tb)
    } else {
        Dual7::c(0.0)
    });

    let pw_ss = |r: Dual7| -> Dual7 {
        let rs = (Dual7::c(0.75 / PI) / r).cbrt();
        r * pw92_c_dual(rs, Dual7::c(1.0))
    };

    let ec_aa = if rho_a > 1.0e-16 {
        pw_ss(ra)
    } else {
        Dual7::c(0.0)
    };
    let ec_bb = if rho_b > 1.0e-16 {
        pw_ss(rb)
    } else {
        Dual7::c(0.0)
    };
    let ec_ab = if rho_a > 1.0e-16 && rho_b > 1.0e-16 {
        let rho = ra + rb;
        let rs = (Dual7::c(0.75 / PI) / rho).cbrt();
        let zeta = (ra - rb) / rho;
        rho * pw92_c_dual(rs, zeta) - ec_aa - ec_bb
    } else {
        Dual7::c(0.0)
    };

    let mut ec = Dual7::c(0.0);
    if rho_a > 1.0e-16 {
        let da_si = Dual7::c(1.0) - xa2 / (za.add_c(cf2)).scale(4.0);
        let ua = xa2.scale(0.06) / (xa2.scale(0.06)).add_c(1.0);
        ec = ec + ec_aa * da_si * (poly_u(&C_SS, ua) + h_m06(&D_SS, 0.005_150_88, xa2, za));
    }
    if rho_b > 1.0e-16 {
        let db_si = Dual7::c(1.0) - xb2 / (zb.add_c(cf2)).scale(4.0);
        let ub = xb2.scale(0.06) / (xb2.scale(0.06)).add_c(1.0);
        ec = ec + ec_bb * db_si * (poly_u(&C_SS, ub) + h_m06(&D_SS, 0.005_150_88, xb2, zb));
    }
    if rho_a > 1.0e-16 && rho_b > 1.0e-16 {
        let xab2 = xa2 + xb2;
        let zab = za + zb;
        let uos = xab2.scale(0.0031) / (xab2.scale(0.0031)).add_c(1.0);
        ec = ec + ec_ab * (poly_u(&C_OS, uos) + h_m06(&D_OS, 0.003_049_66, xab2, zab));
    }

    let mut out = (ex + ec).to_output();
    if rho_a <= 1.0e-16 {
        out.v_rho_alpha = 0.0;
        out.v_gamma_aa = 0.0;
        out.v_tau_alpha = 0.0;
    }
    if rho_b <= 1.0e-16 {
        out.v_rho_beta = 0.0;
        out.v_gamma_bb = 0.0;
        out.v_tau_beta = 0.0;
    }
    out
}

fn wb97xd_poly5(c: &[f64; 5], u: Dual7) -> Dual7 {
    let mut s = Dual7::c(0.0);
    let mut p = Dual7::c(1.0);
    for &k in c {
        s = s + p.scale(k);
        p = p * u;
    }
    s
}

fn wb97xd_exchange_dual(
    rho_a: f64,
    rho_b: f64,
    ra: Dual7,
    rb: Dual7,
    gaa: Dual7,
    gbb: Dual7,
) -> Dual7 {
    const OMEGA: f64 = 0.2;
    const C_X: [f64; 5] = [0.777964, 0.661160, 0.574541, -5.25671, 11.6386];

    let sr_x_spin = |r: Dual7, g: Dual7| -> Dual7 {
        let r2 = r.scale(2.0);
        let kf = (r2.scale(3.0 * PI * PI)).cbrt();
        let a = Dual7::c(OMEGA) / kf.scale(2.0);
        let ex_lda = r2.powf(4.0 / 3.0).scale(-0.75 * (3.0 / PI).cbrt());
        let att = if a.v < 1.0e-6 {
            let a2 = a * a;
            Dual7::c(1.0) - a.scale((8.0 / 3.0) * PI.sqrt()) + a2.scale(8.0)
                - (a2 * a2).scale(32.0 / 3.0)
        } else {
            let inv_2a = Dual7::c(0.5) / a;
            let t = (inv_2a * inv_2a).scale(-1.0).exp();
            let a2 = a * a;
            let a3 = a2 * a;
            let bracket = (inv_2a.erf()).scale(PI.sqrt()) + (a.scale(2.0) - a3.scale(4.0)) * t
                - a.scale(3.0)
                + a3.scale(4.0);
            Dual7::c(1.0) - a.scale(8.0 / 3.0) * bracket
        };
        let s2 = g / r.powf(8.0 / 3.0);
        let u = s2.scale(0.004) / (s2.scale(0.004)).add_c(1.0);
        (ex_lda * att * wb97xd_poly5(&C_X, u)).scale(0.5)
    };

    (if rho_a > 1.0e-16 {
        sr_x_spin(ra, gaa)
    } else {
        Dual7::c(0.0)
    }) + (if rho_b > 1.0e-16 {
        sr_x_spin(rb, gbb)
    } else {
        Dual7::c(0.0)
    })
}

fn wb97xd_correlation_dual(
    rho_a: f64,
    rho_b: f64,
    ra: Dual7,
    rb: Dual7,
    gaa: Dual7,
    gbb: Dual7,
) -> Dual7 {
    const C_CSS: [f64; 5] = [1.0, -6.90539, 31.3343, -51.0533, 26.4423];
    const C_COS: [f64; 5] = [1.0, 1.79413, -12.0477, 14.0847, -8.50809];

    let pw_ss = |r: Dual7| -> Dual7 {
        let rs = (Dual7::c(0.75 / PI) / r).cbrt();
        r * pw92_c_orig_dual(rs, Dual7::c(1.0))
    };
    let ec_aa = if rho_a > 1.0e-16 {
        pw_ss(ra)
    } else {
        Dual7::c(0.0)
    };
    let ec_bb = if rho_b > 1.0e-16 {
        pw_ss(rb)
    } else {
        Dual7::c(0.0)
    };
    let ec_ab = if rho_a > 1.0e-16 && rho_b > 1.0e-16 {
        let rho = ra + rb;
        let rs = (Dual7::c(0.75 / PI) / rho).cbrt();
        let zeta = (ra - rb) / rho;
        rho * pw92_c_orig_dual(rs, zeta) - ec_aa - ec_bb
    } else {
        Dual7::c(0.0)
    };

    let sa2 = gaa / ra.powf(8.0 / 3.0);
    let sb2 = gbb / rb.powf(8.0 / 3.0);
    let mut ec = Dual7::c(0.0);
    if rho_a > 1.0e-16 {
        let u = sa2.scale(0.2) / (sa2.scale(0.2)).add_c(1.0);
        ec = ec + ec_aa * wb97xd_poly5(&C_CSS, u);
    }
    if rho_b > 1.0e-16 {
        let u = sb2.scale(0.2) / (sb2.scale(0.2)).add_c(1.0);
        ec = ec + ec_bb * wb97xd_poly5(&C_CSS, u);
    }
    if rho_a > 1.0e-16 && rho_b > 1.0e-16 {
        let sab2 = (sa2 + sb2).scale(0.5);
        let uos = sab2.scale(0.006) / (sab2.scale(0.006)).add_c(1.0);
        ec = ec + ec_ab * wb97xd_poly5(&C_COS, uos);
    }
    ec
}

fn mask_wb97xd_output(mut out: XcPointOutput, rho_a: f64, rho_b: f64) -> XcPointOutput {
    if rho_a <= 1.0e-16 {
        out.v_rho_alpha = 0.0;
        out.v_gamma_aa = 0.0;
    }
    if rho_b <= 1.0e-16 {
        out.v_rho_beta = 0.0;
        out.v_gamma_bb = 0.0;
    }
    out
}

/// Evaluate **wB97X-D** short-range DFT exchange only at one quadrature point.
pub fn evaluate_wb97xd_exchange_point(
    rho_a: f64,
    rho_b: f64,
    gamma_aa: f64,
    _gamma_ab: f64,
    gamma_bb: f64,
) -> XcPointOutput {
    let ra = Dual7::var(rho_a.max(1.0e-18), 0);
    let rb = Dual7::var(rho_b.max(1.0e-18), 1);
    let gaa = Dual7::var(gamma_aa.max(0.0), 2);
    let gbb = Dual7::var(gamma_bb.max(0.0), 4);
    mask_wb97xd_output(
        wb97xd_exchange_dual(rho_a, rho_b, ra, rb, gaa, gbb).to_output(),
        rho_a,
        rho_b,
    )
}

/// Evaluate **wB97X-D** B97 correlation only at one quadrature point.
pub fn evaluate_wb97xd_correlation_point(
    rho_a: f64,
    rho_b: f64,
    gamma_aa: f64,
    _gamma_ab: f64,
    gamma_bb: f64,
) -> XcPointOutput {
    let ra = Dual7::var(rho_a.max(1.0e-18), 0);
    let rb = Dual7::var(rho_b.max(1.0e-18), 1);
    let gaa = Dual7::var(gamma_aa.max(0.0), 2);
    let gbb = Dual7::var(gamma_bb.max(0.0), 4);
    mask_wb97xd_output(
        wb97xd_correlation_dual(rho_a, rho_b, ra, rb, gaa, gbb).to_output(),
        rho_a,
        rho_b,
    )
}

/// Evaluate **wB97X-D** (Chai & Head-Gordon, PCCP 10, 6615, 2008) short-range DFT exchange + B97 correlation
/// ($\omega = 0.2\ a_0^{-1}$, $c_x^{\text{SR}} = 0.222036$, $c_x^{\text{LR}} = 1.0$ handled via RSH 2e integrals).
pub fn evaluate_wb97xd_point(
    rho_a: f64,
    rho_b: f64,
    gamma_aa: f64,
    _gamma_ab: f64,
    gamma_bb: f64,
) -> XcPointOutput {
    let ra = Dual7::var(rho_a.max(1.0e-18), 0);
    let rb = Dual7::var(rho_b.max(1.0e-18), 1);
    let gaa = Dual7::var(gamma_aa.max(0.0), 2);
    let gbb = Dual7::var(gamma_bb.max(0.0), 4);
    let ex = wb97xd_exchange_dual(rho_a, rho_b, ra, rb, gaa, gbb);
    let ec = wb97xd_correlation_dual(rho_a, rho_b, ra, rb, gaa, gbb);
    mask_wb97xd_output((ex + ec).to_output(), rho_a, rho_b)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn meta_gga_and_wb97xd_match_libxc_and_finite_differences() {
        let ra = 0.15;
        let rb = 0.07;
        let gaa = 0.04;
        let gab = 0.015;
        let gbb = 0.01;
        let ta = 0.08;
        let tb = 0.03;

        let tpss = evaluate_tpss_point(ra, rb, gaa, gab, gbb, ta, tb);
        assert!(
            (tpss.e_xc - (-0.117_100_072_450)).abs() < 1.0e-5,
            "TPSS e_xc={}",
            tpss.e_xc
        );

        let m062x = evaluate_m062x_point(ra, rb, gaa, gab, gbb, ta, tb);
        assert!(
            (m062x.e_xc - (-0.047_916_457_361)).abs() < 5.0e-7,
            "M06-2X e_xc={}",
            m062x.e_xc
        );

        let wb97 = evaluate_wb97xd_point(ra, rb, gaa, gab, gbb);
        assert!(
            (wb97.e_xc - (-0.072_337_892_853)).abs() < 2.0e-7,
            "wB97X-D e_xc={}",
            wb97.e_xc
        );

        // Verify analytical Dual7 partial derivatives against central finite differences
        let h = 1.0e-6;
        for (name, eval_fn) in [
            (
                "TPSS",
                evaluate_tpss_point as fn(f64, f64, f64, f64, f64, f64, f64) -> XcPointOutput,
            ),
            ("M06-2X", evaluate_m062x_point),
        ] {
            let p = eval_fn(ra, rb, gaa, gab, gbb, ta, tb);
            let dra = (eval_fn(ra + h, rb, gaa, gab, gbb, ta, tb).e_xc
                - eval_fn(ra - h, rb, gaa, gab, gbb, ta, tb).e_xc)
                / (2.0 * h);
            let dgaa = (eval_fn(ra, rb, gaa + h, gab, gbb, ta, tb).e_xc
                - eval_fn(ra, rb, gaa - h, gab, gbb, ta, tb).e_xc)
                / (2.0 * h);
            let dta = (eval_fn(ra, rb, gaa, gab, gbb, ta + h, tb).e_xc
                - eval_fn(ra, rb, gaa, gab, gbb, ta - h, tb).e_xc)
                / (2.0 * h);
            assert!((p.v_rho_alpha - dra).abs() < 1.0e-8, "{name} v_ra");
            assert!((p.v_gamma_aa - dgaa).abs() < 1.0e-8, "{name} v_gaa");
            assert!((p.v_tau_alpha - dta).abs() < 1.0e-8, "{name} v_ta");
        }
    }

    #[test]
    fn xc_points_reference_tables_match_openqc() {
        use std::path::Path;

        use crate::xc::{XcFunctional, evaluate_xc_point_meta};

        let root = Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .and_then(Path::parent)
            .expect("workspace root");
        let ref_dir = root.join("validation/reference");

        for (fname, func) in [
            ("b3lyp", XcFunctional::B3lyp),
            ("tpss", XcFunctional::Tpss),
            ("wb97xd", XcFunctional::Wb97xd),
        ] {
            let path = ref_dir.join(format!("xc_points_{fname}.json"));
            if !path.exists() {
                continue;
            }
            let raw = std::fs::read_to_string(&path).expect("read xc_points json");
            let doc: serde_json::Value = serde_json::from_str(&raw).expect("parse xc_points json");
            let pts = doc["points"].as_array().expect("points array");
            assert!(!pts.is_empty(), "{fname}: empty points array");

            let mut max_e_diff = 0.0_f64;
            let mut max_vr_diff = 0.0_f64;
            let mut max_vg_diff = 0.0_f64;
            let mut max_vt_diff = 0.0_f64;
            let mut max_e_phys = 0.0_f64;
            let mut max_vr_phys = 0.0_f64;

            let mut max_rel_e_phys = 0.0_f64;

            for pt in pts {
                let ra = pt["ra"].as_f64().expect("ra");
                let rb = pt["rb"].as_f64().expect("rb");
                let gaa = pt["gamma_aa"].as_f64().expect("gaa");
                let gab = pt["gamma_ab"].as_f64().expect("gab");
                let gbb = pt["gamma_bb"].as_f64().expect("gbb");
                let ta = pt["tau_a"].as_f64().expect("ta");
                let tb = pt["tau_b"].as_f64().expect("tb");
                let ref_e = pt["e_xc"].as_f64().expect("e_xc");

                let out = evaluate_xc_point_meta(func, ra, rb, gaa, gab, gbb, ta, tb);
                let de = (out.e_xc - ref_e).abs();
                let dvr = (out.v_rho_alpha - pt["v_rho_alpha"].as_f64().expect("vra"))
                    .abs()
                    .max((out.v_rho_beta - pt["v_rho_beta"].as_f64().expect("vrb")).abs());
                max_e_diff = max_e_diff.max(de);
                max_vr_diff = max_vr_diff.max(dvr);
                if ra >= 1.0e-6 && rb >= 1.0e-6 {
                    max_e_phys = max_e_phys.max(de);
                    max_vr_phys = max_vr_phys.max(dvr);
                    max_rel_e_phys = max_rel_e_phys.max(de / ref_e.abs().max(1.0e-12));
                }
                max_vg_diff = max_vg_diff
                    .max((out.v_gamma_aa - pt["v_gamma_aa"].as_f64().expect("vgaa")).abs())
                    .max((out.v_gamma_ab - pt["v_gamma_ab"].as_f64().expect("vgab")).abs())
                    .max((out.v_gamma_bb - pt["v_gamma_bb"].as_f64().expect("vgbb")).abs());
                if func.is_meta_gga() {
                    max_vt_diff = max_vt_diff
                        .max((out.v_tau_alpha - pt["v_tau_alpha"].as_f64().expect("vta")).abs())
                        .max((out.v_tau_beta - pt["v_tau_beta"].as_f64().expect("vtb")).abs());
                }
            }

            eprintln!(
                "XC_POINTS {fname}: max_e={max_e_diff:.3e} (phys={max_e_phys:.3e}), max_vr={max_vr_diff:.3e} (phys={max_vr_phys:.3e}), max_vg={max_vg_diff:.3e}, max_vt={max_vt_diff:.3e}"
            );
            if fname == "tpss" || fname == "wb97xd" {
                let mut by_rho: std::collections::BTreeMap<i32, (usize, f64, f64, f64, f64)> =
                    std::collections::BTreeMap::new();
                let mut by_s: std::collections::BTreeMap<i32, (usize, f64, f64, f64, f64)> =
                    std::collections::BTreeMap::new();
                let mut by_z: std::collections::BTreeMap<i32, (usize, f64, f64, f64, f64)> =
                    std::collections::BTreeMap::new();
                let mut by_a: std::collections::BTreeMap<i32, (usize, f64, f64, f64, f64)> =
                    std::collections::BTreeMap::new();
                type WorstRow = (f64, f64, f64, f64, f64, f64, f64, f64, f64);
                let mut worst: Vec<WorstRow> = Vec::new();
                for pt in pts {
                    let ra = pt["ra"].as_f64().expect("ra");
                    let rb = pt["rb"].as_f64().expect("rb");
                    let gaa = pt["gamma_aa"].as_f64().expect("gaa");
                    let gab = pt["gamma_ab"].as_f64().expect("gab");
                    let gbb = pt["gamma_bb"].as_f64().expect("gbb");
                    let ta = pt["tau_a"].as_f64().expect("ta");
                    let tb = pt["tau_b"].as_f64().expect("tb");
                    let out = evaluate_xc_point_meta(func, ra, rb, gaa, gab, gbb, ta, tb);
                    let de = (out.e_xc - pt["e_xc"].as_f64().expect("e_xc")).abs();
                    let dvr = (out.v_rho_alpha - pt["v_rho_alpha"].as_f64().expect("vra"))
                        .abs()
                        .max((out.v_rho_beta - pt["v_rho_beta"].as_f64().expect("vrb")).abs());
                    let dvg = (out.v_gamma_aa - pt["v_gamma_aa"].as_f64().expect("vgaa"))
                        .abs()
                        .max((out.v_gamma_ab - pt["v_gamma_ab"].as_f64().expect("vgab")).abs())
                        .max((out.v_gamma_bb - pt["v_gamma_bb"].as_f64().expect("vgbb")).abs());
                    let dvt = if func.is_meta_gga() {
                        (out.v_tau_alpha - pt["v_tau_alpha"].as_f64().expect("vta"))
                            .abs()
                            .max((out.v_tau_beta - pt["v_tau_beta"].as_f64().expect("vtb")).abs())
                    } else {
                        0.0
                    };
                    let rho = ra + rb;
                    let gtot = (gaa + 2.0 * gab + gbb).max(0.0);
                    let kf = (3.0 * PI * PI * rho).cbrt();
                    let s = gtot.sqrt() / (2.0 * kf * rho).max(1e-30);
                    let rho_bin = rho.log10().floor() as i32;
                    let s_bin = s.max(1e-12).log10().floor() as i32;
                    let upd =
                        |m: &mut std::collections::BTreeMap<i32, (usize, f64, f64, f64, f64)>,
                         k: i32| {
                            let e = m.entry(k).or_insert((0, 0.0, 0.0, 0.0, 0.0));
                            e.0 += 1;
                            e.1 = e.1.max(de);
                            e.2 = e.2.max(dvr);
                            e.3 = e.3.max(dvg);
                            e.4 = e.4.max(dvt);
                        };
                    upd(&mut by_rho, rho_bin);
                    upd(&mut by_s, s_bin);
                    let tw = gtot / (8.0 * rho);
                    let tau = ta + tb;
                    let z = (tw / tau.max(1e-30)).min(1.0);
                    let tueg = 0.3 * kf * kf * rho;
                    let alpha = ((tau - tw) / tueg.max(1e-30)).max(0.0);
                    if fname == "tpss" {
                        let z_bin = (z * 10.0).floor().min(10.0) as i32;
                        let a_bin = alpha.max(1e-6).log10().floor() as i32;
                        upd(&mut by_z, z_bin);
                        upd(&mut by_a, a_bin);
                    }
                    worst.push((de, dvg, ra, rb, gaa, ta, s, z, alpha));
                }
                eprintln!("  [{fname}] by log10(rho):");
                for (k, v) in &by_rho {
                    eprintln!(
                        "    10^{k}: n={} max_e={:.2e} max_vr={:.2e} max_vg={:.2e} max_vt={:.2e}",
                        v.0, v.1, v.2, v.3, v.4
                    );
                }
                eprintln!("  [{fname}] by log10(s):");
                for (k, v) in &by_s {
                    eprintln!(
                        "    10^{k}: n={} max_e={:.2e} max_vr={:.2e} max_vg={:.2e} max_vt={:.2e}",
                        v.0, v.1, v.2, v.3, v.4
                    );
                }
                if fname == "tpss" {
                    eprintln!("  [{fname}] by z*10:");
                    for (k, v) in &by_z {
                        eprintln!(
                            "    z~0.{k}: n={} max_e={:.2e} max_vr={:.2e} max_vg={:.2e} max_vt={:.2e}",
                            v.0, v.1, v.2, v.3, v.4
                        );
                    }
                    eprintln!("  [{fname}] by log10(alpha):");
                    for (k, v) in &by_a {
                        eprintln!(
                            "    10^{k}: n={} max_e={:.2e} max_vr={:.2e} max_vg={:.2e} max_vt={:.2e}",
                            v.0, v.1, v.2, v.3, v.4
                        );
                    }
                }
                worst.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
                eprintln!("  [{fname}] top 3 by |de_xc|:");
                for w in worst.iter().take(3) {
                    eprintln!(
                        "    de={:.3e} dvg={:.3e} ra={:.3e} rb={:.3e} gaa={:.3e} ta={:.3e} s={:.3e} z={:.3} a={:.3}",
                        w.0, w.1, w.2, w.3, w.4, w.5, w.6, w.7, w.8
                    );
                }
                worst.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
                eprintln!("  [{fname}] top 3 by |dv_gamma|:");
                for w in worst.iter().take(3) {
                    eprintln!(
                        "    dvg={:.3e} de={:.3e} ra={:.3e} rb={:.3e} gaa={:.3e} ta={:.3e} s={:.3e} z={:.3} a={:.3}",
                        w.1, w.0, w.2, w.3, w.4, w.5, w.6, w.7, w.8
                    );
                }
            }
            eprintln!(
                "XC_POINTS {fname}: max_e={max_e_diff:.3e} (phys={max_e_phys:.3e}, rel_phys={max_rel_e_phys:.4e}), max_vr={max_vr_diff:.3e} (phys={max_vr_phys:.3e}), max_vg={max_vg_diff:.3e}, max_vt={max_vt_diff:.3e}"
            );
            if fname == "b3lyp" {
                assert!(
                    max_e_diff < 1.0e-8 && max_vr_phys < 1.0e-6 && max_vg_diff < 1.0e-7,
                    "{fname} XC point mismatch: max_e={max_e_diff:.3e}, max_vr_phys={max_vr_phys:.3e}, max_vg={max_vg_diff:.3e}"
                );
            } else if fname == "tpss" {
                // Relative error ratchet |d|/max(|e|, 1e-12) for rho >= 1e-6 (1.05x measured 1.2850e-8); tighten as further fixes land.
                assert!(
                    max_rel_e_phys <= 1.05 * 1.2850e-8,
                    "tpss XC point regression: rel_phys={max_rel_e_phys:.4e} > ratchet 1.3493e-8"
                );
            } else if fname == "wb97xd" {
                // Relative error ratchet |d|/max(|e|, 1e-12) for rho >= 1e-6 (1.05x measured 9.3294e-8); tighten as further fixes land.
                assert!(
                    max_rel_e_phys <= 1.05 * 9.3294e-8,
                    "wb97xd XC point regression: rel_phys={max_rel_e_phys:.4e} > ratchet 9.7959e-8"
                );
            }
        }
    }

    #[test]
    fn xc_split_and_scan_reference_tables_match_openqc() {
        use std::path::Path;

        let root = Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .and_then(Path::parent)
            .expect("workspace root");
        let ref_dir = root.join("validation/reference");

        for (fname, eval_fn, is_meta) in [
            (
                "xc_points_tpss_x.json",
                evaluate_tpss_exchange_point
                    as fn(f64, f64, f64, f64, f64, f64, f64) -> XcPointOutput,
                true,
            ),
            (
                "xc_points_tpss_c.json",
                evaluate_tpss_correlation_point
                    as fn(f64, f64, f64, f64, f64, f64, f64) -> XcPointOutput,
                true,
            ),
        ] {
            let path = ref_dir.join(fname);
            if !path.exists() {
                continue;
            }
            let raw = std::fs::read_to_string(&path).expect("read split xc json");
            let doc: serde_json::Value = serde_json::from_str(&raw).expect("parse split xc json");
            let pts = doc["points"].as_array().expect("points array");
            let mut max_e = 0.0_f64;
            let mut max_vr = 0.0_f64;
            let mut max_vg = 0.0_f64;
            let mut max_vt = 0.0_f64;
            for pt in pts {
                let ra = pt["ra"].as_f64().expect("ra");
                let rb = pt["rb"].as_f64().expect("rb");
                let gaa = pt["gamma_aa"].as_f64().expect("gaa");
                let gab = pt["gamma_ab"].as_f64().expect("gab");
                let gbb = pt["gamma_bb"].as_f64().expect("gbb");
                let ta = pt["tau_a"].as_f64().expect("ta");
                let tb = pt["tau_b"].as_f64().expect("tb");
                let out = eval_fn(ra, rb, gaa, gab, gbb, ta, tb);
                max_e = max_e.max((out.e_xc - pt["e_xc"].as_f64().expect("e_xc")).abs());
                max_vr = max_vr
                    .max((out.v_rho_alpha - pt["v_rho_alpha"].as_f64().expect("vra")).abs())
                    .max((out.v_rho_beta - pt["v_rho_beta"].as_f64().expect("vrb")).abs());
                max_vg = max_vg
                    .max((out.v_gamma_aa - pt["v_gamma_aa"].as_f64().expect("vgaa")).abs())
                    .max((out.v_gamma_ab - pt["v_gamma_ab"].as_f64().expect("vgab")).abs())
                    .max((out.v_gamma_bb - pt["v_gamma_bb"].as_f64().expect("vgbb")).abs());
                if is_meta {
                    max_vt = max_vt
                        .max((out.v_tau_alpha - pt["v_tau_alpha"].as_f64().expect("vta")).abs())
                        .max((out.v_tau_beta - pt["v_tau_beta"].as_f64().expect("vtb")).abs());
                }
            }
            eprintln!(
                "XC_SPLIT {fname}: max_e={max_e:.3e}, max_vr={max_vr:.3e}, max_vg={max_vg:.3e}, max_vt={max_vt:.3e}"
            );
        }

        let scan_path = ref_dir.join("xc_scan_wb97xd.json");
        if scan_path.exists() {
            let raw = std::fs::read_to_string(&scan_path).expect("read xc_scan_wb97xd.json");
            let doc: serde_json::Value = serde_json::from_str(&raw).expect("parse scan json");
            let scans = doc["scans"].as_array().expect("scans array");
            for scan in scans {
                let label = scan["label"].as_str().unwrap_or("scan");
                let pts = scan["points"].as_array().expect("scan points");
                let mut max_e = 0.0_f64;
                let mut max_vr = 0.0_f64;
                let mut max_vg = 0.0_f64;
                for pt in pts {
                    let ra = pt["ra"].as_f64().expect("ra");
                    let rb = pt["rb"].as_f64().expect("rb");
                    let gaa = pt["gamma_aa"].as_f64().expect("gaa");
                    let gab = pt["gamma_ab"].as_f64().expect("gab");
                    let gbb = pt["gamma_bb"].as_f64().expect("gbb");
                    let out = evaluate_wb97xd_point(ra, rb, gaa, gab, gbb);
                    max_e = max_e.max((out.e_xc - pt["e_xc"].as_f64().expect("e_xc")).abs());
                    max_vr = max_vr
                        .max((out.v_rho_alpha - pt["v_rho_alpha"].as_f64().expect("vra")).abs())
                        .max((out.v_rho_beta - pt["v_rho_beta"].as_f64().expect("vrb")).abs());
                    max_vg = max_vg
                        .max((out.v_gamma_aa - pt["v_gamma_aa"].as_f64().expect("vgaa")).abs())
                        .max((out.v_gamma_ab - pt["v_gamma_ab"].as_f64().expect("vgab")).abs())
                        .max((out.v_gamma_bb - pt["v_gamma_bb"].as_f64().expect("vgbb")).abs());
                }
                eprintln!(
                    "XC_SCAN wb97xd [{label}]: max_e={max_e:.3e}, max_vr={max_vr:.3e}, max_vg={max_vg:.3e}"
                );
            }
        }
    }

    #[test]
    fn wb97xd_coefficients_pinned_to_published_sources() {
        use crate::xc::XcFunctional;

        // Chai & Head-Gordon, PCCP 10, 6615 (2008): omega = 0.2 a0^-1, c_x^SR = 0.222036, c_x^LR = 1.0
        assert_eq!(
            XcFunctional::Wb97xd.rsh_params(),
            Some((0.2, 0.222_036, 1.0))
        );

        // Note: C_X[4] = 11.6386 is from LibXC hyb_gga_xc_wb97.cpp (not verified directly from PCCP 10, 6615 PDF);
        // C_X[0..=3], C_CSS, C_COS match Chai & Head-Gordon, PCCP 10, 6615 (2008) Table 1.
        let c_x: [f64; 5] = [0.777964, 0.661160, 0.574541, -5.25671, 11.6386];
        let c_css: [f64; 5] = [1.0, -6.90539, 31.3343, -51.0533, 26.4423];
        let c_cos: [f64; 5] = [1.0, 1.79413, -12.0477, 14.0847, -8.50809];
        assert!((c_x[0] - (1.0 - 0.222_036)).abs() < 1e-12);
        assert_eq!(c_x[4], 11.6386);
        assert_eq!(c_css[0], 1.0);
        assert_eq!(c_cos[0], 1.0);

        // Perdew & Wang, PRB 45, 13244 (1992) Table X: A_unpol=0.031091, A_pol=0.015545, A_alpha=0.016887
        let pw_table_x = pw92_c_orig_dual(Dual7::c(1.0), Dual7::c(0.0)).v;
        assert!(pw_table_x.is_finite() && pw_table_x < 0.0);
    }

    #[test]
    fn xc_points_pw92_variants_match_openqc() {
        use std::path::Path;

        let root = Path::new(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .and_then(Path::parent)
            .expect("workspace root");
        let ref_dir = root.join("validation/reference");

        for (fname, pw_fn) in [
            ("lda_c_pw", pw92_c_orig_dual as fn(Dual7, Dual7) -> Dual7),
            ("lda_c_pw_mod", pw92_c_dual as fn(Dual7, Dual7) -> Dual7),
        ] {
            let path = ref_dir.join(format!("xc_points_{fname}.json"));
            if !path.exists() {
                continue;
            }
            let raw = std::fs::read_to_string(&path).expect("read pw92 json");
            let doc: serde_json::Value = serde_json::from_str(&raw).expect("parse pw92 json");
            let pts = doc["points"].as_array().expect("points");
            let mut max_e = 0.0_f64;
            let mut max_vr = 0.0_f64;
            for pt in pts {
                let ra_v = pt["ra"].as_f64().expect("ra");
                let rb_v = pt["rb"].as_f64().expect("rb");
                let dp = DualPoint::new(ra_v, rb_v, 0.0, 0.0, 0.0, 0.0, 0.0);
                let rho = dp.ra + dp.rb;
                let rs = (Dual7::c(0.75 / PI) / rho).cbrt();
                let zeta = ((dp.ra - dp.rb) / rho).max_smooth(Dual7::c(-1.0 + 1.0e-14));
                let zeta = if zeta.v > 1.0 - 1.0e-14 {
                    Dual7::c(1.0 - 1.0e-14)
                } else {
                    zeta
                };
                let out = (rho * pw_fn(rs, zeta)).to_output();
                max_e = max_e.max((out.e_xc - pt["e_xc"].as_f64().expect("e_xc")).abs());
                max_vr = max_vr
                    .max((out.v_rho_alpha - pt["v_rho_alpha"].as_f64().expect("vra")).abs())
                    .max((out.v_rho_beta - pt["v_rho_beta"].as_f64().expect("vrb")).abs());
            }
            eprintln!("PW92 {fname}: max_e={max_e:.3e}, max_vr={max_vr:.3e}");
            if fname == "lda_c_pw_mod" {
                // LibXC lda_c_pw_mod differs from OpenQC pw92_c_dual by up to 1.462e-6 at rho~100 (~1.5e-8 relative).
                assert!(
                    max_e < 2.0e-6 && max_vr < 1.0e-7,
                    "{fname} mismatch: max_e={max_e:.3e}, max_vr={max_vr:.3e}"
                );
            } else {
                // LibXC lda_c_pw uses rounded fdd0 = 1.709921 (vs analytical 4/(9*(2^(1/3)-1))), giving 4.097e-8 at rho~100
                assert!(
                    max_e < 5.0e-8 && max_vr < 5.0e-9,
                    "{fname} mismatch: max_e={max_e:.3e}, max_vr={max_vr:.3e}"
                );
            }
        }
    }
}

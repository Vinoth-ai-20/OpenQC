//! Pure-Rust analytical Boys function $F_m(T) = \int_0^1 t^{2m} e^{-T t^2}\,dt$.

/// Threshold switching between cancellation-free downward series/recurrence and asymptotic upward recurrence.
/// At $T = 36.0$, $\operatorname{erfc}(\sqrt{T}) = \operatorname{erfc}(6) \approx 2.15 \times 10^{-17} < \epsilon_{\text{mach}}$.
const ASYMPTOTIC_T_THRESHOLD: f64 = 36.0;

/// Compute $F_0(T), F_1(T), \dots, F_{m_{\max}}(T)$ into `out[..=m_max]` to IEEE-754 FP64 precision.
pub fn boys_array(m_max: usize, t: f64, out: &mut [f64]) {
    debug_assert!(out.len() > m_max);
    debug_assert!(t >= 0.0);

    if t < 1.0e-14 {
        for (m, slot) in out.iter_mut().take(m_max + 1).enumerate() {
            // Two-term Taylor expansion at T -> 0
            let denom = (2 * m + 1) as f64;
            let denom2 = (2 * m + 3) as f64;
            *slot = 1.0 / denom - t / denom2;
        }
        return;
    }

    if t >= ASYMPTOTIC_T_THRESHOLD {
        // Exact F_0(T) = 0.5 * sqrt(pi / T) within < 1e-16 since erfc(sqrt(T)) < eps_mach
        out[0] = 0.5 * (std::f64::consts::PI / t).sqrt();
        let exp_neg_t = (-t).exp();
        let inv_2t = 0.5 / t;
        for m in 0..m_max {
            out[m + 1] = ((2 * m + 1) as f64 * out[m] - exp_neg_t) * inv_2t;
        }
        return;
    }

    // Cancellation-free positive series for F_{m_max}(T), followed by downward recurrence.
    let exp_neg_t = (-t).exp();
    let two_t = 2.0 * t;
    let mut denom = (2 * m_max + 1) as f64;
    let mut term = exp_neg_t / denom;
    let mut sum = term;
    for _ in 0..200 {
        denom += 2.0;
        term *= two_t / denom;
        sum += term;
        if term <= sum * 1.0e-16 {
            break;
        }
    }
    out[m_max] = sum;

    for m in (0..m_max).rev() {
        out[m] = (two_t * out[m + 1] + exp_neg_t) / (2 * m + 1) as f64;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn boys_matches_exact_values() {
        let mut f = [0.0; 8];
        boys_array(7, 0.0, &mut f);
        for (m, &val) in f.iter().enumerate() {
            assert!((val - 1.0 / (2 * m + 1) as f64).abs() < 1e-15);
        }

        // At T = 1.0: F_0(1) = sqrt(pi)/2 * erf(1) = 0.746824132812427025...
        boys_array(5, 1.0, &mut f);
        let ref_f0_1 = 0.746_824_132_812_427;
        assert!((f[0] - ref_f0_1).abs() < 1e-15);
        // Check recurrence consistency: (2m+1)F_m + 2T F_{m+1}? Wait: (2m+1)F_m - 2T F_{m+1} = e^-T
        let e1 = (-1.0_f64).exp();
        for m in 0..5 {
            let lhs = (2 * m + 1) as f64 * f[m] - 2.0 * f[m + 1];
            assert!((lhs - e1).abs() < 1e-15);
        }

        // Crossover continuity around T = 36.0
        let mut f_lo = [0.0; 6];
        let mut f_hi = [0.0; 6];
        boys_array(5, 35.999_999, &mut f_lo);
        boys_array(5, 36.000_001, &mut f_hi);
        for m in 0..=5 {
            assert!((f_lo[m] - f_hi[m]).abs() < 1e-7);
        }
    }
}

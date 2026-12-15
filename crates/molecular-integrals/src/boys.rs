//! Pure-Rust analytical Boys function $F_m(T) = \int_0^1 t^{2m} e^{-T t^2}\,dt$.

use std::sync::OnceLock;

/// Threshold switching between tabulated Taylor + downward recurrence and asymptotic upward recurrence.
/// At $T = 36.0$, $\operatorname{erfc}(\sqrt{T}) = \operatorname{erfc}(6) \approx 2.15 \times 10^{-17} < \epsilon_{\text{mach}}$.
const ASYMPTOTIC_T_THRESHOLD: f64 = 36.0;
const TABLE_STEP_INV: f64 = 16.0; // delta_T = 1/16 = 0.0625, max |delta| = 0.03125
const TABLE_STEP: f64 = 0.0625;
const TABLE_POINTS: usize = 577; // 0..=36.0
const TABLE_COLS: usize = 21; // m up to 14 + 6 Taylor terms

fn exact_series_downward(m_max: usize, t: f64, out: &mut [f64]) {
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

fn boys_table() -> &'static [f64] {
    static TABLE: OnceLock<Vec<f64>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let mut tbl = vec![0.0_f64; TABLE_POINTS * TABLE_COLS];
        let mut row = [0.0_f64; TABLE_COLS];
        for k in 0..TABLE_POINTS {
            let t = (k as f64) * TABLE_STEP;
            if t == 0.0 {
                for (m, slot) in row.iter_mut().enumerate() {
                    *slot = 1.0 / (2 * m + 1) as f64;
                }
            } else {
                exact_series_downward(TABLE_COLS - 1, t, &mut row);
            }
            tbl[k * TABLE_COLS..(k + 1) * TABLE_COLS].copy_from_slice(&row);
        }
        tbl
    })
}

/// Fast scalar $F_0(T)$ using tabulated 6th-order Taylor interpolation or asymptotic form.
#[inline]
pub fn boys0(t: f64) -> f64 {
    if t < 1.0e-14 {
        return 1.0 - t / 3.0;
    }
    if t >= ASYMPTOTIC_T_THRESHOLD {
        return 0.5 * (std::f64::consts::PI / t).sqrt();
    }
    let idx = (t * TABLE_STEP_INV + 0.5) as usize;
    let tk = (idx as f64) * TABLE_STEP;
    let d = tk - t; // -delta
    let tbl = boys_table();
    let base = idx * TABLE_COLS;
    let r = &tbl[base..base + 7];
    r[0] + d
        * (r[1]
            + d * (0.5 * r[2]
                + d * ((1.0 / 6.0) * r[3]
                    + d * ((1.0 / 24.0) * r[4]
                        + d * ((1.0 / 120.0) * r[5] + d * ((1.0 / 720.0) * r[6]))))))
}

/// Compute $F_0(T), F_1(T), \dots, F_{m_{\max}}(T)$ into `out[..=m_max]` to $< 10^{-14}$ relative
/// precision via tabulated Taylor interpolation, downward recurrence, and asymptotic upward recurrence.
pub fn boys_array(m_max: usize, t: f64, out: &mut [f64]) {
    debug_assert!(out.len() > m_max);
    debug_assert!(t >= 0.0);

    if t < 1.0e-14 {
        for (m, slot) in out.iter_mut().take(m_max + 1).enumerate() {
            let denom = (2 * m + 1) as f64;
            let denom2 = (2 * m + 3) as f64;
            *slot = 1.0 / denom - t / denom2;
        }
        return;
    }

    if t >= ASYMPTOTIC_T_THRESHOLD {
        out[0] = 0.5 * (std::f64::consts::PI / t).sqrt();
        let exp_neg_t = (-t).exp();
        let inv_2t = 0.5 / t;
        for m in 0..m_max {
            out[m + 1] = ((2 * m + 1) as f64 * out[m] - exp_neg_t) * inv_2t;
        }
        return;
    }

    if m_max + 6 < TABLE_COLS {
        let idx = (t * TABLE_STEP_INV + 0.5) as usize;
        let tk = (idx as f64) * TABLE_STEP;
        let d = tk - t;
        let tbl = boys_table();
        let r = &tbl[idx * TABLE_COLS + m_max..idx * TABLE_COLS + m_max + 7];
        out[m_max] = r[0]
            + d * (r[1]
                + d * (0.5 * r[2]
                    + d * ((1.0 / 6.0) * r[3]
                        + d * ((1.0 / 24.0) * r[4]
                            + d * ((1.0 / 120.0) * r[5] + d * ((1.0 / 720.0) * r[6]))))));
        if m_max > 0 {
            let exp_neg_t = (-t).exp();
            let two_t = 2.0 * t;
            for m in (0..m_max).rev() {
                out[m] = (two_t * out[m + 1] + exp_neg_t) / (2 * m + 1) as f64;
            }
        }
        return;
    }

    exact_series_downward(m_max, t, out);
}

#[cfg(test)]
pub fn boys_array_ref(m_max: usize, t: f64, out: &mut [f64]) {
    if t < 1.0e-14 {
        for (m, slot) in out.iter_mut().take(m_max + 1).enumerate() {
            let denom = (2 * m + 1) as f64;
            let denom2 = (2 * m + 3) as f64;
            *slot = 1.0 / denom - t / denom2;
        }
        return;
    }
    if t >= ASYMPTOTIC_T_THRESHOLD {
        out[0] = 0.5 * (std::f64::consts::PI / t).sqrt();
        let exp_neg_t = (-t).exp();
        let inv_2t = 0.5 / t;
        for m in 0..m_max {
            out[m + 1] = ((2 * m + 1) as f64 * out[m] - exp_neg_t) * inv_2t;
        }
        return;
    }
    exact_series_downward(m_max, t, out);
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

    #[test]
    fn boys_matches_reference_across_full_range() {
        let mut t_vals = vec![0.0, 1.0e-16, 1.0e-14, 1.0e-12, 1.0e-8, 1.0e-4];
        for i in 1..=360 {
            t_vals.push(i as f64 * 0.1 - 0.013);
            t_vals.push(i as f64 * 0.1 + 0.029);
        }
        t_vals.extend([35.999999, 36.0, 36.000001, 50.0, 100.0, 500.0, 2000.0]);
        let mut out_new = [0.0; 15];
        let mut out_ref = [0.0; 15];
        for &t in &t_vals {
            boys_array(14, t, &mut out_new);
            boys_array_ref(14, t, &mut out_ref);
            let f0_scalar = boys0(t);
            let rel0 = (f0_scalar - out_ref[0]).abs() / out_ref[0].abs().max(1.0e-30);
            assert!(rel0 <= 1.0e-14, "boys0 t={t}: rel={rel0:.3e}");
            for m in 0..=14 {
                let rel = (out_new[m] - out_ref[m]).abs() / out_ref[m].abs().max(1.0e-30);
                assert!(
                    rel <= 1.0e-14,
                    "boys_array t={t}, m={m}: new={}, ref={}, rel={rel:.3e}",
                    out_new[m],
                    out_ref[m]
                );
            }
        }
    }
}

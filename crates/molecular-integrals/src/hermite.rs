//! McMurchie-Davidson Hermite Gaussian expansion coefficients $E_t^{i,j}$
//! and auxiliary Coulomb integrals $R_{t,u,v}^m(p, \mathbf{PC})$.

use crate::boys::boys_array;

/// Compute 1D Hermite expansion coefficients $E_t^{i,j}$ for $0 \le i \le l_a$, $0 \le j \le l_b$,
/// $0 \le t \le i + j$, returning a flat array indexed as `e[(i * stride_j + j) * stride_t + t]`.
///
/// Here $p = \alpha_a + \alpha_b$, $P_x = (\alpha_a A_x + \alpha_b B_x) / p$,
/// $PA = P_x - A_x$, $PB = P_x - B_x$, and $q_x = \frac{\alpha_a \alpha_b}{p}(A_x - B_x)^2$ is handled externally via $\exp(-q_x)$.
#[must_use]
pub fn hermite_e_1d(
    la: usize,
    lb: usize,
    alpha_a: f64,
    alpha_b: f64,
    ax: f64,
    bx: f64,
) -> HermiteE1D {
    let mut data = Vec::new();
    let (stride_j, stride_t) = hermite_e_1d_into(la, lb, alpha_a, alpha_b, ax, bx, &mut data);
    HermiteE1D {
        stride_j,
        stride_t,
        data,
    }
}

/// Compute 1D Hermite expansion coefficients into a reusable buffer `data`,
/// returning `(stride_j, stride_t)`.
pub fn hermite_e_1d_into(
    la: usize,
    lb: usize,
    alpha_a: f64,
    alpha_b: f64,
    ax: f64,
    bx: f64,
    data: &mut Vec<f64>,
) -> (usize, usize) {
    let p = alpha_a + alpha_b;
    let inv_2p = 0.5 / p;
    let px = (alpha_a * ax + alpha_b * bx) / p;
    let pa = px - ax;
    let pb = px - bx;
    let ab = ax - bx;
    let mu = alpha_a * alpha_b / p;

    let stride_t = la + lb + 1;
    let stride_j = lb + 1;
    let needed = (la + 1) * stride_j * stride_t;
    data.clear();
    data.resize(needed, 0.0);

    let idx = |i: usize, j: usize, t: usize| (i * stride_j + j) * stride_t + t;
    data[idx(0, 0, 0)] = (-mu * ab * ab).exp();

    // Build i along j=0
    for i in 0..la {
        for t in 0..=(i + 1) {
            let mut val = pa * data[idx(i, 0, t)];
            if t > 0 {
                val += inv_2p * data[idx(i, 0, t - 1)];
            }
            if t < i {
                val += ((t + 1) as f64) * data[idx(i, 0, t + 1)];
            }
            data[idx(i + 1, 0, t)] = val;
        }
    }

    // Build j for all i
    for j in 0..lb {
        for i in 0..=la {
            for t in 0..=(i + j + 1) {
                let mut val = pb * data[idx(i, j, t)];
                if t > 0 {
                    val += inv_2p * data[idx(i, j, t - 1)];
                }
                if t < i + j {
                    val += ((t + 1) as f64) * data[idx(i, j, t + 1)];
                }
                data[idx(i, j + 1, t)] = val;
            }
        }
    }

    (stride_j, stride_t)
}

/// Packed table of 1D Hermite expansion coefficients $E_t^{i,j}$.
#[derive(Debug, Clone)]
pub struct HermiteE1D {
    stride_j: usize,
    stride_t: usize,
    data: Vec<f64>,
}

impl HermiteE1D {
    #[inline]
    #[must_use]
    pub fn get(&self, i: usize, j: usize, t: usize) -> f64 {
        self.data[(i * self.stride_j + j) * self.stride_t + t]
    }
}

/// Reusable scratch buffers for [`HermiteCoulombTable`] evaluation.
#[derive(Debug, Default, Clone)]
pub struct HermiteRScratch {
    table: Vec<f64>,
    f_vals: Vec<f64>,
    pub r0: Vec<f64>,
}

/// Evaluate McMurchie-Davidson Coulomb auxiliary tensor $R_{t,u,v}^0(p, \mathbf{PC})$
/// for all $t + u + v \le l_{\max}$.
pub struct HermiteCoulombTable {
    dim: usize,
    data: Vec<f64>,
}

impl HermiteCoulombTable {
    /// Compute $R_{t,u,v}^0$ up to total order `l_max`.
    #[must_use]
    pub fn compute(l_max: usize, p: f64, pc: [f64; 3]) -> Self {
        let mut scratch = HermiteRScratch::default();
        let dim = Self::compute_scaled_into(l_max, p, pc, 1.0, &mut scratch);
        Self {
            dim,
            data: scratch.r0,
        }
    }

    /// Compute long-range erf-attenuated $\text{erf}(\omega r_{12})/r_{12}$ auxiliary tensor
    /// using modified exponent $p_{\text{eff}} = \frac{p \omega^2}{p + \omega^2}$ and scaling $\sqrt{\omega^2/(p + \omega^2)}$.
    #[must_use]
    pub fn compute_erf_attenuated(l_max: usize, p: f64, pc: [f64; 3], omega: f64) -> Self {
        let mut scratch = HermiteRScratch::default();
        let dim = Self::compute_erf_attenuated_into(l_max, p, pc, omega, &mut scratch);
        Self {
            dim,
            data: scratch.r0,
        }
    }

    /// Compute $R_{t,u,v}^0$ into `scratch.r0`, returning `dim = l_max + 1`.
    pub fn compute_into(
        l_max: usize,
        p: f64,
        pc: [f64; 3],
        scratch: &mut HermiteRScratch,
    ) -> usize {
        Self::compute_scaled_into(l_max, p, pc, 1.0, scratch)
    }

    /// Compute erf-attenuated $R_{t,u,v}^0$ into `scratch.r0`, returning `dim = l_max + 1`.
    pub fn compute_erf_attenuated_into(
        l_max: usize,
        p: f64,
        pc: [f64; 3],
        omega: f64,
        scratch: &mut HermiteRScratch,
    ) -> usize {
        if omega <= 0.0 {
            let dim = l_max + 1;
            scratch.r0.clear();
            scratch.r0.resize(dim * dim * dim, 0.0);
            return dim;
        }
        let w2 = omega * omega;
        let denom = p + w2;
        let p_eff = p * w2 / denom;
        let scale = (w2 / denom).sqrt();
        Self::compute_scaled_into(l_max, p_eff, pc, scale, scratch)
    }

    fn compute_scaled_into(
        l_max: usize,
        p: f64,
        pc: [f64; 3],
        scale: f64,
        scratch: &mut HermiteRScratch,
    ) -> usize {
        let dim = l_max + 1;
        let r0_len = dim * dim * dim;
        if scratch.r0.len() < r0_len {
            scratch.r0.resize(r0_len, 0.0);
        }

        let r2 = pc[0] * pc[0] + pc[1] * pc[1] + pc[2] * pc[2];
        if l_max <= 3 {
            let mut f = [0.0_f64; 4];
            boys_array(l_max, p * r2, &mut f[..=l_max]);
            let a = -2.0 * p;
            let s0 = scale * f[0];
            if l_max == 0 {
                scratch.r0[0] = s0;
                return 1;
            }
            let s1 = scale * a * f[1];
            let x = pc[0];
            let y = pc[1];
            let z = pc[2];
            if l_max == 1 {
                // dim = 2: idx = (t * 2 + u) * 2 + v
                let r = &mut scratch.r0;
                r[0] = s0;
                r[1] = z * s1;
                r[2] = y * s1;
                r[4] = x * s1;
                return 2;
            }
            let s2 = scale * a * a * f[2];
            let xx = x * x;
            let yy = y * y;
            let zz = z * z;
            if l_max == 2 {
                // dim = 3: idx = (t * 3 + u) * 3 + v
                let r = &mut scratch.r0;
                r[0] = s0;
                r[1] = z * s1;
                r[2] = zz * s2 + s1;
                r[3] = y * s1;
                r[4] = y * z * s2;
                r[6] = yy * s2 + s1;
                r[9] = x * s1;
                r[10] = x * z * s2;
                r[12] = x * y * s2;
                r[18] = xx * s2 + s1;
                return 3;
            }
            // l_max == 3, dim = 4: idx = (t * 4 + u) * 4 + v
            let s3 = scale * a * a * a * f[3];
            let xx_s3_s2 = xx * s3 + s2;
            let yy_s3_s2 = yy * s3 + s2;
            let zz_s3_s2 = zz * s3 + s2;
            let r = &mut scratch.r0;
            r[0] = s0;
            r[1] = z * s1;
            r[2] = zz * s2 + s1;
            r[3] = z * zz_s3_s2 + 2.0 * z * s2;
            r[4] = y * s1;
            r[5] = y * z * s2;
            r[6] = y * zz_s3_s2;
            r[8] = yy * s2 + s1;
            r[9] = z * yy_s3_s2;
            r[12] = y * yy_s3_s2 + 2.0 * y * s2;
            r[16] = x * s1;
            r[17] = x * z * s2;
            r[18] = x * zz_s3_s2;
            r[20] = x * y * s2;
            r[21] = x * y * z * s3;
            r[24] = x * yy_s3_s2;
            r[32] = xx * s2 + s1;
            r[33] = z * xx_s3_s2;
            r[36] = y * xx_s3_s2;
            r[48] = x * xx_s3_s2 + 2.0 * x * s2;
            return 4;
        }

        let stride_m = 1;
        let stride_v = dim * stride_m;
        let stride_u = dim * stride_v;
        let stride_t = dim * stride_u;
        let table_len = dim * stride_t;
        if scratch.table.len() < table_len {
            scratch.table.resize(table_len, 0.0);
        }
        let table = &mut scratch.table;

        let idx =
            |t: usize, u: usize, v: usize, m: usize| t * stride_t + u * stride_u + v * stride_v + m;

        if scratch.f_vals.len() < dim {
            scratch.f_vals.resize(dim, 0.0);
        }
        boys_array(l_max, p * r2, &mut scratch.f_vals[..dim]);

        let mut neg_2p_pow = scale;
        for m in 0..=l_max {
            table[idx(0, 0, 0, m)] = neg_2p_pow * scratch.f_vals[m];
            neg_2p_pow *= -2.0 * p;
        }

        // Recurrence in t, u, v up to t + u + v + m <= l_max
        for t in 0..=l_max {
            for u in 0..=(l_max - t) {
                for v in 0..=(l_max - t - u) {
                    if t == 0 && u == 0 && v == 0 {
                        continue;
                    }
                    let max_m = l_max - (t + u + v);
                    for m in 0..=max_m {
                        let val = if t > 0 {
                            let base = pc[0] * table[idx(t - 1, u, v, m + 1)];
                            if t > 1 {
                                base + ((t - 1) as f64) * table[idx(t - 2, u, v, m + 1)]
                            } else {
                                base
                            }
                        } else if u > 0 {
                            let base = pc[1] * table[idx(t, u - 1, v, m + 1)];
                            if u > 1 {
                                base + ((u - 1) as f64) * table[idx(t, u - 2, v, m + 1)]
                            } else {
                                base
                            }
                        } else {
                            let base = pc[2] * table[idx(t, u, v - 1, m + 1)];
                            if v > 1 {
                                base + ((v - 1) as f64) * table[idx(t, u, v - 2, m + 1)]
                            } else {
                                base
                            }
                        };
                        table[idx(t, u, v, m)] = val;
                    }
                }
            }
        }

        // Compact only m=0 slice for fast lookups
        for t in 0..=l_max {
            for u in 0..=(l_max - t) {
                for v in 0..=(l_max - t - u) {
                    scratch.r0[(t * dim + u) * dim + v] = table[idx(t, u, v, 0)];
                }
            }
        }
        dim
    }

    #[inline]
    #[must_use]
    pub fn get(&self, t: usize, u: usize, v: usize) -> f64 {
        self.data[(t * self.dim + u) * self.dim + v]
    }
}

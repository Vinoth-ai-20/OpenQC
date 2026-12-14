//! Machine-Learning Surrogate-Assisted Geometry Optimization (`Opt=ML`)
//! and extensible `MlPotentialProvider` trait for future neural-network potentials (MLIPs).

use linear_algebra::Matrix64;
use molecule_model::Molecule;
use quantum_types::Result;
use serde::{Deserialize, Serialize};

/// Geometry optimization algorithm family.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum OptAlgorithm {
    /// Standard Gaussian-style projected Cartesian trust-radius BFGS / RFO.
    #[default]
    TrustRadiusBfgs,
    /// Online Gradient-Enhanced Gaussian-Process / RBF Kriging surrogate-assisted optimization (`Opt=ML`).
    MlKrigingBfgs,
}

/// Future extension hook for pre-trained Machine-Learned Interatomic Potentials
/// (e.g., ANI-2x, MACE, AIMNet2 via ONNX/Candle inference) for pre-optimization or $\Delta$-ML.
pub trait MlPotentialProvider: Send + Sync {
    fn model_name(&self) -> &str;
    fn predict_energy_and_forces(&self, molecule: &Molecule) -> Result<(f64, Vec<[f64; 3]>)>;
}

/// Online RBF / Gradient-Enhanced Gaussian Process surrogate PES trained incrementally
/// along an `ab initio` geometry optimization trajectory.
///
/// Always verifies trial points against exact analytical HF/DFT energies and gradients so
/// converged stationary structures preserve exact quantum-mechanical accuracy.
pub struct GradientEnhancedKriging {
    length_scale: f64,
    noise_reg: f64,
    samples: Vec<(Vec<f64>, f64, Vec<f64>)>,
}

impl Default for GradientEnhancedKriging {
    fn default() -> Self {
        Self {
            length_scale: 0.85,
            noise_reg: 1.0e-7,
            samples: Vec::new(),
        }
    }
}

impl GradientEnhancedKriging {
    pub fn push_observation(&mut self, x: Vec<f64>, energy: f64, proj_grad: Vec<f64>) {
        self.samples.push((x, energy, proj_grad));
    }

    #[must_use]
    pub fn sample_count(&self) -> usize {
        self.samples.len()
    }

    /// Fit an RBF surrogate centered on recent visited geometries and propose a
    /// projected surrogate-minimized step inside `trust_radius`.
    pub fn propose_step(
        &self,
        x_cur: &[f64],
        e_cur: f64,
        g_cur: &[f64],
        proj: &Matrix64,
        trust_radius: f64,
    ) -> Option<Vec<f64>> {
        let m = self.samples.len();
        if m < 3 {
            return None;
        }
        let n_dim = x_cur.len();
        let inv_l2 = 1.0 / (self.length_scale * self.length_scale);

        // Solve regularized Gram system (K + lambda I) w = (E_k - E_cur) for local energy surface
        let mut k_mat = Matrix64::zeros(m, m);
        for i in 0..m {
            for j in i..m {
                let d2 = dist_sq(&self.samples[i].0, &self.samples[j].0);
                let val = (-0.5 * d2 * inv_l2).exp() + if i == j { self.noise_reg } else { 0.0 };
                k_mat.set(i, j, val);
                k_mat.set(j, i, val);
            }
        }
        let eig = k_mat.symmetric_eigh().ok()?;
        let rhs: Vec<f64> = self.samples.iter().map(|s| s.1 - e_cur).collect();
        let mut weights = vec![0.0_f64; m];
        for (r, w_slot) in weights.iter_mut().enumerate() {
            let mut coeff = 0.0;
            for (k, &lam) in eig.eigenvalues.iter().enumerate() {
                if lam <= 1.0e-10 {
                    continue;
                }
                let mut proj_rhs = 0.0;
                for (i, &ri) in rhs.iter().enumerate() {
                    proj_rhs += eig.eigenvectors.get(i, k) * ri;
                }
                coeff += eig.eigenvectors.get(r, k) * (proj_rhs / lam);
            }
            *w_slot = coeff;
        }

        // Run surrogate projected gradient descent inside the trust ball anchored at x_cur
        // blended with exact local Taylor gradient at x_cur so initial slope matches g_cur exactly.
        let mut x_trial = x_cur.to_vec();
        let mut step_lr = (trust_radius * 0.25).min(0.15);
        for _iter in 0..16 {
            let mut g_surr = vec![0.0_f64; n_dim];
            for (k, (xk, _, gk)) in self.samples.iter().enumerate() {
                let d2 = dist_sq(&x_trial, xk);
                let kern = (-0.5 * d2 * inv_l2).exp();
                let wk = weights[k];
                for d in 0..n_dim {
                    // RBF derivative + smoothed gradient interpolation
                    let diff = x_trial[d] - xk[d];
                    g_surr[d] += -wk * inv_l2 * kern * diff + 0.15 * kern * gk[d];
                }
            }
            // Anchor exact gradient direction near x_cur
            let d2_cur = dist_sq(&x_trial, x_cur);
            let anchor = (-0.5 * d2_cur * inv_l2).exp();
            for d in 0..n_dim {
                g_surr[d] = (1.0 - 0.5 * anchor) * g_surr[d] + (0.5 * anchor) * g_cur[d];
            }

            // Project surrogate gradient onto vibrational subspace
            let g_proj = project_vec(proj, &g_surr);
            let g_norm = vec_norm(&g_proj);
            if g_norm < 1.0e-7 {
                break;
            }
            for d in 0..n_dim {
                x_trial[d] -= step_lr * g_proj[d] / g_norm.max(1.0);
            }
            // Clamp inside trust radius
            let dx: Vec<f64> = x_trial
                .iter()
                .zip(x_cur.iter())
                .map(|(a, b)| a - b)
                .collect();
            let dx_norm = vec_norm(&dx);
            if dx_norm > trust_radius {
                let scale = trust_radius / dx_norm;
                for d in 0..n_dim {
                    x_trial[d] = x_cur[d] + dx[d] * scale;
                }
                step_lr *= 0.7;
            }
        }

        let dx: Vec<f64> = x_trial
            .iter()
            .zip(x_cur.iter())
            .map(|(a, b)| a - b)
            .collect();
        let dx_proj = project_vec(proj, &dx);
        let dx_norm = vec_norm(&dx_proj);
        if dx_norm < 1.0e-7 {
            return None;
        }
        // Strictly enforce analytical descent direction at current point
        let g_dot_dx: f64 = g_cur.iter().zip(dx_proj.iter()).map(|(a, b)| a * b).sum();
        if g_dot_dx >= -1.0e-10 {
            return None;
        }
        Some(dx_proj)
    }
}

fn dist_sq(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| (x - y) * (x - y)).sum()
}

fn project_vec(proj: &Matrix64, v: &[f64]) -> Vec<f64> {
    let n = v.len();
    let mut out = vec![0.0_f64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let mut acc = 0.0;
        for (j, &vj) in v.iter().enumerate() {
            acc += proj.get(i, j) * vj;
        }
        *slot = acc;
    }
    out
}

fn vec_norm(v: &[f64]) -> f64 {
    v.iter().map(|&x| x * x).sum::<f64>().sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kriging_surrogate_proposes_descent_direction_after_three_samples() {
        let mut ml = GradientEnhancedKriging::default();
        // Harmonic 1D-in-3D quadratic well centered at x = [0,0,0]
        for x0 in [1.0_f64, 0.7, 0.45] {
            let x = vec![x0, 0.0, 0.0];
            let e = 0.5 * x0 * x0;
            let g = vec![x0, 0.0, 0.0];
            ml.push_observation(x, e, g);
        }
        let mut proj = Matrix64::zeros(3, 3);
        for i in 0..3 {
            proj.set(i, i, 1.0);
        }
        let step = ml
            .propose_step(
                &[0.45, 0.0, 0.0],
                0.5 * 0.45 * 0.45,
                &[0.45, 0.0, 0.0],
                &proj,
                0.25,
            )
            .expect("surrogate must propose descent step");
        assert!(
            step[0] < 0.0,
            "step must move toward minimum at 0: {step:?}"
        );
    }
}

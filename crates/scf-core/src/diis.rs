//! Pulay Direct Inversion in the Iterative Subspace (DIIS) for SCF acceleration.

use linear_algebra::Matrix64;
use quantum_types::{EngineError, Result};

/// Rolling history buffer for Pulay DIIS extrapolation.
pub struct DiisExtrapolator {
    max_subspace: usize,
    focks: Vec<Matrix64>,
    errors: Vec<Matrix64>,
}

impl DiisExtrapolator {
    #[must_use]
    pub fn new(max_subspace: usize) -> Self {
        Self {
            max_subspace: max_subspace.max(2),
            focks: Vec::new(),
            errors: Vec::new(),
        }
    }

    /// Record a new `(Fock, Error)` pair and return `(extrapolated_fock, max_error_norm)`.
    ///
    /// Returns `None` for the extrapolated Fock on the first step or if the DIIS B-matrix is singular,
    /// allowing the SCF driver to fall back smoothly to the current Fock matrix.
    pub fn push_and_extrapolate(
        &mut self,
        fock: Matrix64,
        error_mat: Matrix64,
    ) -> (Option<Matrix64>, f64) {
        let max_err = max_abs(&error_mat);
        if self.focks.len() >= self.max_subspace {
            self.focks.remove(0);
            self.errors.remove(0);
        }
        self.focks.push(fock);
        self.errors.push(error_mat);

        let m = self.focks.len();
        if m < 2 {
            return (None, max_err);
        }

        let Ok(weights) = self.solve_diis_weights() else {
            return (None, max_err);
        };

        let nr = self.focks[0].nrows();
        let nc = self.focks[0].ncols();
        let mut f_new = Matrix64::zeros(nr, nc);
        for (k, &w) in weights.iter().enumerate() {
            for r in 0..nr {
                for c in 0..nc {
                    f_new.add_assign_at(r, c, w * self.focks[k].get(r, c));
                }
            }
        }
        (Some(f_new), max_err)
    }

    /// Clear DIIS history (e.g., on step-reset recovery).
    pub fn clear(&mut self) {
        self.focks.clear();
        self.errors.clear();
    }

    fn solve_diis_weights(&self) -> Result<Vec<f64>> {
        let m = self.errors.len();
        let dim = m + 1;
        let mut b = vec![vec![0.0; dim]; dim];
        for i in 0..m {
            for j in 0..=i {
                let dot = self.errors[i].frobenius_dot(&self.errors[j])?;
                b[i][j] = dot;
                b[j][i] = dot;
            }
            b[i][m] = -1.0;
            b[m][i] = -1.0;
        }
        b[m][m] = 0.0;

        let mut rhs = vec![0.0; dim];
        rhs[m] = -1.0;

        let sol = solve_linear_system(b, rhs)?;
        Ok(sol[..m].to_vec())
    }
}

fn max_abs(m: &Matrix64) -> f64 {
    let mut best = 0.0_f64;
    for r in 0..m.nrows() {
        for c in 0..m.ncols() {
            best = best.max(m.get(r, c).abs());
        }
    }
    best
}

/// Gaussian elimination with partial pivoting for the tiny $(m+1) \times (m+1)$ DIIS system ($m \le 12$).
fn solve_linear_system(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Result<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let mut pivot_row = col;
        let mut best_val = a[col][col].abs();
        for (row, a_row) in a.iter().enumerate().skip(col + 1) {
            let v = a_row[col].abs();
            if v > best_val {
                best_val = v;
                pivot_row = row;
            }
        }
        if best_val < 1.0e-15 {
            return Err(EngineError::Numerical("singular DIIS B-matrix".into()));
        }
        if pivot_row != col {
            a.swap(col, pivot_row);
            b.swap(col, pivot_row);
        }

        let inv_diag = 1.0 / a[col][col];
        for row in (col + 1)..n {
            let factor = a[row][col] * inv_diag;
            if factor == 0.0 {
                continue;
            }
            for k in col..n {
                a[row][k] -= factor * a[col][k];
            }
            b[row] -= factor * b[col];
        }
    }

    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = b[i];
        for j in (i + 1)..n {
            sum -= a[i][j] * x[j];
        }
        x[i] = sum / a[i][i];
    }
    Ok(x)
}

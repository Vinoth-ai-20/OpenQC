//! IEEE-754 FP64 dense linear algebra interface backed by `faer`.

use faer::linalg::matmul::matmul;
use faer::linalg::solvers::Solve;
use faer::{Accum, Mat, MatMut, MatRef, Par, Side};
use quantum_types::{EngineError, Result};

/// Default eigenvalue threshold below which overlap basis combinations are dropped
/// to guard against linear dependence ($\kappa(S) \gg 10^6$).
pub const DEFAULT_OVERLAP_THRESHOLD: f64 = 1.0e-7;

/// Row-accessible dense FP64 matrix wrapping `faer::Mat<f64>`.
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix64 {
    inner: Mat<f64>,
}

/// Output of symmetric eigendecomposition $A V = V \operatorname{diag}(\lambda)$,
/// ordered by ascending eigenvalue.
#[derive(Debug, Clone, PartialEq)]
pub struct SymmetricEigen {
    pub eigenvalues: Vec<f64>,
    pub eigenvectors: Matrix64,
}

/// Output of canonical / symmetric overlap orthogonalization $X = S^{-1/2}$.
#[derive(Debug, Clone, PartialEq)]
pub struct Orthogonalizer {
    /// Transformation matrix $X$ of shape $(N_{\text{basis}}, N_{\text{indep}})$ satisfying $X^T S X = I$.
    pub x: Matrix64,
    /// Number of linearly independent basis functions retained.
    pub n_independent: usize,
    /// Minimum retained eigenvalue of $S$.
    pub min_eigenvalue: f64,
    /// Maximum eigenvalue of $S$.
    pub max_eigenvalue: f64,
    /// Spectral condition number $\lambda_{\max} / \lambda_{\min}$ of retained subspace.
    pub condition_number: f64,
}

impl Matrix64 {
    /// Create an $r \times c$ zero-initialized matrix.
    #[must_use]
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            inner: Mat::zeros(rows, cols),
        }
    }

    /// Create an $n \times n$ identity matrix.
    #[must_use]
    pub fn identity(n: usize) -> Self {
        let mut m = Self::zeros(n, n);
        for i in 0..n {
            m.set(i, i, 1.0);
        }
        m
    }

    /// Construct from row-major slice data.
    pub fn from_row_major(rows: usize, cols: usize, data: &[f64]) -> Result<Self> {
        if data.len() != rows * cols {
            return Err(EngineError::LinearAlgebra(format!(
                "expected {} elements for {}x{} matrix, got {}",
                rows * cols,
                rows,
                cols,
                data.len()
            )));
        }
        Ok(Self {
            inner: Mat::from_fn(rows, cols, |i, j| data[i * cols + j]),
        })
    }

    #[must_use]
    pub fn nrows(&self) -> usize {
        self.inner.nrows()
    }

    #[must_use]
    pub fn ncols(&self) -> usize {
        self.inner.ncols()
    }

    #[must_use]
    pub fn get(&self, row: usize, col: usize) -> f64 {
        self.inner[(row, col)]
    }

    pub fn set(&mut self, row: usize, col: usize, value: f64) {
        self.inner[(row, col)] = value;
    }

    pub fn add_assign_at(&mut self, row: usize, col: usize, delta: f64) {
        self.inner[(row, col)] += delta;
    }

    /// Return matrix transpose $A^T$.
    #[must_use]
    pub fn transpose(&self) -> Self {
        Self {
            inner: self.inner.transpose().to_owned(),
        }
    }

    /// Matrix multiplication $C = A B$ using `faer` multithreaded `DGEMM`.
    pub fn matmul(&self, rhs: &Self) -> Result<Self> {
        if self.ncols() != rhs.nrows() {
            return Err(EngineError::LinearAlgebra(format!(
                "matmul dimension mismatch: {}x{} * {}x{}",
                self.nrows(),
                self.ncols(),
                rhs.nrows(),
                rhs.ncols()
            )));
        }
        quantum_types::stage_timers::record_matmul(self.nrows(), self.ncols(), rhs.ncols());
        let mut out = Mat::zeros(self.nrows(), rhs.ncols());
        matmul(
            out.as_mut(),
            Accum::Replace,
            self.inner.as_ref(),
            rhs.inner.as_ref(),
            1.0,
            Par::rayon(0),
        );
        Ok(Self { inner: out })
    }
}

/// Zero-allocation sequential row-major matrix multiplication $C = A B$ ($m \times k$ by $k \times n$).
#[inline]
pub fn matmul_slice_seq(m: usize, k: usize, n: usize, a: &[f64], b: &[f64], out: &mut [f64]) {
    if m == 0 || k == 0 || n == 0 {
        return;
    }
    quantum_types::stage_timers::record_matmul(m, k, n);
    let a_ref = MatRef::from_row_major_slice(&a[..m * k], m, k);
    let b_ref = MatRef::from_row_major_slice(&b[..k * n], k, n);
    let c_mut = MatMut::from_row_major_slice_mut(&mut out[..m * n], m, n);
    matmul(c_mut, Accum::Replace, a_ref, b_ref, 1.0, Par::Seq);
}

/// Zero-allocation sequential row-major matrix multiplication $C = A^T B$ ($k \times m$ transposed by $k \times n$).
#[inline]
pub fn matmul_at_b_slice_seq(k: usize, m: usize, n: usize, a: &[f64], b: &[f64], out: &mut [f64]) {
    if m == 0 || k == 0 || n == 0 {
        return;
    }
    quantum_types::stage_timers::record_matmul(m, k, n);
    let a_ref = MatRef::from_row_major_slice(&a[..k * m], k, m);
    let b_ref = MatRef::from_row_major_slice(&b[..k * n], k, n);
    let c_mut = MatMut::from_row_major_slice_mut(&mut out[..m * n], m, n);
    matmul(
        c_mut,
        Accum::Replace,
        a_ref.transpose(),
        b_ref,
        1.0,
        Par::Seq,
    );
}

impl Matrix64 {
    /// Frobenius dot product $\operatorname{Tr}(A^T B) = \sum_{ij} A_{ij} B_{ij}$.
    pub fn frobenius_dot(&self, other: &Self) -> Result<f64> {
        if self.nrows() != other.nrows() || self.ncols() != other.ncols() {
            return Err(EngineError::LinearAlgebra(format!(
                "frobenius_dot dimension mismatch: {}x{} vs {}x{}",
                self.nrows(),
                self.ncols(),
                other.nrows(),
                other.ncols()
            )));
        }
        let mut acc = 0.0;
        for j in 0..self.ncols() {
            for i in 0..self.nrows() {
                acc += self.get(i, j) * other.get(i, j);
            }
        }
        Ok(acc)
    }

    /// Trace $\operatorname{Tr}(A) = \sum_i A_{ii}$ for square matrices.
    pub fn trace(&self) -> Result<f64> {
        if self.nrows() != self.ncols() {
            return Err(EngineError::LinearAlgebra(format!(
                "trace requires square matrix, got {}x{}",
                self.nrows(),
                self.ncols()
            )));
        }
        Ok((0..self.nrows()).map(|i| self.get(i, i)).sum())
    }

    /// Maximum absolute asymmetry $\max_{i,j} |A_{ij} - A_{ji}|$.
    pub fn max_asymmetry(&self) -> Result<f64> {
        if self.nrows() != self.ncols() {
            return Err(EngineError::LinearAlgebra("matrix is not square".into()));
        }
        let n = self.nrows();
        let mut max_diff = 0.0_f64;
        for i in 0..n {
            for j in (i + 1)..n {
                max_diff = max_diff.max((self.get(i, j) - self.get(j, i)).abs());
            }
        }
        Ok(max_diff)
    }

    /// Solve linear system $A X = B$ using partial-pivoting LU factorization.
    pub fn solve_linear(&self, rhs: &Self) -> Result<Self> {
        if self.nrows() != self.ncols() {
            return Err(EngineError::LinearAlgebra(format!(
                "solve_linear requires square A, got {}x{}",
                self.nrows(),
                self.ncols()
            )));
        }
        if self.nrows() != rhs.nrows() {
            return Err(EngineError::LinearAlgebra(format!(
                "solve_linear row mismatch: A is {}x{}, B is {}x{}",
                self.nrows(),
                self.ncols(),
                rhs.nrows(),
                rhs.ncols()
            )));
        }
        let lu = self.inner.partial_piv_lu();
        Ok(Self {
            inner: lu.solve(&rhs.inner),
        })
    }

    /// Symmetric eigendecomposition using the lower triangle, returning eigenvalues in ascending order.
    pub fn symmetric_eigh(&self) -> Result<SymmetricEigen> {
        if self.nrows() != self.ncols() {
            return Err(EngineError::LinearAlgebra(format!(
                "symmetric_eigh requires square matrix, got {}x{}",
                self.nrows(),
                self.ncols()
            )));
        }
        let eig = self
            .inner
            .self_adjoint_eigen(Side::Lower)
            .map_err(|e| EngineError::LinearAlgebra(format!("eigensolver failed: {e:?}")))?;
        let n = self.nrows();
        let vals = eig.S().column_vector();
        let vecs = eig.U();

        let mut pairs: Vec<(f64, usize)> = (0..n).map(|i| (vals[i], i)).collect();
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

        let eigenvalues: Vec<f64> = pairs.iter().map(|(v, _)| *v).collect();
        let eigenvectors = Matrix64 {
            inner: Mat::from_fn(n, n, |r, c| vecs[(r, pairs[c].1)]),
        };

        Ok(SymmetricEigen {
            eigenvalues,
            eigenvectors,
        })
    }

    /// Build canonical/symmetric orthogonalizer $X$ such that $X^T S X = I$.
    ///
    /// If all eigenvalues satisfy $\lambda_i \ge \text{threshold}$, builds symmetric Löwdin
    /// orthogonalization $X = U \Lambda^{-1/2} U^T$; otherwise drops modes with $\lambda_i < \text{threshold}$
    /// and returns canonical orthogonalization $X_{:,k} = U_{:,k} / \sqrt{\lambda_k}$.
    pub fn build_orthogonalizer(&self, threshold: f64) -> Result<Orthogonalizer> {
        let eig = self.symmetric_eigh()?;
        let n = self.nrows();
        if n == 0 {
            return Err(EngineError::LinearAlgebra("empty overlap matrix".into()));
        }
        let max_ev = *eig.eigenvalues.last().unwrap_or(&0.0);
        let kept: Vec<usize> = eig
            .eigenvalues
            .iter()
            .enumerate()
            .filter_map(|(idx, &lam)| if lam >= threshold { Some(idx) } else { None })
            .collect();

        if kept.is_empty() {
            return Err(EngineError::LinearAlgebra(format!(
                "all overlap eigenvalues lie below threshold {threshold:.2e} (max={max_ev:.2e})"
            )));
        }

        let min_ev = eig.eigenvalues[kept[0]];
        let n_indep = kept.len();

        let x = if n_indep == n {
            // Symmetric Löwdin S^{-1/2} = U * diag(lam^-1/2) * U^T
            let mut u_scaled = Mat::zeros(n, n);
            for (c, &ev) in eig.eigenvalues.iter().enumerate() {
                let s = 1.0 / ev.sqrt();
                for r in 0..n {
                    u_scaled[(r, c)] = eig.eigenvectors.get(r, c) * s;
                }
            }
            let u_t = eig.eigenvectors.inner.transpose();
            let mut res = Mat::zeros(n, n);
            matmul(
                res.as_mut(),
                Accum::Replace,
                u_scaled.as_ref(),
                u_t,
                1.0,
                Par::rayon(0),
            );
            Matrix64 { inner: res }
        } else {
            // Canonical orthogonalization dropping linearly dependent vectors
            let res = Mat::from_fn(n, n_indep, |r, c| {
                let idx = kept[c];
                eig.eigenvectors.get(r, idx) / eig.eigenvalues[idx].sqrt()
            });
            Matrix64 { inner: res }
        };

        Ok(Orthogonalizer {
            x,
            n_independent: n_indep,
            min_eigenvalue: min_ev,
            max_eigenvalue: max_ev,
            condition_number: max_ev / min_ev,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn symmetric_eigh_and_orthogonalizer_round_trip() {
        // 2x2 overlap matrix S = [[1.0, 0.6593], [0.6593, 1.0]] (like H2 STO-3G)
        let s = Matrix64::from_row_major(2, 2, &[1.0, 0.6593, 0.6593, 1.0]).unwrap();
        let ortho = s.build_orthogonalizer(DEFAULT_OVERLAP_THRESHOLD).unwrap();
        assert_eq!(ortho.n_independent, 2);
        let xtsx = ortho
            .x
            .transpose()
            .matmul(&s)
            .unwrap()
            .matmul(&ortho.x)
            .unwrap();
        assert!((xtsx.get(0, 0) - 1.0).abs() < 1e-14);
        assert!((xtsx.get(1, 1) - 1.0).abs() < 1e-14);
        assert!(xtsx.get(0, 1).abs() < 1e-14);
        assert!(xtsx.get(1, 0).abs() < 1e-14);
    }

    #[test]
    fn canonical_orthogonalizer_drops_linear_dependence() {
        // Rank-1 singular overlap matrix [[1, 1], [1, 1]]
        let s = Matrix64::from_row_major(2, 2, &[1.0, 1.0, 1.0, 1.0]).unwrap();
        let ortho = s.build_orthogonalizer(DEFAULT_OVERLAP_THRESHOLD).unwrap();
        assert_eq!(ortho.n_independent, 1);
        let xtsx = ortho
            .x
            .transpose()
            .matmul(&s)
            .unwrap()
            .matmul(&ortho.x)
            .unwrap();
        assert_eq!(xtsx.nrows(), 1);
        assert!((xtsx.get(0, 0) - 1.0).abs() < 1e-14);
    }
}

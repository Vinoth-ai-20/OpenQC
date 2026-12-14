//! Gaussian `.cub` / `.cube` volumetric manipulation utility (`CubMan`):
//! parse, inspect statistics, add, subtract, scale, square, and write `.cub` files.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use quantum_types::{EngineError, Result};

/// Parsed volumetric `.cub` dataset in Bohr.
#[derive(Debug, Clone)]
pub struct CubeData {
    pub comment1: String,
    pub comment2: String,
    pub origin_bohr: [f64; 3],
    pub voxel_axes_bohr: [[f64; 3]; 3],
    pub dims: [usize; 3],
    pub atoms: Vec<(i32, f64, [f64; 3])>,
    pub mo_ids: Vec<usize>,
    /// Row-major `((ix * ny) + iy) * nz + iz`.
    pub values: Vec<f64>,
}

/// Summary statistics for a `.cub` scalar field.
#[derive(Debug, Clone, Copy)]
pub struct CubeStats {
    pub dims: [usize; 3],
    pub n_voxels: usize,
    pub min: f64,
    pub max: f64,
    pub abs_max: f64,
    pub integral: f64,
    pub rms: f64,
}

/// Supported arithmetic operations for `CubMan`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CubManOp {
    Add,
    Subtract,
    Scale,
    Square,
    Product,
}

impl CubeData {
    pub fn from_file(path: &Path) -> Result<Self> {
        let text = fs::read_to_string(path).map_err(|e| {
            EngineError::Io(format!("failed to read cube file {}: {e}", path.display()))
        })?;
        Self::from_str_cube(&text)
    }

    pub fn from_str_cube(text: &str) -> Result<Self> {
        let mut lines = text.lines();
        let comment1 = lines.next().unwrap_or("Cube").to_string();
        let comment2 = lines.next().unwrap_or("").to_string();

        let l3 = lines
            .next()
            .ok_or_else(|| EngineError::Io("cube missing atom count line".into()))?;
        let p3: Vec<&str> = l3.split_whitespace().collect();
        if p3.len() < 4 {
            return Err(EngineError::Io("invalid cube origin line".into()));
        }
        let raw_natoms: isize = p3[0]
            .parse()
            .map_err(|_| EngineError::Io("bad atom count in cube".into()))?;
        let has_mo_header = raw_natoms < 0;
        let natoms = raw_natoms.unsigned_abs();
        let origin_bohr = [
            p3[1]
                .parse::<f64>()
                .map_err(|_| EngineError::Io("bad origin x".into()))?,
            p3[2]
                .parse::<f64>()
                .map_err(|_| EngineError::Io("bad origin y".into()))?,
            p3[3]
                .parse::<f64>()
                .map_err(|_| EngineError::Io("bad origin z".into()))?,
        ];

        let mut dims = [0usize; 3];
        let mut voxel_axes_bohr = [[0.0_f64; 3]; 3];
        for axis in 0..3 {
            let l = lines
                .next()
                .ok_or_else(|| EngineError::Io("cube missing grid axis header".into()))?;
            let ps: Vec<&str> = l.split_whitespace().collect();
            if ps.len() < 4 {
                return Err(EngineError::Io("invalid cube axis header".into()));
            }
            dims[axis] = ps[0]
                .parse::<isize>()
                .map_err(|_| EngineError::Io("bad cube dim".into()))?
                .unsigned_abs();
            voxel_axes_bohr[axis] = [
                ps[1]
                    .parse::<f64>()
                    .map_err(|_| EngineError::Io("bad axis v0".into()))?,
                ps[2]
                    .parse::<f64>()
                    .map_err(|_| EngineError::Io("bad axis v1".into()))?,
                ps[3]
                    .parse::<f64>()
                    .map_err(|_| EngineError::Io("bad axis v2".into()))?,
            ];
        }

        let mut atoms = Vec::with_capacity(natoms);
        for _ in 0..natoms {
            let l = lines
                .next()
                .ok_or_else(|| EngineError::Io("cube truncated inside atom block".into()))?;
            let ps: Vec<&str> = l.split_whitespace().collect();
            if ps.len() < 5 {
                return Err(EngineError::Io("invalid atom line in cube".into()));
            }
            atoms.push((
                ps[0].parse().map_err(|_| EngineError::Io("bad Z".into()))?,
                ps[1].parse().map_err(|_| EngineError::Io("bad q".into()))?,
                [
                    ps[2]
                        .parse()
                        .map_err(|_| EngineError::Io("bad ax".into()))?,
                    ps[3]
                        .parse()
                        .map_err(|_| EngineError::Io("bad ay".into()))?,
                    ps[4]
                        .parse()
                        .map_err(|_| EngineError::Io("bad az".into()))?,
                ],
            ));
        }

        let rest_tokens: Vec<&str> = lines.flat_map(str::split_whitespace).collect();
        let mut tok_idx = 0usize;
        let mut mo_ids = Vec::new();
        if has_mo_header && !rest_tokens.is_empty() {
            let n_mo: usize = rest_tokens[0].parse().unwrap_or(1);
            tok_idx += 1;
            for _ in 0..n_mo {
                if tok_idx < rest_tokens.len() {
                    if let Ok(id) = rest_tokens[tok_idx].parse::<usize>() {
                        mo_ids.push(id);
                    }
                    tok_idx += 1;
                }
            }
        }

        let n_expected = dims[0] * dims[1] * dims[2] * mo_ids.len().max(1);
        let mut values = Vec::with_capacity(n_expected);
        for tok in &rest_tokens[tok_idx..] {
            if let Ok(v) = tok.parse::<f64>() {
                values.push(v);
            }
        }
        if values.len() < dims[0] * dims[1] * dims[2] {
            return Err(EngineError::Io(format!(
                "cube data count {} < expected {}",
                values.len(),
                dims[0] * dims[1] * dims[2]
            )));
        }

        Ok(Self {
            comment1,
            comment2,
            origin_bohr,
            voxel_axes_bohr,
            dims,
            atoms,
            mo_ids,
            values,
        })
    }

    #[must_use]
    pub fn voxel_volume(&self) -> f64 {
        let a = self.voxel_axes_bohr[0];
        let b = self.voxel_axes_bohr[1];
        let c = self.voxel_axes_bohr[2];
        let cx = b[1] * c[2] - b[2] * c[1];
        let cy = b[2] * c[0] - b[0] * c[2];
        let cz = b[0] * c[1] - b[1] * c[0];
        (a[0] * cx + a[1] * cy + a[2] * cz).abs()
    }

    #[must_use]
    pub fn stats(&self) -> CubeStats {
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        let mut sum = 0.0_f64;
        let mut sum_sq = 0.0_f64;
        for &v in &self.values {
            min = min.min(v);
            max = max.max(v);
            sum += v;
            sum_sq += v * v;
        }
        let n = self.values.len().max(1);
        CubeStats {
            dims: self.dims,
            n_voxels: self.values.len(),
            min: if min.is_finite() { min } else { 0.0 },
            max: if max.is_finite() { max } else { 0.0 },
            abs_max: min.abs().max(max.abs()),
            integral: sum * self.voxel_volume(),
            rms: (sum_sq / (n as f64)).sqrt(),
        }
    }

    #[must_use]
    pub fn to_cube_string(&self) -> String {
        let mut out = String::with_capacity(self.values.len() * 14);
        let _ = writeln!(out, "{}", self.comment1);
        let _ = writeln!(out, "{}", self.comment2);
        let raw_nat = if self.mo_ids.is_empty() {
            self.atoms.len() as isize
        } else {
            -(self.atoms.len() as isize)
        };
        let _ = writeln!(
            out,
            "{:5}{:12.6}{:12.6}{:12.6}",
            raw_nat, self.origin_bohr[0], self.origin_bohr[1], self.origin_bohr[2]
        );
        for axis in 0..3 {
            let _ = writeln!(
                out,
                "{:5}{:12.6}{:12.6}{:12.6}",
                self.dims[axis],
                self.voxel_axes_bohr[axis][0],
                self.voxel_axes_bohr[axis][1],
                self.voxel_axes_bohr[axis][2]
            );
        }
        for &(z, q, [x, y, zc]) in &self.atoms {
            let _ = writeln!(out, "{z:5}{q:12.6}{x:12.6}{y:12.6}{zc:12.6}");
        }
        if !self.mo_ids.is_empty() {
            let _ = write!(out, "{:5}", self.mo_ids.len());
            for id in &self.mo_ids {
                let _ = write!(out, "{id:5}");
            }
            out.push('\n');
        }
        let nz = self.dims[2].max(1);
        for (idx, &v) in self.values.iter().enumerate() {
            let _ = write!(out, " {v:12.5E}");
            let iz = idx % nz;
            if iz % 6 == 5 || iz + 1 == nz {
                out.push('\n');
            }
        }
        out
    }

    pub fn to_file(&self, path: &Path) -> Result<()> {
        fs::write(path, self.to_cube_string()).map_err(|e| {
            EngineError::Io(format!("failed to write cube file {}: {e}", path.display()))
        })
    }
}

/// Apply a `CubMan` arithmetic operation (`Add`, `Subtract`, `Scale`, `Square`, `Product`).
pub fn cubman_operate(
    a: &CubeData,
    b: Option<&CubeData>,
    op: CubManOp,
    scale: f64,
) -> Result<CubeData> {
    let mut out = a.clone();
    out.mo_ids.clear();
    match op {
        CubManOp::Scale => {
            out.comment2 = format!("CubMan Scaled by {scale:.4}: {}", a.comment2);
            for v in &mut out.values {
                *v *= scale;
            }
        }
        CubManOp::Square => {
            out.comment2 = format!("CubMan Squared: {}", a.comment2);
            for v in &mut out.values {
                *v = (*v) * (*v);
            }
        }
        CubManOp::Add | CubManOp::Subtract | CubManOp::Product => {
            let b_cube = b.ok_or_else(|| {
                EngineError::InvalidGeometry("binary CubMan operation requires second cube".into())
            })?;
            if a.dims != b_cube.dims || a.values.len() != b_cube.values.len() {
                return Err(EngineError::InvalidGeometry(format!(
                    "cube dimension mismatch: {:?} vs {:?}",
                    a.dims, b_cube.dims
                )));
            }
            out.comment2 = format!("CubMan {:?}: {} & {}", op, a.comment2, b_cube.comment2);
            for (va, &vb) in out.values.iter_mut().zip(b_cube.values.iter()) {
                *va = match op {
                    CubManOp::Add => *va + scale * vb,
                    CubManOp::Subtract => *va - scale * vb,
                    CubManOp::Product => *va * vb,
                    _ => unreachable!(),
                };
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cubman_arithmetic_and_roundtrip_work() {
        let a = CubeData {
            comment1: "Test A".into(),
            comment2: "Field A".into(),
            origin_bohr: [0.0, 0.0, 0.0],
            voxel_axes_bohr: [[0.5, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.5]],
            dims: [2, 2, 2],
            atoms: vec![(1, 1.0, [0.0, 0.0, 0.0])],
            mo_ids: Vec::new(),
            values: vec![1.0; 8],
        };
        let b = cubman_operate(&a, None, CubManOp::Scale, 0.25).unwrap();
        let diff = cubman_operate(&a, Some(&b), CubManOp::Subtract, 1.0).unwrap();
        assert!((diff.values[0] - 0.75).abs() < 1e-12);
        let txt = diff.to_cube_string();
        let parsed = CubeData::from_str_cube(&txt).unwrap();
        assert_eq!(parsed.dims, [2, 2, 2]);
        assert!((parsed.stats().min - 0.75).abs() < 1e-4);
    }
}

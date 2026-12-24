//! Optional runtime-loaded empirical dispersion (D3) backend for OpenQC.
//!
//! `s-dftd3` is licensed under `LGPL-3.0-or-later`, loaded dynamically at runtime via
//! OS APIs (`LoadLibraryA` / `dlopen`), and is never bundled or distributed with OpenQC.

mod dynlib;
mod sdftd3;

use quantum_types::{EngineError, Result};
use serde::{Deserialize, Serialize};

pub use sdftd3::{
    PLATFORM_LIB_NAMES, SDftd3Backend, SDftd3Info, library_search_candidates, not_found_error,
    probe_sdftd3,
};

/// Supported D3 damping schemes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DampingScheme {
    /// Grimme D3(BJ) rational damping, two-body only (Gaussian/ORCA default).
    RationalBj,
    /// Grimme D3(0) zero damping, two-body only.
    Zero,
    /// Grimme D3(BJ) rational damping with Axilrod-Teller-Muto three-body term.
    RationalBjAtm,
    /// Grimme D3(0) zero damping with Axilrod-Teller-Muto three-body term.
    ZeroAtm,
}

impl DampingScheme {
    #[must_use]
    pub const fn is_atm(self) -> bool {
        matches!(self, Self::RationalBjAtm | Self::ZeroAtm)
    }

    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::RationalBj => "D3(BJ)",
            Self::Zero => "D3(0)",
            Self::RationalBjAtm => "D3(BJ)-ATM",
            Self::ZeroAtm => "D3(0)-ATM",
        }
    }

    #[must_use]
    pub const fn atm_note(self) -> &'static str {
        if self.is_atm() {
            "with three-body ATM term"
        } else {
            "no three-body term"
        }
    }
}

/// Output of an empirical dispersion evaluation in atomic units.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DispersionOutput {
    pub energy_ha: f64,
    pub gradient_ha_per_bohr: Vec<[f64; 3]>,
    pub library_version: String,
    pub damping: DampingScheme,
    pub method_name: String,
}

/// Abstract empirical dispersion backend trait.
pub trait DispersionBackend: Send + Sync {
    fn library_version(&self) -> &str;
    fn library_path(&self) -> Option<&str>;
    fn energy_and_gradient(
        &self,
        numbers: &[i32],
        positions_bohr: &[[f64; 3]],
        method_name: &str,
        damping: DampingScheme,
    ) -> Result<DispersionOutput>;
}

/// Analytic mock backend for unit tests (no external library required).
///
/// Uses a smooth damped pair potential $E = -\sum_{i<j} \frac{C_{ij}}{r_{ij}^6 + a^6}$
/// with exact analytical gradient.
#[derive(Debug, Default, Clone)]
pub struct MockDispersionBackend;

impl MockDispersionBackend {
    fn pair_c6(zi: i32, zj: i32) -> f64 {
        let base = (zi.max(1) as f64 * zj.max(1) as f64).sqrt();
        0.5 * base
    }
}

impl DispersionBackend for MockDispersionBackend {
    fn library_version(&self) -> &str {
        "mock-0.0.0"
    }

    fn library_path(&self) -> Option<&str> {
        Some("mock://in-memory")
    }

    fn energy_and_gradient(
        &self,
        numbers: &[i32],
        positions_bohr: &[[f64; 3]],
        method_name: &str,
        damping: DampingScheme,
    ) -> Result<DispersionOutput> {
        if numbers.len() != positions_bohr.len() || numbers.is_empty() {
            return Err(EngineError::InvalidGeometry(
                "mock dispersion requires non-empty matching atoms and positions".into(),
            ));
        }
        let a6 = 2.0_f64.powi(6);
        let scale = if damping.is_atm() { 1.05 } else { 1.0 };
        let mut energy = 0.0_f64;
        let mut grad = vec![[0.0_f64; 3]; numbers.len()];
        for i in 0..numbers.len() {
            for j in (i + 1)..numbers.len() {
                let dx = positions_bohr[i][0] - positions_bohr[j][0];
                let dy = positions_bohr[i][1] - positions_bohr[j][1];
                let dz = positions_bohr[i][2] - positions_bohr[j][2];
                let r2 = dx * dx + dy * dy + dz * dz;
                let r4 = r2 * r2;
                let r6 = r4 * r2;
                let denom = r6 + a6;
                let c6 = scale * Self::pair_c6(numbers[i], numbers[j]);
                energy -= c6 / denom;
                let fac = 6.0 * c6 * r4 / (denom * denom);
                let gx = fac * dx;
                let gy = fac * dy;
                let gz = fac * dz;
                grad[i][0] += gx;
                grad[i][1] += gy;
                grad[i][2] += gz;
                grad[j][0] -= gx;
                grad[j][1] -= gy;
                grad[j][2] -= gz;
            }
        }
        Ok(DispersionOutput {
            energy_ha: energy,
            gradient_ha_per_bohr: grad,
            library_version: self.library_version().to_string(),
            damping,
            method_name: method_name.to_string(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mock_backend_energy_and_finite_difference_gradient() {
        let mock = MockDispersionBackend;
        let nums = [8, 1, 1];
        let pos = [
            [0.0, 0.0, 0.22166],
            [0.0, 1.4309, -0.8866],
            [0.0, -1.4309, -0.8866],
        ];
        let out = mock
            .energy_and_gradient(&nums, &pos, "b3lyp", DampingScheme::RationalBj)
            .expect("mock eval");
        assert!(out.energy_ha < 0.0);

        let h = 1.0e-5;
        let mut max_err = 0.0_f64;
        for a in 0..nums.len() {
            for k in 0..3 {
                let mut pp = pos;
                let mut pm = pos;
                pp[a][k] += h;
                pm[a][k] -= h;
                let ep = mock
                    .energy_and_gradient(&nums, &pp, "b3lyp", DampingScheme::RationalBj)
                    .unwrap()
                    .energy_ha;
                let em = mock
                    .energy_and_gradient(&nums, &pm, "b3lyp", DampingScheme::RationalBj)
                    .unwrap()
                    .energy_ha;
                let fd = (ep - em) / (2.0 * h);
                max_err = max_err.max((out.gradient_ha_per_bohr[a][k] - fd).abs());
            }
        }
        assert!(max_err < 1.0e-9, "mock FD grad max_err={max_err:.3e}");
    }

    #[test]
    fn missing_library_returns_helpful_unsupported_feature() {
        let err = not_found_error();
        let msg = err.to_string();
        assert!(matches!(err, EngineError::UnsupportedFeature(_)));
        assert!(msg.contains("conda-forge"));
        assert!(msg.contains("meson"));
        assert!(msg.contains("OPENQC_DFTD3_LIB"));
    }

    #[test]
    fn sdftd3_library_smoke_when_present() {
        let Ok(backend) = SDftd3Backend::try_load() else {
            eprintln!("skipping s-dftd3 live test: library not installed");
            return;
        };
        eprintln!(
            "loaded s-dftd3 {} from {}",
            backend.library_version(),
            backend.library_path().unwrap_or("unknown")
        );
        let nums = [8, 1, 1];
        let pos = [
            [0.0, 0.0, 0.22166],
            [0.0, 1.4309, -0.8866],
            [0.0, -1.4309, -0.8866],
        ];
        eprintln!("calling energy_and_gradient (H2O b3lyp D3(BJ))...");
        let out = backend
            .energy_and_gradient(&nums, &pos, "b3lyp", DampingScheme::RationalBj)
            .expect("s-dftd3 water b3lyp");
        eprintln!("H2O b3lyp D3(BJ): E(disp) = {:.12} Eh", out.energy_ha);
        assert!(out.energy_ha.is_finite() && out.energy_ha < 0.0);
        // Finite-difference check (1e-7 Eh/bohr)
        let h = 1.0e-4;
        for a in 0..nums.len() {
            for k in 0..3 {
                let mut pp = pos;
                let mut pm = pos;
                pp[a][k] += h;
                pm[a][k] -= h;
                let ep = backend
                    .energy_and_gradient(&nums, &pp, "b3lyp", DampingScheme::RationalBj)
                    .unwrap()
                    .energy_ha;
                let em = backend
                    .energy_and_gradient(&nums, &pm, "b3lyp", DampingScheme::RationalBj)
                    .unwrap()
                    .energy_ha;
                let fd = (ep - em) / (2.0 * h);
                let diff = (out.gradient_ha_per_bohr[a][k] - fd).abs();
                assert!(diff < 1.0e-7, "atom {a} axis {k}: diff={diff:.3e}");
            }
        }
        // Translation invariance (1e-10 Eh)
        let shifted: Vec<[f64; 3]> = pos
            .iter()
            .map(|p| [p[0] + 3.1, p[1] - 2.4, p[2] + 5.7])
            .collect();
        let out_shift = backend
            .energy_and_gradient(&nums, &shifted, "b3lyp", DampingScheme::RationalBj)
            .unwrap();
        assert!((out.energy_ha - out_shift.energy_ha).abs() < 1.0e-10);
        eprintln!("s-dftd3 FD gradient and translation invariance checks PASSED");
    }
}

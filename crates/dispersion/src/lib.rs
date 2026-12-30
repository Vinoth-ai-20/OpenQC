//! Optional runtime-loaded empirical dispersion (D3) backend for OpenQC.
//!
//! `s-dftd3` is licensed under `LGPL-3.0-or-later`, loaded dynamically at runtime via
//! OS APIs (`LoadLibraryA` / `dlopen`), and is never bundled or distributed with OpenQC.

mod dynlib;
mod sdftd3;
mod sdftd4;

use quantum_types::{EngineError, Result};
use serde::{Deserialize, Serialize};

pub use sdftd3::{
    PLATFORM_LIB_NAMES, SDftd3Backend, SDftd3Info, library_search_candidates, not_found_error,
    probe_sdftd3,
};
pub use sdftd4::{
    D4_PLATFORM_LIB_NAMES, D4Output, D4Variant, Dftd4Backend, Dftd4Info,
    d4_library_search_candidates, d4_not_found_error, map_functional_for_dftd4, probe_dftd4,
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

/// Canonical OpenQC functional/method names probed by `openqc dispersion-info --functionals`.
pub const OPENQC_FUNCTIONALS: &[&str] = &[
    "HF", "SVWN5", "PBE", "BLYP", "B3LYP", "PBE0", "TPSS", "M06-2X", "wB97X-D",
];

/// Map an OpenQC method or DFT functional name to its `s-dftd3` parameter key for `damping`.
///
/// Functionals without `s-dftd3` parameters return a clear `UnsupportedFeature` error
/// naming both the functional and damping scheme (never silent zero).
pub fn map_functional_for_sdftd3(method: &str, damping: DampingScheme) -> Result<&'static str> {
    let key = method
        .trim()
        .to_ascii_lowercase()
        .replace([' ', '_'], "")
        .trim_end_matches("-d3bj")
        .trim_end_matches("-d3zero")
        .trim_end_matches("-d3")
        .to_string();
    let base = match key.as_str() {
        "b3lyp" | "rb3lyp" | "ub3lyp" | "b3lyp5" => "b3lyp",
        "pbe" | "rpbe" | "upbe" | "pbepbe" => "pbe",
        "pbe0" | "rpbe0" | "upbe0" | "pbe1pbe" => "pbe0",
        "blyp" | "rblyp" | "ublyp" => "blyp",
        "tpss" | "rtpss" | "utpss" | "tpsstpss" => "tpss",
        "m062x" | "m06-2x" | "rm062x" | "rm06-2x" | "um062x" | "um06-2x" => {
            if matches!(
                damping,
                DampingScheme::RationalBj | DampingScheme::RationalBjAtm
            ) {
                return Err(EngineError::UnsupportedFeature(format!(
                    "s-dftd3 has no {} parameters for functional '{method}' (try D3ZERO / GD3)",
                    damping.label()
                )));
            }
            "m062x"
        }
        "hf" | "rhf" | "uhf" | "rohf" => "hf",
        "wb97xd" | "wb97x-d" | "rwb97xd" | "uwb97xd" => {
            return Err(EngineError::UnsupportedFeature(format!(
                "s-dftd3 {} is not mapped for '{method}': wB97X-D uses its own built-in dispersion definition (not yet implemented in OpenQC)",
                damping.label()
            )));
        }
        _ => {
            return Err(EngineError::UnsupportedFeature(format!(
                "no s-dftd3 {} parameter mapping for functional '{method}'",
                damping.label()
            )));
        }
    };
    Ok(base)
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
    fn functional_name_mapping_covers_known_and_rejects_unknown() {
        assert_eq!(
            map_functional_for_sdftd3("UB3LYP", DampingScheme::RationalBj).unwrap(),
            "b3lyp"
        );
        assert_eq!(
            map_functional_for_sdftd3("PBE0", DampingScheme::Zero).unwrap(),
            "pbe0"
        );
        assert_eq!(
            map_functional_for_sdftd3("RHF", DampingScheme::RationalBj).unwrap(),
            "hf"
        );
        assert_eq!(
            map_functional_for_sdftd3("M06-2X", DampingScheme::Zero).unwrap(),
            "m062x"
        );
        let m06_bj = map_functional_for_sdftd3("M06-2X", DampingScheme::RationalBj).unwrap_err();
        assert!(m06_bj.to_string().contains("M06-2X"));
        assert!(m06_bj.to_string().contains("D3(BJ)"));
        let svwn_err = map_functional_for_sdftd3("SVWN5", DampingScheme::RationalBj).unwrap_err();
        assert!(svwn_err.to_string().contains("SVWN5"));
    }

    #[test]
    fn sdftd3_benzene_atm_differs_and_matches_fd_gradient() {
        let Ok(backend) = SDftd3Backend::try_load() else {
            eprintln!("skipping s-dftd3 ATM test: library not installed");
            return;
        };
        let ang_to_bohr = 1.0 / 0.529_177_210_903;
        let nums = [6, 6, 6, 6, 6, 6, 1, 1, 1, 1, 1, 1];
        let ang = [
            [0.0, 1.396, 0.0],
            [1.208971, 0.698, 0.0],
            [1.208971, -0.698, 0.0],
            [0.0, -1.396, 0.0],
            [-1.208971, -0.698, 0.0],
            [-1.208971, 0.698, 0.0],
            [0.0, 2.482, 0.0],
            [2.149475, 1.241, 0.0],
            [2.149475, -1.241, 0.0],
            [0.0, -2.482, 0.0],
            [-2.149475, -1.241, 0.0],
            [-2.149475, 0.698, 0.0],
        ];
        let pos: Vec<[f64; 3]> = ang
            .iter()
            .map(|p| [p[0] * ang_to_bohr, p[1] * ang_to_bohr, p[2] * ang_to_bohr])
            .collect();
        let no_atm = backend
            .energy_and_gradient(&nums, &pos, "b3lyp", DampingScheme::RationalBj)
            .expect("benzene BJ");
        let with_atm = backend
            .energy_and_gradient(&nums, &pos, "b3lyp", DampingScheme::RationalBjAtm)
            .expect("benzene BJ-ATM");
        assert!(
            (no_atm.energy_ha - with_atm.energy_ha).abs() > 1.0e-6,
            "ATM term should change benzene dispersion energy"
        );
        // Check FD gradient on first carbon atom with ATM enabled (1e-7 Eh/bohr)
        let h = 1.0e-4;
        for k in 0..3 {
            let mut pp = pos.clone();
            let mut pm = pos.clone();
            pp[0][k] += h;
            pm[0][k] -= h;
            let ep = backend
                .energy_and_gradient(&nums, &pp, "b3lyp", DampingScheme::RationalBjAtm)
                .unwrap()
                .energy_ha;
            let em = backend
                .energy_and_gradient(&nums, &pm, "b3lyp", DampingScheme::RationalBjAtm)
                .unwrap()
                .energy_ha;
            let fd = (ep - em) / (2.0 * h);
            let diff = (with_atm.gradient_ha_per_bohr[0][k] - fd).abs();
            assert!(diff < 1.0e-7, "benzene ATM C0 axis {k}: diff={diff:.3e}");
        }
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

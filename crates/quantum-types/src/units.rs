//! Fundamental physical quantity newtypes and spin state descriptors.

use serde::{Deserialize, Serialize};

use crate::constants::{ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM};

/// 3D Cartesian coordinate vector stored internally in atomic units (Bohr).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Bohr3(pub [f64; 3]);

impl Bohr3 {
    /// Construct directly from Bohr coordinates.
    #[must_use]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self([x, y, z])
    }

    /// Convert from Angstroms into Bohr atomic units.
    #[must_use]
    pub fn from_angstrom(xyz: [f64; 3]) -> Self {
        Self([
            xyz[0] * ANGSTROM_TO_BOHR,
            xyz[1] * ANGSTROM_TO_BOHR,
            xyz[2] * ANGSTROM_TO_BOHR,
        ])
    }

    /// Convert to Angstroms for display or standard `.gjf`/`.xyz` output.
    #[must_use]
    pub fn to_angstrom(self) -> [f64; 3] {
        [
            self.0[0] * BOHR_TO_ANGSTROM,
            self.0[1] * BOHR_TO_ANGSTROM,
            self.0[2] * BOHR_TO_ANGSTROM,
        ]
    }

    /// Euclidean distance between two positions in Bohr.
    #[must_use]
    pub fn distance(self, other: Self) -> f64 {
        let dx = self.0[0] - other.0[0];
        let dy = self.0[1] - other.0[1];
        let dz = self.0[2] - other.0[2];
        (dx * dx + dy * dy + dz * dz).sqrt()
    }
}

/// Net molecular integer charge in units of elementary charge $e$.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct Charge(pub i32);

/// Spin multiplicity $2S + 1$ (1 = singlet, 2 = doublet, 3 = triplet, ...).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct SpinMultiplicity(pub u16);

impl Default for SpinMultiplicity {
    fn default() -> Self {
        Self(1)
    }
}

/// Electronic spin formalism.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SpinKind {
    Restricted,
    Unrestricted,
    RestrictedOpenShell,
}

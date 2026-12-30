//! Molecular geometry representation, spin validation, nuclear electrostatic properties,
//! and internal coordinate (`NewZMat`) transformations.

pub mod symmetry;
pub mod zmatrix;

use quantum_types::{Bohr3, Charge, Element, EngineError, Result, SpinMultiplicity};
use serde::{Deserialize, Serialize};

pub use symmetry::{
    SymmetryMode, SymmetryReport, analyze_symmetry, default_irrep_label_for_group,
    reorient_molecule, symmetrize_molecule,
};
pub use zmatrix::{
    cartesian_to_zmatrix, molecule_to_gjf_coords, molecule_to_pdb, molecule_to_xyz,
    zmatrix_to_cartesian,
};

/// Distance threshold below which two nuclei are considered overlapping (Bohr).
const OVERLAPPING_NUCLEI_BOHR: f64 = 1.0e-4;

/// A single atomic center in a molecular system.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Atom {
    pub element: Element,
    /// Effective nuclear charge $Z_A$ (equals atomic number unless ECP/ghost overrides it).
    pub nuclear_charge: f64,
    pub position_bohr: Bohr3,
    pub mass_amu: f64,
    pub frozen: bool,
}

impl Atom {
    /// Create an atom from an [`Element`] and coordinates in Bohr.
    #[must_use]
    pub fn from_bohr(element: Element, position_bohr: Bohr3) -> Self {
        Self {
            element,
            nuclear_charge: f64::from(element.atomic_number),
            position_bohr,
            mass_amu: element.standard_mass_amu,
            frozen: false,
        }
    }

    /// Override the effective nuclear charge (e.g., $Z - N_{\text{core}}$ when an ECP is active).
    #[must_use]
    pub fn with_nuclear_charge(mut self, z_eff: f64) -> Self {
        self.nuclear_charge = z_eff;
        self
    }

    /// Create an atom from an [`Element`] and coordinates in Angstroms.
    #[must_use]
    pub fn from_angstrom(element: Element, xyz_angstrom: [f64; 3]) -> Self {
        Self::from_bohr(element, Bohr3::from_angstrom(xyz_angstrom))
    }
}

/// Complete molecular specification ready for basis assignment and integral evaluation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Molecule {
    pub name: String,
    pub atoms: Vec<Atom>,
    pub charge: Charge,
    pub multiplicity: SpinMultiplicity,
}

impl Molecule {
    /// Construct and validate a molecule.
    ///
    /// Checks non-empty geometry, positive spin multiplicity, non-overlapping nuclei,
    /// positive electron count, and electron/multiplicity spin-parity consistency.
    pub fn new(
        name: impl Into<String>,
        atoms: Vec<Atom>,
        charge: Charge,
        multiplicity: SpinMultiplicity,
    ) -> Result<Self> {
        let mol = Self {
            name: name.into(),
            atoms,
            charge,
            multiplicity,
        };
        mol.validate()?;
        Ok(mol)
    }

    /// Parse a standard `.xyz` format string (coordinates in Angstroms).
    pub fn from_xyz_str(
        name: impl Into<String>,
        xyz: &str,
        charge: Charge,
        multiplicity: SpinMultiplicity,
    ) -> Result<Self> {
        let mut lines = xyz.lines();
        let natoms_line = lines
            .next()
            .ok_or_else(|| EngineError::InvalidGeometry("empty XYZ input".into()))?;
        let natoms: usize = natoms_line.trim().parse().map_err(|_| {
            EngineError::InvalidGeometry(format!("invalid XYZ atom count '{natoms_line}'"))
        })?;
        let comment = lines.next().unwrap_or("").trim();
        let resolved_name = {
            let n = name.into();
            if n.is_empty() { comment.to_string() } else { n }
        };

        let mut atoms = Vec::with_capacity(natoms);
        for line in lines.filter(|l| !l.trim().is_empty()).take(natoms) {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() < 4 {
                return Err(EngineError::InvalidGeometry(format!(
                    "expected 'Symbol X Y Z', got '{line}'"
                )));
            }
            let element = Element::from_symbol(parts[0])?;
            let x: f64 = parts[1]
                .parse()
                .map_err(|_| EngineError::InvalidGeometry(format!("bad x coord '{}'", parts[1])))?;
            let y: f64 = parts[2]
                .parse()
                .map_err(|_| EngineError::InvalidGeometry(format!("bad y coord '{}'", parts[2])))?;
            let z: f64 = parts[3]
                .parse()
                .map_err(|_| EngineError::InvalidGeometry(format!("bad z coord '{}'", parts[3])))?;
            if !x.is_finite() || !y.is_finite() || !z.is_finite() {
                return Err(EngineError::InvalidGeometry(
                    "non-finite atomic coordinate".into(),
                ));
            }
            atoms.push(Atom::from_angstrom(element, [x, y, z]));
        }
        if atoms.len() != natoms {
            return Err(EngineError::InvalidGeometry(format!(
                "XYZ header declared {natoms} atoms, found {}",
                atoms.len()
            )));
        }
        Self::new(resolved_name, atoms, charge, multiplicity)
    }

    /// Validate geometry, electron count, and spin parity.
    pub fn validate(&self) -> Result<()> {
        if self.atoms.is_empty() {
            return Err(EngineError::InvalidGeometry(
                "molecule must contain at least one atom".into(),
            ));
        }
        if self.multiplicity.0 == 0 {
            return Err(EngineError::InvalidGeometry(
                "spin multiplicity must be >= 1".into(),
            ));
        }
        for i in 0..self.atoms.len() {
            for j in (i + 1)..self.atoms.len() {
                let d = self.atoms[i]
                    .position_bohr
                    .distance(self.atoms[j].position_bohr);
                if d < OVERLAPPING_NUCLEI_BOHR {
                    return Err(EngineError::InvalidGeometry(format!(
                        "atoms {i} and {j} are nearly coincident (distance {d:.3e} Bohr)"
                    )));
                }
            }
        }
        let nelec = self.total_electrons()?;
        if nelec <= 0 {
            return Err(EngineError::InvalidGeometry(format!(
                "system has non-positive electron count ({nelec})"
            )));
        }
        let unpaired = i32::from(self.multiplicity.0 - 1);
        if (nelec - unpaired) % 2 != 0 || unpaired > nelec {
            return Err(EngineError::SpinParityMismatch {
                electrons: nelec,
                multiplicity: self.multiplicity.0,
            });
        }
        Ok(())
    }

    /// Total number of explicit electrons $(\sum_A Z^{\text{eff}}_A) - \text{charge}$,
    /// accounting for Effective Core Potentials where `nuclear_charge` equals $Z - N_{\text{core}}$.
    pub fn total_electrons(&self) -> Result<i32> {
        let nuclear_sum: i32 = self
            .atoms
            .iter()
            .map(|a| a.nuclear_charge.round() as i32)
            .sum();
        Ok(nuclear_sum - self.charge.0)
    }

    /// Number of alpha and beta electrons $(N_\alpha, N_\beta)$ consistent with multiplicity.
    pub fn spin_electron_counts(&self) -> Result<(usize, usize)> {
        let nelec = self.total_electrons()?;
        let unpaired = i32::from(self.multiplicity.0 - 1);
        let n_beta = (nelec - unpaired) / 2;
        let n_alpha = n_beta + unpaired;
        Ok((n_alpha as usize, n_beta as usize))
    }

    /// Classical nuclear-nuclear repulsion energy in Hartrees ($E_h$):
    /// $$E_{\text{nn}} = \sum_{A < B} \frac{Z_A Z_B}{|\mathbf{R}_A - \mathbf{R}_B|}$$
    #[must_use]
    pub fn nuclear_repulsion_energy(&self) -> f64 {
        let mut e_nn = 0.0;
        for i in 0..self.atoms.len() {
            for j in (i + 1)..self.atoms.len() {
                let r = self.atoms[i]
                    .position_bohr
                    .distance(self.atoms[j].position_bohr);
                e_nn += self.atoms[i].nuclear_charge * self.atoms[j].nuclear_charge / r;
            }
        }
        e_nn
    }

    /// Classical nuclear dipole moment contribution $\sum_A Z_A \mathbf{R}_A$ (in $e\,a_0$).
    #[must_use]
    pub fn nuclear_dipole_au(&self) -> [f64; 3] {
        let mut mu = [0.0; 3];
        for atom in &self.atoms {
            let z = atom.nuclear_charge;
            mu[0] += z * atom.position_bohr.0[0];
            mu[1] += z * atom.position_bohr.0[1];
            mu[2] += z * atom.position_bohr.0[2];
        }
        mu
    }

    /// Center of nuclear mass in Bohr.
    #[must_use]
    pub fn center_of_mass_bohr(&self) -> Bohr3 {
        let mut total_mass = 0.0;
        let mut weighted = [0.0; 3];
        for atom in &self.atoms {
            total_mass += atom.mass_amu;
            weighted[0] += atom.mass_amu * atom.position_bohr.0[0];
            weighted[1] += atom.mass_amu * atom.position_bohr.0[1];
            weighted[2] += atom.mass_amu * atom.position_bohr.0[2];
        }
        Bohr3::new(
            weighted[0] / total_mass,
            weighted[1] / total_mass,
            weighted[2] / total_mass,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn h2_nuclear_repulsion_exact() {
        let h = Element::from_symbol("H").unwrap();
        let r = 1.4; // Bohr
        let mol = Molecule::new(
            "H2",
            vec![
                Atom::from_bohr(h, Bohr3::new(0.0, 0.0, 0.0)),
                Atom::from_bohr(h, Bohr3::new(0.0, 0.0, r)),
            ],
            Charge(0),
            SpinMultiplicity(1),
        )
        .unwrap();
        assert!((mol.nuclear_repulsion_energy() - 1.0 / 1.4).abs() < 1e-15);
        assert_eq!(mol.spin_electron_counts().unwrap(), (1, 1));
    }

    #[test]
    fn rejects_spin_parity_mismatch() {
        let o = Element::from_symbol("O").unwrap();
        let h = Element::from_symbol("H").unwrap();
        let res = Molecule::new(
            "bad-water",
            vec![
                Atom::from_angstrom(o, [0.0, 0.0, 0.0]),
                Atom::from_angstrom(h, [0.0, 0.757, 0.586]),
                Atom::from_angstrom(h, [0.0, -0.757, 0.586]),
            ],
            Charge(0),
            SpinMultiplicity(2),
        );
        assert!(matches!(res, Err(EngineError::SpinParityMismatch { .. })));
    }
}

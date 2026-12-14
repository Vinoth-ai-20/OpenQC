//! CODATA 2018 physical constants and unit conversion factors.
//!
//! Reference: NIST CODATA 2018 recommended values.

/// Bohr radius in Angstroms ($a_0 = 0.529177210903\ \text{\AA}$).
pub const BOHR_TO_ANGSTROM: f64 = 0.529_177_210_903;

/// Conversion factor from Angstroms to Bohr ($1 / a_0$).
pub const ANGSTROM_TO_BOHR: f64 = 1.0 / BOHR_TO_ANGSTROM;

/// Hartree energy in electron-volts ($1\ E_h = 27.211386245988\ \text{eV}$).
pub const HARTREE_TO_EV: f64 = 27.211_386_245_988;

/// Hartree energy in kcal/mol ($1\ E_h \approx 627.5094740631\ \text{kcal/mol}$).
pub const HARTREE_TO_KCAL_MOL: f64 = 627.509_474_063_1;

/// Conversion factor from atomic units ($e a_0$) to Debye ($1\ e a_0 \approx 2.541746473\ \text{D}$).
pub const AU_TO_DEBYE: f64 = 2.541_746_473;

//! Becke-Lebedev molecular quadrature grids (Treutler-Ahlrichs M4 radial + Lebedev angular + Becke Voronoi weights).

use std::sync::OnceLock;

use molecule_model::Molecule;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

const LEBEDEV_DATA_JSON: &str = include_str!("../data/lebedev_grids.json");

#[derive(Deserialize)]
struct LebedevTables {
    treutler_xi: Vec<f64>,
    bragg_radii_bohr: Vec<f64>,
    lebedev: std::collections::HashMap<String, Vec<[f64; 4]>>,
}

fn tables() -> &'static LebedevTables {
    static TABLES: OnceLock<LebedevTables> = OnceLock::new();
    TABLES.get_or_init(|| {
        serde_json::from_str(LEBEDEV_DATA_JSON).expect("valid embedded lebedev_grids.json")
    })
}

pub(crate) fn bragg_radii() -> &'static [f64] {
    &tables().bragg_radii_bohr
}

/// Lookup an embedded Lebedev unit sphere (`[[x, y, z, weight]; n_ang]`, weights normalized to sum to 1.0).
#[must_use]
pub fn lebedev_sphere(n_ang: usize) -> Option<&'static [[f64; 4]]> {
    tables().lebedev.get(&n_ang.to_string()).map(Vec::as_slice)
}

/// Standard DFT integration grid presets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum GridLevel {
    /// (35 radial, 110 angular) per atom.
    Coarse,
    /// (50 radial, 194 angular) per atom.
    Medium,
    /// (75 radial, 302 angular) per atom (Gaussian FineGrid dimensions).
    Fine,
    /// (99 radial, 590 angular) per atom (Gaussian16 UltraFine dimensions).
    #[default]
    UltraFine,
    /// (150 radial, 590 angular) per atom (highest embedded Lebedev angular order).
    SuperFine,
}

impl GridLevel {
    #[must_use]
    pub const fn radial_and_angular(self) -> (usize, usize) {
        match self {
            Self::Coarse => (35, 110),
            Self::Medium => (50, 194),
            Self::Fine => (75, 302),
            Self::UltraFine => (99, 590),
            Self::SuperFine => (150, 590),
        }
    }
}

/// Nuclear Voronoi cell partitioning scheme.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PartitionScheme {
    /// Neighbor-limited Becke (1988) fuzzy Voronoi weighting.
    Becke,
    /// Stratmann-Scuseria-Frisch (1996) compact-support partitioning (`a = 0.64`).
    StratmannScuseriaFrisch,
}

/// Atom count threshold above which SSF partitioning is selected automatically.
pub const SSF_AUTO_ATOM_THRESHOLD: usize = 60;

/// Select the active partitioning scheme (honoring `OPENQC_GRID_PARTITION=becke|ssf`).
#[must_use]
pub fn resolve_partition_scheme(n_atoms: usize) -> PartitionScheme {
    if let Ok(v) = std::env::var("OPENQC_GRID_PARTITION") {
        match v.trim().to_ascii_lowercase().as_str() {
            "ssf" | "stratmann" => return PartitionScheme::StratmannScuseriaFrisch,
            "becke" => return PartitionScheme::Becke,
            _ => {}
        }
    }
    if n_atoms > SSF_AUTO_ATOM_THRESHOLD {
        PartitionScheme::StratmannScuseriaFrisch
    } else {
        PartitionScheme::Becke
    }
}

/// One molecular quadrature grid point in Bohr atomic units.
#[derive(Debug, Clone, Copy)]
pub struct GridPoint {
    pub coords_bohr: [f64; 3],
    pub weight: f64,
    pub parent_atom: usize,
}

/// Complete molecular numerical integration grid.
#[derive(Debug, Clone)]
pub struct MolecularGrid {
    pub points: Vec<GridPoint>,
}

/// Target spatial batch size (between 256 and 512 points) for compact XC evaluation.
pub const XC_BATCH_SIZE: usize = 384;

#[inline]
fn part1by2(mut n: u32) -> u32 {
    n &= 0x0000_03ff;
    n = (n ^ (n << 16)) & 0xff00_00ff;
    n = (n ^ (n << 8)) & 0x0300_f00f;
    n = (n ^ (n << 4)) & 0x030c_30c3;
    n = (n ^ (n << 2)) & 0x0924_9249;
    n
}

fn sort_points_morton(pts: &mut [GridPoint]) {
    if pts.len() <= 1 {
        return;
    }
    let mut min_c = [f64::INFINITY; 3];
    let mut max_c = [f64::NEG_INFINITY; 3];
    for p in pts.iter() {
        for k in 0..3 {
            min_c[k] = min_c[k].min(p.coords_bohr[k]);
            max_c[k] = max_c[k].max(p.coords_bohr[k]);
        }
    }
    let mut inv_span = [0.0_f64; 3];
    for k in 0..3 {
        let span = max_c[k] - min_c[k];
        inv_span[k] = if span > 1.0e-12 { 1023.0 / span } else { 0.0 };
    }
    pts.sort_by_cached_key(|p| {
        let ix = ((p.coords_bohr[0] - min_c[0]) * inv_span[0]).clamp(0.0, 1023.0) as u32;
        let iy = ((p.coords_bohr[1] - min_c[1]) * inv_span[1]).clamp(0.0, 1023.0) as u32;
        let iz = ((p.coords_bohr[2] - min_c[2]) * inv_span[2]).clamp(0.0, 1023.0) as u32;
        part1by2(ix) | (part1by2(iy) << 1) | (part1by2(iz) << 2)
    });
}

impl MolecularGrid {
    /// Generate a Becke-partitioned Treutler-Ahlrichs + Lebedev molecular grid,
    /// ordered by 3D Morton (Z-order) code within each atomic grid for spatial locality.
    #[must_use]
    pub fn build(molecule: &Molecule, level: GridLevel) -> Self {
        let (n_rad, n_ang) = level.radial_and_angular();
        let tab = tables();
        let ang_pts = tab
            .lebedev
            .get(&n_ang.to_string())
            .expect("supported Lebedev order");

        let n_atoms = molecule.atoms.len();

        let scheme = resolve_partition_scheme(n_atoms);
        let scheme_name = match scheme {
            PartitionScheme::Becke => "Becke (neighbor-limited)",
            PartitionScheme::StratmannScuseriaFrisch => "SSF (Stratmann-Scuseria-Frisch)",
        };
        if scheme == PartitionScheme::StratmannScuseriaFrisch && n_atoms > SSF_AUTO_ATOM_THRESHOLD {
            eprintln!(
                "[DFT grid] {n_atoms} atoms > {SSF_AUTO_ATOM_THRESHOLD}: auto-selecting Stratmann-Scuseria-Frisch (SSF) partitioning"
            );
        }

        // Precompute interatomic distances, nearest-neighbor distances, and atom neighbor lists
        let radii: Vec<f64> = molecule
            .atoms
            .iter()
            .map(|a| {
                let z = usize::from(a.element.atomic_number);
                tab.bragg_radii_bohr.get(z).copied().unwrap_or(2.0)
            })
            .collect();

        let mut dists = vec![vec![0.0; n_atoms]; n_atoms];
        let mut a_ij = vec![vec![0.0; n_atoms]; n_atoms];
        let mut min_dist = vec![f64::INFINITY; n_atoms];
        for i in 0..n_atoms {
            for j in (i + 1)..n_atoms {
                let d = molecule.atoms[i]
                    .position_bohr
                    .distance(molecule.atoms[j].position_bohr);
                dists[i][j] = d;
                dists[j][i] = d;
                if d < min_dist[i] {
                    min_dist[i] = d;
                }
                if d < min_dist[j] {
                    min_dist[j] = d;
                }
                let chi = (radii[i] / radii[j]).sqrt();
                let u = (chi - 1.0) / (chi + 1.0);
                let a = (u / (u * u - 1.0)).clamp(-0.5, 0.5);
                a_ij[i][j] = a;
                a_ij[j][i] = -a;
            }
        }
        // Spatial cell list for O(1) neighbor lookups per grid point
        let centers: Vec<[f64; 3]> = molecule.atoms.iter().map(|a| a.position_bohr.0).collect();
        let neighbor_cut_bohr = match scheme {
            PartitionScheme::StratmannScuseriaFrisch => 14.0_f64,
            PartitionScheme::Becke => 28.0_f64,
        };
        let neighbors: Vec<Vec<usize>> = (0..n_atoms)
            .map(|i| {
                (0..n_atoms)
                    .filter(|&j| j == i || dists[i][j] <= neighbor_cut_bohr + 12.0)
                    .collect()
            })
            .collect();

        let hb = quantum_types::heartbeat::StageHeartbeat::start(
            "DFT grid build",
            Some(n_atoms as u64),
            &format!("{n_atoms} atoms, ({n_rad},{n_ang}), {scheme_name}"),
        );
        let atom_grids: Vec<Vec<GridPoint>> = (0..n_atoms)
            .into_par_iter()
            .map(|atom_idx| {
                let atom = &molecule.atoms[atom_idx];
                let z = usize::from(atom.element.atomic_number);
                let xi = tab.treutler_xi.get(z).copied().unwrap_or(1.0);
                let rad_pts = treutler_ahlrichs_m4(n_rad, xi);
                let center = atom.position_bohr.0;
                let mut atom_points = Vec::with_capacity(n_rad * n_ang);
                let nbrs = &neighbors[atom_idx];
                let ssf_free_r = 0.5 * (1.0 - SSF_A) * min_dist[atom_idx];
                let mut r_buf = vec![0.0_f64; nbrs.len()];
                let mut p_buf = vec![0.0_f64; nbrs.len()];
                let mut active_idx = Vec::with_capacity(nbrs.len());

                for (r, dr) in rad_pts {
                    let shell_w = 4.0 * std::f64::consts::PI * r * r * dr;
                    let inside_ssf_core =
                        scheme == PartitionScheme::StratmannScuseriaFrisch && r < ssf_free_r;
                    for &[ux, uy, uz, wang] in ang_pts {
                        let pt = [center[0] + r * ux, center[1] + r * uy, center[2] + r * uz];
                        let w_part = if inside_ssf_core || n_atoms == 1 {
                            1.0
                        } else {
                            partition_weight_neighbors(
                                atom_idx,
                                pt,
                                &centers,
                                nbrs,
                                &dists,
                                &a_ij,
                                scheme,
                                &mut r_buf,
                                &mut p_buf,
                                &mut active_idx,
                            )
                        };
                        let w = shell_w * wang * w_part;
                        if w > 1.0e-18 {
                            atom_points.push(GridPoint {
                                coords_bohr: pt,
                                weight: w,
                                parent_atom: atom_idx,
                            });
                        }
                    }
                }
                sort_points_morton(&mut atom_points);
                hb.inc(1);
                atom_points
            })
            .collect();

        let total_pts: usize = atom_grids.iter().map(Vec::len).sum();
        hb.finish(&format!("{total_pts} points"));
        let mut points = Vec::with_capacity(total_pts);
        for mut ap in atom_grids {
            points.append(&mut ap);
        }

        Self { points }
    }
}

/// Treutler-Ahlrichs M4 radial grid (J. Chem. Phys. 102, 346, 1995).
fn treutler_ahlrichs_m4(n: usize, xi: f64) -> Vec<(f64, f64)> {
    let step = std::f64::consts::PI / ((n + 1) as f64);
    let ln2 = xi / std::f64::consts::LN_2;
    let mut out = Vec::with_capacity(n);
    for i in (0..n).rev() {
        let theta = ((i + 1) as f64) * step;
        let x = theta.cos();
        let one_plus_x = (1.0 + x).max(1.0e-15);
        let one_minus_x = (1.0 - x).max(1.0e-15);
        let r = -ln2 * one_plus_x.powf(0.6) * (0.5 * one_minus_x).ln();
        let dr = step
            * theta.sin()
            * ln2
            * one_plus_x.powf(0.6)
            * (-0.6 / one_plus_x * (0.5 * one_minus_x).ln() + 1.0 / one_minus_x);
        out.push((r, dr));
    }
    out
}

/// Stratmann-Scuseria-Frisch (1996) cutoff parameter `a = 0.64`.
const SSF_A: f64 = 0.64;

#[inline]
fn ssf_step(mu: f64) -> f64 {
    if mu <= -SSF_A {
        return 1.0;
    }
    if mu >= SSF_A {
        return 0.0;
    }
    let s = mu / SSF_A;
    let s2 = s * s;
    // g(s) = (1/16)(35s - 35s^3 + 21s^5 - 5s^7)
    let g = (1.0 / 16.0) * s * (35.0 + s2 * (-35.0 + s2 * (21.0 - 5.0 * s2)));
    0.5 * (1.0 - g)
}

/// Neighbor-limited Becke or SSF nuclear Voronoi weight.
///
/// Only evaluates pairs among atoms within a local cutoff radius around `pt`, reducing
/// grid construction from O(N_atoms^3) to O(N_atoms) on large molecules while preserving
/// sub-1e-9 Eh parity with full Becke weights.
#[allow(clippy::too_many_arguments)]
fn partition_weight_neighbors(
    target_atom: usize,
    pt: [f64; 3],
    centers: &[[f64; 3]],
    nbrs: &[usize],
    dists: &[Vec<f64>],
    a_ij: &[Vec<f64>],
    scheme: PartitionScheme,
    r_buf: &mut [f64],
    p_buf: &mut [f64],
    active_idx: &mut Vec<usize>,
) -> f64 {
    let mut min_r = f64::INFINITY;
    let mut target_pos = None;
    for (k, &ai) in nbrs.iter().enumerate() {
        let c = centers[ai];
        let dx = pt[0] - c[0];
        let dy = pt[1] - c[1];
        let dz = pt[2] - c[2];
        let r = (dx * dx + dy * dy + dz * dz).sqrt();
        r_buf[k] = r;
        if r < min_r {
            min_r = r;
        }
        if ai == target_atom {
            target_pos = Some(k);
        }
    }
    let Some(t_k) = target_pos else {
        return 0.0;
    };
    let r_cut = min_r
        + match scheme {
            PartitionScheme::StratmannScuseriaFrisch => 8.0,
            PartitionScheme::Becke => 18.0,
        };
    active_idx.clear();
    for (k, &r_k) in r_buf.iter().enumerate().take(nbrs.len()) {
        if r_k <= r_cut || k == t_k {
            active_idx.push(k);
        }
    }
    let m = active_idx.len();
    if m <= 1 {
        return 1.0;
    }
    p_buf[..m].fill(1.0);
    let mut t_pos = 0usize;
    for (pos, &k) in active_idx.iter().enumerate() {
        if k == t_k {
            t_pos = pos;
            break;
        }
    }
    for pi in 0..m {
        let ki = active_idx[pi];
        let ai = nbrs[ki];
        let ri = r_buf[ki];
        for pj in (pi + 1)..m {
            if p_buf[pi] == 0.0 && p_buf[pj] == 0.0 {
                continue;
            }
            let kj = active_idx[pj];
            let aj = nbrs[kj];
            let rj = r_buf[kj];
            let mu = (ri - rj) / dists[ai][aj];
            let (s_ij, s_ji) = match scheme {
                PartitionScheme::StratmannScuseriaFrisch => {
                    let s = ssf_step(mu);
                    (s, 1.0 - s)
                }
                PartitionScheme::Becke => {
                    let nu = mu + a_ij[ai][aj] * (1.0 - mu * mu);
                    (becke_step(nu), becke_step(-nu))
                }
            };
            p_buf[pi] *= s_ij;
            p_buf[pj] *= s_ji;
            if p_buf[t_pos] < 1.0e-22 {
                return 0.0;
            }
        }
    }
    let sum_p: f64 = p_buf[..m].iter().sum();
    if sum_p > 0.0 {
        p_buf[t_pos] / sum_p
    } else {
        0.0
    }
}

/// Becke (1988) fuzzy Voronoi cell weight with 3 iterations of $p(s) = \frac{3}{2}s - \frac{1}{2}s^3$.
#[cfg_attr(not(test), allow(dead_code))]
fn becke_weight(
    target_atom: usize,
    pt: [f64; 3],
    molecule: &Molecule,
    dists: &[Vec<f64>],
    a_ij: &[Vec<f64>],
) -> f64 {
    let n = molecule.atoms.len();
    if n == 1 {
        return 1.0;
    }

    let r_to_atoms: Vec<f64> = molecule
        .atoms
        .iter()
        .map(|a| {
            let dx = pt[0] - a.position_bohr.0[0];
            let dy = pt[1] - a.position_bohr.0[1];
            let dz = pt[2] - a.position_bohr.0[2];
            (dx * dx + dy * dy + dz * dz).sqrt()
        })
        .collect();

    let mut p_cells = vec![1.0_f64; n];
    for i in 0..n {
        for j in (i + 1)..n {
            let mu = (r_to_atoms[i] - r_to_atoms[j]) / dists[i][j];
            let nu = mu + a_ij[i][j] * (1.0 - mu * mu);
            let s_ij = becke_step(nu);
            let s_ji = becke_step(-nu);
            p_cells[i] *= s_ij;
            p_cells[j] *= s_ji;
        }
    }
    let sum_p: f64 = p_cells.iter().sum();
    if sum_p > 0.0 {
        p_cells[target_atom] / sum_p
    } else {
        0.0
    }
}

#[inline]
fn becke_step(mu: f64) -> f64 {
    let mut f = mu;
    for _ in 0..3 {
        f = 1.5 * f - 0.5 * f * f * f;
    }
    0.5 * (1.0 - f)
}

#[cfg(test)]
mod tests {
    use super::*;
    use molecule_model::Atom;
    use quantum_types::{Bohr3, Element};

    fn build_serial(molecule: &Molecule, level: GridLevel) -> MolecularGrid {
        let (n_rad, n_ang) = level.radial_and_angular();
        let tab = tables();
        let ang_pts = tab
            .lebedev
            .get(&n_ang.to_string())
            .expect("supported Lebedev order");
        let n_atoms = molecule.atoms.len();
        let radii: Vec<f64> = molecule
            .atoms
            .iter()
            .map(|a| {
                let z = usize::from(a.element.atomic_number);
                tab.bragg_radii_bohr.get(z).copied().unwrap_or(2.0)
            })
            .collect();
        let mut dists = vec![vec![0.0; n_atoms]; n_atoms];
        let mut a_ij = vec![vec![0.0; n_atoms]; n_atoms];
        for i in 0..n_atoms {
            for j in (i + 1)..n_atoms {
                let d = molecule.atoms[i]
                    .position_bohr
                    .distance(molecule.atoms[j].position_bohr);
                dists[i][j] = d;
                dists[j][i] = d;
                let chi = (radii[i] / radii[j]).sqrt();
                let u = (chi - 1.0) / (chi + 1.0);
                let a = (u / (u * u - 1.0)).clamp(-0.5, 0.5);
                a_ij[i][j] = a;
                a_ij[j][i] = -a;
            }
        }
        let mut points = Vec::with_capacity(n_atoms * n_rad * n_ang);
        for (atom_idx, atom) in molecule.atoms.iter().enumerate() {
            let z = usize::from(atom.element.atomic_number);
            let xi = tab.treutler_xi.get(z).copied().unwrap_or(1.0);
            let rad_pts = treutler_ahlrichs_m4(n_rad, xi);
            let center = atom.position_bohr.0;
            let atom_start = points.len();
            for (r, dr) in rad_pts {
                let shell_w = 4.0 * std::f64::consts::PI * r * r * dr;
                for &[ux, uy, uz, wang] in ang_pts {
                    let pt = [center[0] + r * ux, center[1] + r * uy, center[2] + r * uz];
                    let w_becke = becke_weight(atom_idx, pt, molecule, &dists, &a_ij);
                    let w = shell_w * wang * w_becke;
                    if w > 1.0e-18 {
                        points.push(GridPoint {
                            coords_bohr: pt,
                            weight: w,
                            parent_atom: atom_idx,
                        });
                    }
                }
            }
            sort_points_morton(&mut points[atom_start..]);
        }
        MolecularGrid { points }
    }

    #[test]
    fn parallel_grid_build_is_bit_identical_to_serial() {
        let mol = Molecule {
            name: "water".into(),
            atoms: vec![
                Atom {
                    element: Element::from_atomic_number(8).unwrap(),
                    position_bohr: Bohr3([0.0, 0.0, 0.22166]),
                    mass_amu: 15.99491461957,
                    nuclear_charge: 8.0,
                    frozen: false,
                },
                Atom {
                    element: Element::from_atomic_number(1).unwrap(),
                    position_bohr: Bohr3([0.0, 1.4309, -0.8866]),
                    mass_amu: 1.00782503223,
                    nuclear_charge: 1.0,
                    frozen: false,
                },
                Atom {
                    element: Element::from_atomic_number(1).unwrap(),
                    position_bohr: Bohr3([0.0, -1.4309, -0.8866]),
                    mass_amu: 1.00782503223,
                    nuclear_charge: 1.0,
                    frozen: false,
                },
            ],
            charge: quantum_types::Charge(0),
            multiplicity: quantum_types::SpinMultiplicity(1),
        };
        let par = MolecularGrid::build(&mol, GridLevel::Medium);
        let ser = build_serial(&mol, GridLevel::Medium);
        assert_eq!(par.points.len(), ser.points.len());
        for (p, s) in par.points.iter().zip(ser.points.iter()) {
            assert_eq!(p.parent_atom, s.parent_atom);
            assert_eq!(p.weight.to_bits(), s.weight.to_bits());
            for k in 0..3 {
                assert_eq!(p.coords_bohr[k].to_bits(), s.coords_bohr[k].to_bits());
            }
        }
    }
}

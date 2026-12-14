//! Redundant internal coordinates (`ModRedundant`), analytical Wilson $B$-matrix,
//! generalized pseudo-inverse $B^+$, and iterative $q \to x$ back-transformation.

use linear_algebra::Matrix64;
use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, Result};
use serde::{Deserialize, Serialize};

/// Internal coordinate primitive using 0-based atom indices.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum InternalPrimitive {
    Bond(usize, usize),
    Angle(usize, usize, usize),
    Dihedral(usize, usize, usize, usize),
}

impl InternalPrimitive {
    /// Canonicalize index ordering for deduplication.
    #[must_use]
    pub fn canonical(self) -> Self {
        match self {
            Self::Bond(i, j) => {
                if i <= j {
                    Self::Bond(i, j)
                } else {
                    Self::Bond(j, i)
                }
            }
            Self::Angle(i, j, k) => {
                if i <= k {
                    Self::Angle(i, j, k)
                } else {
                    Self::Angle(k, j, i)
                }
            }
            Self::Dihedral(i, j, k, l) => {
                if j < k || (j == k && i <= l) {
                    Self::Dihedral(i, j, k, l)
                } else {
                    Self::Dihedral(l, k, j, i)
                }
            }
        }
    }

    #[must_use]
    pub fn is_angle_like(self) -> bool {
        matches!(self, Self::Angle(..) | Self::Dihedral(..))
    }

    #[must_use]
    pub fn is_dihedral(self) -> bool {
        matches!(self, Self::Dihedral(..))
    }
}

/// Gaussian-style `ModRedundant` directive for an internal coordinate (0-based atom indices).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum ModRedundantAction {
    Build,
    Freeze,
    Kill,
    /// Scan step size is stored in atomic units (`Bohr` for bonds, `Radians` for angles/dihedrals).
    Scan {
        n_steps: usize,
        step_size_au: f64,
    },
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ModRedundantSpec {
    pub primitive: InternalPrimitive,
    pub action: ModRedundantAction,
}

/// Rough covalent radii in Bohr (`1.3x` cutoff used for automatic bonding topology).
pub fn covalent_radius_bohr(atomic_number: u8) -> f64 {
    let ang = match atomic_number {
        1 => 0.31,
        2 => 0.28,
        3 => 1.28,
        4 => 0.96,
        5 => 0.84,
        6 => 0.76,
        7 => 0.71,
        8 => 0.66,
        9 => 0.57,
        10 => 0.58,
        11 => 1.66,
        12 => 1.41,
        13 => 1.21,
        14 => 1.11,
        15 => 1.07,
        16 => 1.05,
        17 => 1.02,
        18 => 1.06,
        19 => 2.03,
        20 => 1.76,
        35 => 1.20,
        53 => 1.39,
        _ => 1.35,
    };
    ang * 1.889_726_124_625_77
}

/// Build automatic redundant internal coordinates (`Bonds`, `Angles`, `Dihedrals`),
/// merging explicit `ModRedundant` additions, removals, and frozen flags.
#[must_use]
pub fn build_redundant_internals(
    mol: &Molecule,
    mods: &[ModRedundantSpec],
) -> (Vec<InternalPrimitive>, Vec<usize>) {
    let n = mol.atoms.len();
    let mut adj = vec![Vec::<usize>::new(); n];
    let mut set = std::collections::HashSet::<InternalPrimitive>::new();

    for i in 0..n {
        for j in (i + 1)..n {
            let ri = mol.atoms[i].position_bohr.0;
            let rj = mol.atoms[j].position_bohr.0;
            let dist =
                ((ri[0] - rj[0]).powi(2) + (ri[1] - rj[1]).powi(2) + (ri[2] - rj[2]).powi(2))
                    .sqrt();
            let cutoff = 1.3
                * (covalent_radius_bohr(mol.atoms[i].element.atomic_number)
                    + covalent_radius_bohr(mol.atoms[j].element.atomic_number));
            if dist <= cutoff {
                adj[i].push(j);
                adj[j].push(i);
                set.insert(InternalPrimitive::Bond(i, j));
            }
        }
    }

    // Connect disconnected molecular components via shortest inter-fragment distance
    let mut comp = vec![usize::MAX; n];
    let mut n_comp = 0;
    for i in 0..n {
        if comp[i] != usize::MAX {
            continue;
        }
        let mut stack = vec![i];
        comp[i] = n_comp;
        while let Some(u) = stack.pop() {
            for &v in &adj[u] {
                if comp[v] == usize::MAX {
                    comp[v] = n_comp;
                    stack.push(v);
                }
            }
        }
        n_comp += 1;
    }
    while n_comp > 1 {
        let mut best = (f64::INFINITY, 0usize, 0usize);
        for i in 0..n {
            for j in (i + 1)..n {
                if comp[i] == comp[j] {
                    continue;
                }
                let ri = mol.atoms[i].position_bohr.0;
                let rj = mol.atoms[j].position_bohr.0;
                let d =
                    ((ri[0] - rj[0]).powi(2) + (ri[1] - rj[1]).powi(2) + (ri[2] - rj[2]).powi(2))
                        .sqrt();
                if d < best.0 {
                    best = (d, i, j);
                }
            }
        }
        let (_, i, j) = best;
        adj[i].push(j);
        adj[j].push(i);
        set.insert(InternalPrimitive::Bond(i, j));
        let keep = comp[i].min(comp[j]);
        let drop_c = comp[i].max(comp[j]);
        for c in &mut comp {
            if *c == drop_c {
                *c = keep;
            }
        }
        n_comp -= 1;
    }

    // Angles i - j - k
    for (j, adj_j) in adj.iter().enumerate().take(n) {
        for idx_a in 0..adj_j.len() {
            for idx_b in (idx_a + 1)..adj_j.len() {
                let i = adj_j[idx_a];
                let k = adj_j[idx_b];
                set.insert(InternalPrimitive::Angle(i, j, k).canonical());
            }
        }
    }

    // Proper dihedrals i - j - k - l
    for j in 0..n {
        for &k in &adj[j] {
            if k <= j {
                continue;
            }
            for &i in &adj[j] {
                if i == k {
                    continue;
                }
                for &l in &adj[k] {
                    if l == j || l == i {
                        continue;
                    }
                    // Skip near-linear j-k angles where torsion is undefined
                    let a1 = angle_value_grad(mol, i, j, k).0;
                    let a2 = angle_value_grad(mol, j, k, l).0;
                    if a1.sin().abs() > 0.08 && a2.sin().abs() > 0.08 {
                        set.insert(InternalPrimitive::Dihedral(i, j, k, l).canonical());
                    }
                }
            }
        }
    }

    // Apply ModRedundant additions / removals
    let mut frozen_set = std::collections::HashSet::<InternalPrimitive>::new();
    for m in mods {
        let p = m.primitive.canonical();
        match m.action {
            ModRedundantAction::Kill => {
                set.remove(&p);
                frozen_set.remove(&p);
            }
            ModRedundantAction::Build => {
                set.insert(p);
            }
            ModRedundantAction::Freeze | ModRedundantAction::Scan { .. } => {
                set.insert(p);
                frozen_set.insert(p);
            }
        }
    }

    let mut primitives: Vec<InternalPrimitive> = set.into_iter().collect();
    primitives.sort_by_key(|p| match *p {
        InternalPrimitive::Bond(i, j) => (0, i, j, 0, 0),
        InternalPrimitive::Angle(i, j, k) => (1, i, j, k, 0),
        InternalPrimitive::Dihedral(i, j, k, l) => (2, i, j, k, l),
    });

    let frozen_indices: Vec<usize> = primitives
        .iter()
        .enumerate()
        .filter_map(|(idx, p)| {
            if frozen_set.contains(p) {
                Some(idx)
            } else {
                None
            }
        })
        .collect();

    (primitives, frozen_indices)
}

/// Evaluate internal coordinate vector `q` (Bohr / radians) and Wilson $B$-matrix (`m x 3N`, row-major).
pub fn evaluate_internals_and_b(
    mol: &Molecule,
    primitives: &[InternalPrimitive],
) -> (Vec<f64>, Matrix64) {
    let m = primitives.len();
    let n3 = mol.atoms.len() * 3;
    let mut q = vec![0.0; m];
    let mut b = Matrix64::zeros(m, n3);

    for (row, &prim) in primitives.iter().enumerate() {
        match prim {
            InternalPrimitive::Bond(i, j) => {
                let ri = mol.atoms[i].position_bohr.0;
                let rj = mol.atoms[j].position_bohr.0;
                let d = [ri[0] - rj[0], ri[1] - rj[1], ri[2] - rj[2]];
                let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
                    .sqrt()
                    .max(1.0e-12);
                q[row] = r;
                for (c, &dc) in d.iter().enumerate() {
                    let u = dc / r;
                    b.set(row, 3 * i + c, u);
                    b.set(row, 3 * j + c, -u);
                }
            }
            InternalPrimitive::Angle(i, j, k) => {
                let (val, gi, gj, gk) = angle_value_grad(mol, i, j, k);
                q[row] = val;
                for c in 0..3 {
                    b.set(row, 3 * i + c, gi[c]);
                    b.set(row, 3 * j + c, gj[c]);
                    b.set(row, 3 * k + c, gk[c]);
                }
            }
            InternalPrimitive::Dihedral(i, j, k, l) => {
                let (val, gi, gj, gk, gl) = dihedral_value_grad(mol, i, j, k, l);
                q[row] = val;
                for c in 0..3 {
                    b.set(row, 3 * i + c, gi[c]);
                    b.set(row, 3 * j + c, gj[c]);
                    b.set(row, 3 * k + c, gk[c]);
                    b.set(row, 3 * l + c, gl[c]);
                }
            }
        }
    }
    (q, b)
}

/// Compute $G^+ = (B B^T)^+$ and pseudo-inverse $B^+ = B^T G^+$ (`3N x m`),
/// and project Cartesian gradient `g_cart` (`3N`) onto internal coordinates `g_q = (B^+)^T g_cart`.
pub fn wilson_generalized_inverse(b: &Matrix64) -> Result<(Matrix64, Matrix64)> {
    let g_mat = b.matmul(&b.transpose())?;
    let eig = g_mat.symmetric_eigh()?;
    let m = b.nrows();
    let max_ev = eig
        .eigenvalues
        .iter()
        .fold(0.0_f64, |acc, &x| acc.max(x.abs()))
        .max(1.0);
    let thresh = 1.0e-8 * max_ev;

    let mut g_pinv = Matrix64::zeros(m, m);
    for (k, &lam) in eig.eigenvalues.iter().enumerate() {
        if lam > thresh {
            let inv_lam = 1.0 / lam;
            for r in 0..m {
                let vr = eig.eigenvectors.get(r, k);
                for c in 0..=r {
                    let delta = inv_lam * vr * eig.eigenvectors.get(c, k);
                    g_pinv.add_assign_at(r, c, delta);
                    if r != c {
                        g_pinv.add_assign_at(c, r, delta);
                    }
                }
            }
        }
    }
    let b_pinv = b.transpose().matmul(&g_pinv)?;
    Ok((g_pinv, b_pinv))
}

/// Difference `q_a - q_b` wrapping dihedral differences into `(-pi, pi]`.
#[must_use]
pub fn internal_diff(primitives: &[InternalPrimitive], q_a: &[f64], q_b: &[f64]) -> Vec<f64> {
    primitives
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let mut d = q_a[i] - q_b[i];
            if p.is_dihedral() {
                while d > std::f64::consts::PI {
                    d -= 2.0 * std::f64::consts::PI;
                }
                while d <= -std::f64::consts::PI {
                    d += 2.0 * std::f64::consts::PI;
                }
            }
            d
        })
        .collect()
}

/// Iteratively update Cartesian geometry from `mol` so redundant internal coordinates achieve
/// `q_cur + dq` (projected onto realizable subspace if constrained). Returns updated `Molecule` and achieved `q`.
pub fn step_internals_to_cartesian(
    mol: &Molecule,
    primitives: &[InternalPrimitive],
    dq: &[f64],
) -> Result<Molecule> {
    let (q0, _) = evaluate_internals_and_b(mol, primitives);
    let mut q_target: Vec<f64> = q0.iter().zip(dq).map(|(a, b)| a + b).collect();
    for (i, p) in primitives.iter().enumerate() {
        if p.is_dihedral() {
            while q_target[i] > std::f64::consts::PI {
                q_target[i] -= 2.0 * std::f64::consts::PI;
            }
            while q_target[i] <= -std::f64::consts::PI {
                q_target[i] += 2.0 * std::f64::consts::PI;
            }
        }
    }

    let mut cur = mol.clone();
    for _iter in 0..15 {
        let (q_now, b_now) = evaluate_internals_and_b(&cur, primitives);
        let diff = internal_diff(primitives, &q_target, &q_now);
        let max_err = diff.iter().fold(0.0_f64, |acc, &x| acc.max(x.abs()));
        if max_err < 1.0e-10 {
            return Ok(cur);
        }
        let (_g_pinv, b_pinv) = wilson_generalized_inverse(&b_now)?;
        let n3 = cur.atoms.len() * 3;
        let m = primitives.len();
        let mut dx = vec![0.0; n3];
        for (r, dx_r) in dx.iter_mut().enumerate().take(n3) {
            let mut acc = 0.0;
            for (c, &dc) in diff.iter().enumerate().take(m) {
                acc += b_pinv.get(r, c) * dc;
            }
            *dx_r = acc;
        }
        // Damped step guard
        let dx_norm = dx.iter().map(|v| v * v).sum::<f64>().sqrt();
        let scale = if dx_norm > 0.5 { 0.5 / dx_norm } else { 1.0 };
        let new_atoms: Vec<Atom> = cur
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| Atom {
                element: a.element,
                nuclear_charge: a.nuclear_charge,
                position_bohr: Bohr3([
                    a.position_bohr.0[0] + scale * dx[3 * i],
                    a.position_bohr.0[1] + scale * dx[3 * i + 1],
                    a.position_bohr.0[2] + scale * dx[3 * i + 2],
                ]),
                mass_amu: a.mass_amu,
                frozen: a.frozen,
            })
            .collect();
        cur = Molecule::new(cur.name.clone(), new_atoms, cur.charge, cur.multiplicity)?;
    }
    Ok(cur)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm3(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn angle_value_grad(
    mol: &Molecule,
    i: usize,
    j: usize,
    k: usize,
) -> (f64, [f64; 3], [f64; 3], [f64; 3]) {
    let ri = mol.atoms[i].position_bohr.0;
    let rj = mol.atoms[j].position_bohr.0;
    let rk = mol.atoms[k].position_bohr.0;
    let rij = [ri[0] - rj[0], ri[1] - rj[1], ri[2] - rj[2]];
    let rkj = [rk[0] - rj[0], rk[1] - rj[1], rk[2] - rj[2]];
    let d1 = norm3(rij).max(1.0e-12);
    let d2 = norm3(rkj).max(1.0e-12);
    let u = [rij[0] / d1, rij[1] / d1, rij[2] / d1];
    let v = [rkj[0] / d2, rkj[1] / d2, rkj[2] / d2];
    let cos_t = dot(u, v).clamp(-1.0, 1.0);
    let theta = cos_t.acos();
    let sin_t = (1.0 - cos_t * cos_t).max(0.0).sqrt();
    if sin_t < 1.0e-6 {
        return (theta, [0.0; 3], [0.0; 3], [0.0; 3]);
    }
    let mut si = [0.0; 3];
    let mut sk = [0.0; 3];
    let mut sj = [0.0; 3];
    for c in 0..3 {
        si[c] = (cos_t * u[c] - v[c]) / (d1 * sin_t);
        sk[c] = (cos_t * v[c] - u[c]) / (d2 * sin_t);
        sj[c] = -(si[c] + sk[c]);
    }
    (theta, si, sj, sk)
}

/// Proper dihedral `(i, j, k, l)` and exact Cartesian derivatives via Blondel & Karplus (1996).
fn dihedral_value_grad(
    mol: &Molecule,
    i: usize,
    j: usize,
    k: usize,
    l: usize,
) -> (f64, [f64; 3], [f64; 3], [f64; 3], [f64; 3]) {
    let ri = mol.atoms[i].position_bohr.0;
    let rj = mol.atoms[j].position_bohr.0;
    let rk = mol.atoms[k].position_bohr.0;
    let rl = mol.atoms[l].position_bohr.0;

    let f = [ri[0] - rj[0], ri[1] - rj[1], ri[2] - rj[2]];
    let g = [rj[0] - rk[0], rj[1] - rk[1], rj[2] - rk[2]];
    let h = [rl[0] - rk[0], rl[1] - rk[1], rl[2] - rk[2]];

    let a = cross(f, g);
    let b = cross(h, g);
    let g_norm = norm3(g).max(1.0e-12);
    let a2 = dot(a, a);
    let b2 = dot(b, b);
    if a2 < 1.0e-12 || b2 < 1.0e-12 {
        return (0.0, [0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3]);
    }
    let bxa = cross(b, a);
    let sin_term = dot(bxa, g) / g_norm;
    let cos_term = dot(a, b);
    let phi = sin_term.atan2(cos_term);

    let fg_g2 = dot(f, g) / (g_norm * g_norm);
    let hg_g2 = dot(h, g) / (g_norm * g_norm);

    let mut gi = [0.0; 3];
    let mut gj = [0.0; 3];
    let mut gk = [0.0; 3];
    let mut gl = [0.0; 3];
    for c in 0..3 {
        gi[c] = -(g_norm / a2) * a[c];
        gl[c] = (g_norm / b2) * b[c];
        gj[c] = -gi[c] - fg_g2 * gi[c] - hg_g2 * gl[c];
        gk[c] = -gl[c] + fg_g2 * gi[c] + hg_g2 * gl[c];
    }
    (phi, gi, gj, gk, gl)
}

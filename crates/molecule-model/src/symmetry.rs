//! Point-group symmetry detection, standard-orientation reorientation, geometry symmetrization,
//! and Abelian character-table helpers (`M5`).
//!
//! No integral symmetry speedup is performed here; symmetry detection is purely diagnostic and
//! labeling unless the user explicitly requests `Symmetry=Reorient` or `Symmetry=Symmetrize`.

use quantum_types::{ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, Bohr3};
use serde::{Deserialize, Serialize};

use crate::Molecule;

/// User-selectable symmetry detection tolerance mode (`Symmetry=Off|Loose|Standard|Tight`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum SymmetryMode {
    Off,
    /// Tolerance `1.0e-2` Å.
    Loose,
    /// Tolerance `1.0e-4` Å (default).
    #[default]
    Standard,
    /// Tolerance `1.0e-6` Å.
    Tight,
}

impl SymmetryMode {
    #[must_use]
    pub const fn tolerance_ang(self) -> f64 {
        match self {
            Self::Off => 0.0,
            Self::Loose => 1.0e-2,
            Self::Standard => 1.0e-4,
            Self::Tight => 1.0e-6,
        }
    }

    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Off => "off",
            Self::Loose => "loose",
            Self::Standard => "standard",
            Self::Tight => "tight",
        }
    }

    #[must_use]
    pub fn from_keyword(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "off" | "none" | "nosymm" | "nosym" => Some(Self::Off),
            "loose" => Some(Self::Loose),
            "standard" | "std" | "normal" | "on" => Some(Self::Standard),
            "tight" | "very_tight" | "verytight" => Some(Self::Tight),
            _ => None,
        }
    }
}

/// Summary of molecular point-group symmetry stored in logs and `results.json` (additive schema-1 field).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SymmetryReport {
    pub point_group: String,
    pub mode: String,
    pub tolerance_ang: f64,
    pub is_linear: bool,
    pub has_inversion: bool,
    pub principal_axis_order: Option<usize>,
    pub symmetry_number: usize,
    pub reoriented: bool,
    pub symmetrized: bool,
    /// Optional 3×3 orientation rotation matrix mapping input frame → standard frame (row-major).
    pub standard_axes: [[f64; 3]; 3],
    /// Center of mass in Bohr in the input frame.
    pub center_of_mass_bohr: [f64; 3],
}

type Mat3 = [[f64; 3]; 3];

#[inline]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

#[inline]
fn normalize(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    if n < 1.0e-10 {
        None
    } else {
        Some([a[0] / n, a[1] / n, a[2] / n])
    }
}

#[inline]
fn mat_vec(m: &Mat3, v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

fn mat_mul(a: &Mat3, b: &Mat3) -> Mat3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    c
}

fn rotation_matrix(axis: [f64; 3], angle: f64) -> Mat3 {
    let [x, y, z] = axis;
    let c = angle.cos();
    let s = angle.sin();
    let t = 1.0 - c;
    [
        [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
    ]
}

fn reflection_matrix(normal: [f64; 3]) -> Mat3 {
    let [x, y, z] = normal;
    [
        [1.0 - 2.0 * x * x, -2.0 * x * y, -2.0 * x * z],
        [-2.0 * x * y, 1.0 - 2.0 * y * y, -2.0 * y * z],
        [-2.0 * x * z, -2.0 * y * z, 1.0 - 2.0 * z * z],
    ]
}

fn inversion_matrix() -> Mat3 {
    [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]]
}

fn identity_matrix() -> Mat3 {
    [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
}

fn improper_rotation(axis: [f64; 3], order: usize) -> Mat3 {
    let r = rotation_matrix(axis, 2.0 * std::f64::consts::PI / order as f64);
    let s = reflection_matrix(axis);
    mat_mul(&s, &r)
}

/// Exact 3×3 symmetric Jacobi eigensolver returning eigenvalues ascending and column eigenvectors.
fn jacobi_3x3(mut a: Mat3) -> ([f64; 3], [[f64; 3]; 3]) {
    let mut v = identity_matrix();
    for _ in 0..64 {
        let mut p = 0;
        let mut q = 1;
        let mut max_off = a[0][1].abs();
        if a[0][2].abs() > max_off {
            p = 0;
            q = 2;
            max_off = a[0][2].abs();
        }
        if a[1][2].abs() > max_off {
            p = 1;
            q = 2;
            max_off = a[1][2].abs();
        }
        if max_off < 1.0e-15 {
            break;
        }
        let app = a[p][p];
        let aqq = a[q][q];
        let apq = a[p][q];
        let phi = 0.5 * (2.0 * apq).atan2(aqq - app);
        let c = phi.cos();
        let s = phi.sin();
        for k in 0..3 {
            if k != p && k != q {
                let akp = a[k][p];
                let akq = a[k][q];
                a[k][p] = c * akp - s * akq;
                a[p][k] = a[k][p];
                a[k][q] = s * akp + c * akq;
                a[q][k] = a[k][q];
            }
        }
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        a[p][q] = 0.0;
        a[q][p] = 0.0;
        for row in &mut v {
            let vp = row[p];
            let vq = row[q];
            row[p] = c * vp - s * vq;
            row[q] = s * vp + c * vq;
        }
    }
    let mut vals = [a[0][0], a[1][1], a[2][2]];
    let mut cols = [
        [v[0][0], v[1][0], v[2][0]],
        [v[0][1], v[1][1], v[2][1]],
        [v[0][2], v[1][2], v[2][2]],
    ];
    for i in 0..3 {
        for j in (i + 1)..3 {
            if vals[j] < vals[i] {
                vals.swap(i, j);
                cols.swap(i, j);
            }
        }
    }
    // Enforce right-handed frame
    if dot(cross(cols[0], cols[1]), cols[2]) < 0.0 {
        cols[2] = [-cols[2][0], -cols[2][1], -cols[2][2]];
    }
    (vals, cols)
}

fn is_sym_op(coords: &[[f64; 3]], zs: &[u8], op: &Mat3, tol: f64) -> bool {
    let n = coords.len();
    let tol2 = tol * tol;
    let mut used = vec![false; n];
    for i in 0..n {
        let p = mat_vec(op, coords[i]);
        let mut found = None;
        for j in 0..n {
            if used[j] || zs[j] != zs[i] {
                continue;
            }
            let dx = p[0] - coords[j][0];
            let dy = p[1] - coords[j][1];
            let dz = p[2] - coords[j][2];
            if dx * dx + dy * dy + dz * dz <= tol2 {
                found = Some(j);
                break;
            }
        }
        if let Some(j) = found {
            used[j] = true;
        } else {
            return false;
        }
    }
    true
}

fn sym_op_perm(coords: &[[f64; 3]], zs: &[u8], op: &Mat3, tol: f64) -> Option<Vec<usize>> {
    let n = coords.len();
    let tol2 = tol * tol;
    let mut perm = vec![0_usize; n];
    let mut used = vec![false; n];
    for i in 0..n {
        let p = mat_vec(op, coords[i]);
        let mut found = None;
        for j in 0..n {
            if used[j] || zs[j] != zs[i] {
                continue;
            }
            let dx = p[0] - coords[j][0];
            let dy = p[1] - coords[j][1];
            let dz = p[2] - coords[j][2];
            if dx * dx + dy * dy + dz * dz <= tol2 {
                found = Some(j);
                break;
            }
        }
        let j = found?;
        used[j] = true;
        perm[i] = j;
    }
    Some(perm)
}

fn push_unique_axis(axes: &mut Vec<[f64; 3]>, v: [f64; 3]) {
    let Some(u) = normalize(v) else {
        return;
    };
    for a in axes.iter() {
        if dot(*a, u).abs() > 1.0 - 1.0e-5 {
            return;
        }
    }
    axes.push(u);
}

fn collect_candidate_axes(
    coords: &[[f64; 3]],
    zs: &[u8],
    principal: &[[f64; 3]; 3],
) -> Vec<[f64; 3]> {
    let mut axes = Vec::new();
    for p in principal {
        push_unique_axis(&mut axes, *p);
    }
    let n = coords.len();
    for c in coords {
        push_unique_axis(&mut axes, *c);
    }
    if n <= 36 {
        for i in 0..n {
            for j in (i + 1)..n {
                if zs[i] == zs[j] {
                    push_unique_axis(
                        &mut axes,
                        [
                            coords[i][0] + coords[j][0],
                            coords[i][1] + coords[j][1],
                            coords[i][2] + coords[j][2],
                        ],
                    );
                    push_unique_axis(
                        &mut axes,
                        [
                            coords[i][0] - coords[j][0],
                            coords[i][1] - coords[j][1],
                            coords[i][2] - coords[j][2],
                        ],
                    );
                }
                push_unique_axis(&mut axes, cross(coords[i], coords[j]));
            }
        }
        // Face normals / 3-atom centroids for tetrahedral/octahedral/icosahedral molecules
        if n <= 16 {
            for i in 0..n {
                for j in (i + 1)..n {
                    for k in (j + 1)..n {
                        if zs[i] == zs[j] && zs[j] == zs[k] {
                            push_unique_axis(
                                &mut axes,
                                [
                                    coords[i][0] + coords[j][0] + coords[k][0],
                                    coords[i][1] + coords[j][1] + coords[k][1],
                                    coords[i][2] + coords[j][2] + coords[k][2],
                                ],
                            );
                        }
                    }
                }
            }
        }
    }
    axes
}

fn com_and_centered(mol: &Molecule) -> ([f64; 3], Vec<[f64; 3]>, Vec<u8>, Vec<f64>) {
    let mut com = [0.0; 3];
    let mut m_tot = 0.0;
    let mut zs = Vec::new();
    let mut masses = Vec::new();
    let mut raw = Vec::new();
    for a in &mol.atoms {
        if a.element.atomic_number == 0 {
            continue;
        }
        let p = [
            a.position_bohr.0[0] * BOHR_TO_ANGSTROM,
            a.position_bohr.0[1] * BOHR_TO_ANGSTROM,
            a.position_bohr.0[2] * BOHR_TO_ANGSTROM,
        ];
        let m = a.mass_amu.max(1.0e-6);
        com[0] += m * p[0];
        com[1] += m * p[1];
        com[2] += m * p[2];
        m_tot += m;
        zs.push(a.element.atomic_number);
        masses.push(m);
        raw.push(p);
    }
    if m_tot > 0.0 {
        com[0] /= m_tot;
        com[1] /= m_tot;
        com[2] /= m_tot;
    }
    let centered: Vec<[f64; 3]> = raw
        .into_iter()
        .map(|p| [p[0] - com[0], p[1] - com[1], p[2] - com[2]])
        .collect();
    (com, centered, zs, masses)
}

fn inertia_tensor(coords: &[[f64; 3]], masses: &[f64]) -> Mat3 {
    let mut it = [[0.0; 3]; 3];
    for (p, &m) in coords.iter().zip(masses.iter()) {
        let r2 = dot(*p, *p);
        for i in 0..3 {
            for j in 0..3 {
                let d = if i == j { r2 } else { 0.0 };
                it[i][j] += m * (d - p[i] * p[j]);
            }
        }
    }
    it
}

fn orthonormal_frame_with_z(z: [f64; 3]) -> Mat3 {
    let ref_v = if z[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let x = normalize(cross(ref_v, z)).unwrap_or([1.0, 0.0, 0.0]);
    let y = normalize(cross(z, x)).unwrap_or([0.0, 1.0, 0.0]);
    [x, y, z]
}

/// Detect the molecular point group and orientation metadata.
#[must_use]
pub fn analyze_symmetry(mol: &Molecule, mode: SymmetryMode) -> SymmetryReport {
    let (com_ang, coords, zs, masses) = com_and_centered(mol);
    let com_bohr = [
        com_ang[0] * ANGSTROM_TO_BOHR,
        com_ang[1] * ANGSTROM_TO_BOHR,
        com_ang[2] * ANGSTROM_TO_BOHR,
    ];
    if mode == SymmetryMode::Off || coords.is_empty() {
        return SymmetryReport {
            point_group: if coords.is_empty() {
                "C1".into()
            } else {
                "C1 (symmetry=off)".into()
            },
            mode: mode.label().into(),
            tolerance_ang: mode.tolerance_ang(),
            is_linear: false,
            has_inversion: false,
            principal_axis_order: None,
            symmetry_number: 1,
            reoriented: false,
            symmetrized: false,
            standard_axes: identity_matrix(),
            center_of_mass_bohr: com_bohr,
        };
    }

    let tol = mode.tolerance_ang();
    if coords.len() == 1 {
        return SymmetryReport {
            point_group: "Kh".into(),
            mode: mode.label().into(),
            tolerance_ang: tol,
            is_linear: false,
            has_inversion: true,
            principal_axis_order: None,
            symmetry_number: 1,
            reoriented: false,
            symmetrized: false,
            standard_axes: identity_matrix(),
            center_of_mass_bohr: com_bohr,
        };
    }

    let it = inertia_tensor(&coords, &masses);
    let (evals, evecs) = jacobi_3x3(it);
    let has_i = is_sym_op(&coords, &zs, &inversion_matrix(), tol);

    // Linear check
    let i_max = evals[2].max(1.0e-12);
    if evals[0] <= 1.0e-4 * i_max {
        let z = evecs[0];
        let pg = if has_i { "Dinfh" } else { "Cinfv" };
        let sigma = if has_i { 2 } else { 1 };
        return SymmetryReport {
            point_group: pg.into(),
            mode: mode.label().into(),
            tolerance_ang: tol,
            is_linear: true,
            has_inversion: has_i,
            principal_axis_order: None,
            symmetry_number: sigma,
            reoriented: false,
            symmetrized: false,
            standard_axes: orthonormal_frame_with_z(z),
            center_of_mass_bohr: com_bohr,
        };
    }

    let axes = collect_candidate_axes(&coords, &zs, &evecs);

    // Check spherical tops: Ih/I, Oh/O, Td/T
    if (evals[2] - evals[0]) <= 1.0e-2 * i_max {
        let mut n_c5 = 0usize;
        let mut n_c4 = 0usize;
        let mut n_c3 = 0usize;
        for &ax in &axes {
            if is_sym_op(
                &coords,
                &zs,
                &rotation_matrix(ax, 2.0 * std::f64::consts::PI / 5.0),
                tol,
            ) {
                n_c5 += 1;
            }
            if is_sym_op(
                &coords,
                &zs,
                &rotation_matrix(ax, 2.0 * std::f64::consts::PI / 4.0),
                tol,
            ) {
                n_c4 += 1;
            }
            if is_sym_op(
                &coords,
                &zs,
                &rotation_matrix(ax, 2.0 * std::f64::consts::PI / 3.0),
                tol,
            ) {
                n_c3 += 1;
            }
        }
        let has_any_sigma = axes
            .iter()
            .any(|&ax| is_sym_op(&coords, &zs, &reflection_matrix(ax), tol));
        if n_c5 >= 6 {
            let (pg, sigma) = if has_i { ("Ih", 60) } else { ("I", 60) };
            return SymmetryReport {
                point_group: pg.into(),
                mode: mode.label().into(),
                tolerance_ang: tol,
                is_linear: false,
                has_inversion: has_i,
                principal_axis_order: Some(5),
                symmetry_number: sigma,
                reoriented: false,
                symmetrized: false,
                standard_axes: [evecs[0], evecs[1], evecs[2]],
                center_of_mass_bohr: com_bohr,
            };
        }
        if n_c4 >= 3 {
            let (pg, sigma) = if has_i { ("Oh", 24) } else { ("O", 24) };
            return SymmetryReport {
                point_group: pg.into(),
                mode: mode.label().into(),
                tolerance_ang: tol,
                is_linear: false,
                has_inversion: has_i,
                principal_axis_order: Some(4),
                symmetry_number: sigma,
                reoriented: false,
                symmetrized: false,
                standard_axes: [evecs[0], evecs[1], evecs[2]],
                center_of_mass_bohr: com_bohr,
            };
        }
        if n_c3 >= 4 {
            let (pg, sigma) = if has_any_sigma { ("Td", 12) } else { ("T", 12) };
            return SymmetryReport {
                point_group: pg.into(),
                mode: mode.label().into(),
                tolerance_ang: tol,
                is_linear: false,
                has_inversion: has_i,
                principal_axis_order: Some(3),
                symmetry_number: sigma,
                reoriented: false,
                symmetrized: false,
                standard_axes: [evecs[0], evecs[1], evecs[2]],
                center_of_mass_bohr: com_bohr,
            };
        }
    }

    // Find highest-order proper rotation axis C_n (n = 6, 5, 4, 3, 2)
    let mut best_n = 1usize;
    let mut best_axis = evecs[2];
    for order in (2..=6).rev() {
        let angle = 2.0 * std::f64::consts::PI / order as f64;
        if let Some(&ax) = axes
            .iter()
            .find(|&&a| is_sym_op(&coords, &zs, &rotation_matrix(a, angle), tol))
        {
            best_n = order;
            best_axis = ax;
            break;
        }
    }

    if best_n == 1 {
        let has_sigma = axes
            .iter()
            .any(|&ax| is_sym_op(&coords, &zs, &reflection_matrix(ax), tol));
        let pg = if has_i {
            "Ci"
        } else if has_sigma {
            "Cs"
        } else {
            "C1"
        };
        return SymmetryReport {
            point_group: pg.into(),
            mode: mode.label().into(),
            tolerance_ang: tol,
            is_linear: false,
            has_inversion: has_i,
            principal_axis_order: None,
            symmetry_number: 1,
            reoriented: false,
            symmetrized: false,
            standard_axes: [evecs[0], evecs[1], evecs[2]],
            center_of_mass_bohr: com_bohr,
        };
    }

    // Analyze operations relative to principal axis best_axis
    let has_sigma_h = is_sym_op(&coords, &zs, &reflection_matrix(best_axis), tol);
    let mut c2_perp_count = 0usize;
    let mut sigma_v_count = 0usize;
    for &ax in &axes {
        if dot(ax, best_axis).abs() > 1.0e-3 {
            continue;
        }
        if is_sym_op(
            &coords,
            &zs,
            &rotation_matrix(ax, std::f64::consts::PI),
            tol,
        ) {
            c2_perp_count += 1;
        }
        if is_sym_op(&coords, &zs, &reflection_matrix(ax), tol) {
            sigma_v_count += 1;
        }
    }
    let has_s2n = is_sym_op(&coords, &zs, &improper_rotation(best_axis, 2 * best_n), tol);

    let (pg, sigma) = if c2_perp_count >= best_n {
        if has_sigma_h {
            (format!("D{best_n}h"), 2 * best_n)
        } else if has_s2n || sigma_v_count >= best_n {
            (format!("D{best_n}d"), 2 * best_n)
        } else {
            (format!("D{best_n}"), 2 * best_n)
        }
    } else if has_sigma_h {
        (format!("C{best_n}h"), best_n)
    } else if sigma_v_count >= 1 {
        (format!("C{best_n}v"), best_n)
    } else if has_s2n {
        (format!("S{}", 2 * best_n), best_n)
    } else {
        (format!("C{best_n}"), best_n)
    };

    SymmetryReport {
        point_group: pg,
        mode: mode.label().into(),
        tolerance_ang: tol,
        is_linear: false,
        has_inversion: has_i,
        principal_axis_order: Some(best_n),
        symmetry_number: sigma,
        reoriented: false,
        symmetrized: false,
        standard_axes: orthonormal_frame_with_z(best_axis),
        center_of_mass_bohr: com_bohr,
    }
}

/// Reorient a copy of `mol` into its detected standard frame (COM at origin, principal axis along `z`).
#[must_use]
pub fn reorient_molecule(mol: &Molecule, mode: SymmetryMode) -> (Molecule, SymmetryReport) {
    let mut rep = analyze_symmetry(mol, mode);
    if mode == SymmetryMode::Off {
        return (mol.clone(), rep);
    }
    let mut out = mol.clone();
    let [ex, ey, ez] = rep.standard_axes;
    let com = rep.center_of_mass_bohr;
    for a in &mut out.atoms {
        let p = [
            a.position_bohr.0[0] - com[0],
            a.position_bohr.0[1] - com[1],
            a.position_bohr.0[2] - com[2],
        ];
        a.position_bohr = Bohr3([dot(ex, p), dot(ey, p), dot(ez, p)]);
    }
    rep.reoriented = true;
    (out, rep)
}

/// Project `mol` onto the average of its symmetry-equivalent images under its detected principal
/// operations (currently exact `C2v`/`Cs`/`Ci`/`D2h` generator closure via `sym_op_perm`).
#[must_use]
pub fn symmetrize_molecule(mol: &Molecule, mode: SymmetryMode) -> (Molecule, SymmetryReport) {
    let mut rep = analyze_symmetry(mol, mode);
    if mode == SymmetryMode::Off {
        return (mol.clone(), rep);
    }
    let tol = mode.tolerance_ang();
    let (com_ang, coords, zs, masses) = com_and_centered(mol);
    if coords.is_empty() {
        return (mol.clone(), rep);
    }
    let it = inertia_tensor(&coords, &masses);
    let (_, evecs) = jacobi_3x3(it);
    let axes = collect_candidate_axes(&coords, &zs, &evecs);

    let mut ops: Vec<Mat3> = vec![identity_matrix()];
    let mut perms: Vec<Vec<usize>> = vec![(0..coords.len()).collect()];
    let candidates = {
        let mut c = vec![inversion_matrix()];
        for &ax in &axes {
            c.push(reflection_matrix(ax));
            c.push(rotation_matrix(ax, std::f64::consts::PI));
        }
        c
    };
    for op in candidates {
        if let Some(perm) = sym_op_perm(&coords, &zs, &op, tol) {
            ops.push(op);
            perms.push(perm);
        }
    }

    let n = coords.len();
    let mut avg = vec![[0.0_f64; 3]; n];
    for (op, perm) in ops.iter().zip(perms.iter()) {
        for i in 0..n {
            // op * coords[i] maps to atom perm[i], so op^-1 * coords[perm[i]] ~= coords[i]
            // All ops above are involutions (op = op^-1).
            let mapped = mat_vec(op, coords[perm[i]]);
            avg[i][0] += mapped[0];
            avg[i][1] += mapped[1];
            avg[i][2] += mapped[2];
        }
    }
    let scale = 1.0 / ops.len() as f64;
    let mut out = mol.clone();
    let mut ri = 0usize;
    for a in &mut out.atoms {
        if a.element.atomic_number == 0 {
            continue;
        }
        a.position_bohr = Bohr3([
            (avg[ri][0] * scale + com_ang[0]) * ANGSTROM_TO_BOHR,
            (avg[ri][1] * scale + com_ang[1]) * ANGSTROM_TO_BOHR,
            (avg[ri][2] * scale + com_ang[2]) * ANGSTROM_TO_BOHR,
        ]);
        ri += 1;
    }
    rep.symmetrized = true;
    (out, rep)
}

/// Format a concise orbital irrep label string for a molecular orbital given its AO-level
/// symmetry group (`"A"` fallback for non-Abelian groups without full projection).
#[must_use]
pub fn default_irrep_label_for_group(point_group: &str) -> &'static str {
    match point_group {
        "C1" => "a",
        "Cs" => "a'",
        "Ci" | "C2h" | "D2h" => "ag",
        "C2" | "D2" => "a",
        "C2v" | "C3v" | "C4v" | "C5v" | "C6v" => "a1",
        "D3h" | "D4h" | "D5h" | "D6h" => "a1g",
        "Td" | "Oh" | "Ih" => "a1",
        _ => "a",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Atom;
    use quantum_types::{Charge, Element, SpinMultiplicity};

    fn make_mol(name: &str, atoms: &[(&str, f64, f64, f64)]) -> Molecule {
        let mut out = Vec::new();
        for &(sym, x, y, z) in atoms {
            let el = Element::from_symbol(sym).unwrap();
            out.push(Atom::from_angstrom(el, [x, y, z]));
        }
        Molecule::new(name, out, Charge(0), SpinMultiplicity(1)).unwrap()
    }

    #[test]
    fn detects_all_requested_point_groups() {
        let h2o = make_mol(
            "H2O",
            &[
                ("O", 0.0, 0.0, 0.1173),
                ("H", 0.0, 0.7572, -0.4692),
                ("H", 0.0, -0.7572, -0.4692),
            ],
        );
        assert_eq!(
            analyze_symmetry(&h2o, SymmetryMode::Standard).point_group,
            "C2v"
        );

        let nh3 = make_mol(
            "NH3",
            &[
                ("N", 0.0, 0.0, 0.116),
                ("H", 0.9397, 0.0, -0.271),
                ("H", -0.46985, 0.813804, -0.271),
                ("H", -0.46985, -0.813804, -0.271),
            ],
        );
        assert_eq!(
            analyze_symmetry(&nh3, SymmetryMode::Standard).point_group,
            "C3v"
        );

        let ch4 = make_mol(
            "CH4",
            &[
                ("C", 0.0, 0.0, 0.0),
                ("H", 0.629118, 0.629118, 0.629118),
                ("H", -0.629118, -0.629118, 0.629118),
                ("H", -0.629118, 0.629118, -0.629118),
                ("H", 0.629118, -0.629118, -0.629118),
            ],
        );
        assert_eq!(
            analyze_symmetry(&ch4, SymmetryMode::Standard).point_group,
            "Td"
        );

        let r_c = 1.396;
        let r_h = 2.480;
        let mut bz = Vec::new();
        for k in 0..6 {
            let a = k as f64 * std::f64::consts::PI / 3.0;
            bz.push(("C", r_c * a.cos(), r_c * a.sin(), 0.0));
            bz.push(("H", r_h * a.cos(), r_h * a.sin(), 0.0));
        }
        let benzene = make_mol("C6H6", &bz);
        assert_eq!(
            analyze_symmetry(&benzene, SymmetryMode::Standard).point_group,
            "D6h"
        );

        let co2 = make_mol(
            "CO2",
            &[
                ("C", 0.0, 0.0, 0.0),
                ("O", 0.0, 0.0, 1.16),
                ("O", 0.0, 0.0, -1.16),
            ],
        );
        assert_eq!(
            analyze_symmetry(&co2, SymmetryMode::Standard).point_group,
            "Dinfh"
        );

        let sf6 = make_mol(
            "SF6",
            &[
                ("S", 0.0, 0.0, 0.0),
                ("F", 1.56, 0.0, 0.0),
                ("F", -1.56, 0.0, 0.0),
                ("F", 0.0, 1.56, 0.0),
                ("F", 0.0, -1.56, 0.0),
                ("F", 0.0, 0.0, 1.56),
                ("F", 0.0, 0.0, -1.56),
            ],
        );
        assert_eq!(
            analyze_symmetry(&sf6, SymmetryMode::Standard).point_group,
            "Oh"
        );

        let chiral = make_mol(
            "CHBrClF",
            &[
                ("C", 0.0, 0.0, 0.0),
                ("H", 0.63, 0.63, 0.63),
                ("F", -0.78, -0.78, 0.78),
                ("Cl", -1.02, 1.02, -1.02),
                ("Br", 1.12, -1.12, -1.12),
            ],
        );
        assert_eq!(
            analyze_symmetry(&chiral, SymmetryMode::Standard).point_group,
            "C1"
        );
    }

    #[test]
    fn tolerance_modes_and_symmetrize_work() {
        let perturbed = make_mol(
            "H2O_pert",
            &[
                ("O", 0.0, 0.0, 0.1173),
                ("H", 0.0, 0.7572, -0.4692),
                ("H", 0.0, -0.7552, -0.4692),
            ],
        );
        assert_eq!(
            analyze_symmetry(&perturbed, SymmetryMode::Tight).point_group,
            "Cs"
        );
        assert_eq!(
            analyze_symmetry(&perturbed, SymmetryMode::Loose).point_group,
            "C2v"
        );
        let (sym_mol, rep) = symmetrize_molecule(&perturbed, SymmetryMode::Loose);
        assert!(rep.symmetrized);
        assert_eq!(
            analyze_symmetry(&sym_mol, SymmetryMode::Tight).point_group,
            "C2v"
        );
        assert_eq!(analyze_symmetry(&perturbed, SymmetryMode::Off).mode, "off");
    }
}

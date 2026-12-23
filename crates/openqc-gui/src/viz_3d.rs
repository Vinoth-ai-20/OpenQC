//! Interactive 3D Results & Scientific Graph Visualizer rendered directly with `egui::Painter`:
//! 1. 3D Molecule + Forces + Dipole + Animated Vibrational Modes + Lorentzian IR Spectrum
//! 2. 3D Optimization Potential Energy Landscape Surface & Trajectory
//! 3. 3D Volumetric Orbital / Density / Spin / ESP Isosurface Point-Cloud
//! 4. 3D SCF Convergence Trajectory & MO Energy Level Diagram

use eframe::egui::{self, Color32, Pos2, Rect, RichText, Stroke, Vec2};
use egui_plot::{Line, Plot, PlotPoints};
use geometry_optimizer::OptStepRecord;
use molecule_model::Molecule;
use output_writer::CubeData;
use quantum_types::constants::BOHR_TO_ANGSTROM;
use vibrations::FrequencyResult;

use crate::help_catalog::{HelpSystemState, HelpTopic};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VizMode {
    StructureAndModes,
    OptLandscape3D,
    VolumetricIsosurface3D,
    ScfLandscape3D,
    SpectraAndReactionPath,
}

pub struct Viz3dState {
    pub mode: VizMode,
    pub yaw: f32,
    pub pitch: f32,
    pub zoom: f32,
    pub pan: Vec2,
    pub show_labels: bool,
    pub show_dipole: bool,
    pub show_forces: bool,
    pub selected_vib_mode: usize,
    pub animate_vib: bool,
    pub vib_phase: f32,
    pub vib_amplitude: f32,
    pub iso_threshold: f64,
    pub iso_point_stride: usize,
}

impl Default for Viz3dState {
    fn default() -> Self {
        Self {
            mode: VizMode::StructureAndModes,
            yaw: 0.55,
            pitch: 0.35,
            zoom: 1.0,
            pan: Vec2::ZERO,
            show_labels: true,
            show_dipole: true,
            show_forces: true,
            selected_vib_mode: 0,
            animate_vib: true,
            vib_phase: 0.0,
            vib_amplitude: 0.45,
            iso_threshold: 0.03,
            iso_point_stride: 1,
        }
    }
}

/// Complete snapshot of the latest finished calculation passed to 3D visualization.
#[derive(Debug, Clone, Default)]
pub struct ActiveResultsSnapshot {
    pub molecule: Option<Molecule>,
    pub total_energy_ha: Option<f64>,
    pub dipole_au: Option<[f64; 3]>,
    pub gradient_au: Option<Vec<[f64; 3]>>,
    pub scf_energies: Vec<f64>,
    pub scf_rms_dp: Vec<f64>,
    pub opt_steps: Vec<OptStepRecord>,
    pub freq_result: Option<FrequencyResult>,
    pub orbital_energies_ha: Vec<f64>,
    pub n_occ: usize,
    pub active_cube: Option<CubeData>,
    pub scan_points: Vec<(f64, f64)>,
    pub irc_points: Vec<(f64, f64)>,
    pub nmr_shieldings: Vec<(String, f64)>,
    pub raman_modes: Vec<(f64, f64)>,
    pub esp_charges: Vec<(String, f64)>,
}

impl Viz3dState {
    pub fn reset_camera(&mut self) {
        self.yaw = 0.55;
        self.pitch = 0.35;
        self.zoom = 1.0;
        self.pan = Vec2::ZERO;
    }

    pub fn ui(
        &mut self,
        ui: &mut egui::Ui,
        snap: &ActiveResultsSnapshot,
        help: &mut HelpSystemState,
    ) {
        ui.horizontal_wrapped(|ui| {
            let r1 = ui.selectable_value(
                &mut self.mode,
                VizMode::StructureAndModes,
                "3D Molecule / Modes / IR",
            );
            help.bind(ui, &r1, HelpTopic::Viz3DMolecule);
            let r2 =
                ui.selectable_value(&mut self.mode, VizMode::OptLandscape3D, "3D Opt Landscape");
            help.bind(ui, &r2, HelpTopic::Viz3DOptSurface);
            let r3 = ui.selectable_value(
                &mut self.mode,
                VizMode::VolumetricIsosurface3D,
                "3D Orbital / ESP Cloud",
            );
            help.bind(ui, &r3, HelpTopic::Viz3DIsosurface);
            let r4 = ui.selectable_value(
                &mut self.mode,
                VizMode::ScfLandscape3D,
                "3D SCF & MO Levels",
            );
            help.bind(ui, &r4, HelpTopic::ConvergencePlot);
            let r5 = ui.selectable_value(
                &mut self.mode,
                VizMode::SpectraAndReactionPath,
                "Spectra & Reaction Path",
            );
            help.bind(ui, &r5, HelpTopic::Viz3DSpectraAndPath);
            ui.separator();
            if ui.button("Reset Camera").clicked() {
                self.reset_camera();
            }
            ui.label(
                RichText::new("(Left-drag: Orbit | Right-drag: Pan | Scroll: Zoom)")
                    .small()
                    .color(Color32::GRAY),
            );
        });
        ui.separator();

        match self.mode {
            VizMode::StructureAndModes => self.draw_structure_and_modes(ui, snap, help),
            VizMode::OptLandscape3D => self.draw_opt_landscape_3d(ui, snap),
            VizMode::VolumetricIsosurface3D => self.draw_isosurface_3d(ui, snap),
            VizMode::ScfLandscape3D => self.draw_scf_landscape_3d(ui, snap),
            VizMode::SpectraAndReactionPath => self.draw_spectra_and_reaction_path(ui, snap),
        }
    }

    fn handle_camera_drag(&mut self, ui: &egui::Ui, rect: Rect) {
        let resp = ui.interact(
            rect,
            ui.scope_id().with("viz3d_canvas"),
            egui::Sense::drag(),
        );
        if resp.dragged_by(egui::PointerButton::Primary) {
            let delta = resp.drag_delta();
            self.yaw += delta.x * 0.012;
            self.pitch = (self.pitch + delta.y * 0.012).clamp(-1.45, 1.45);
        } else if resp.dragged_by(egui::PointerButton::Secondary) {
            self.pan += resp.drag_delta();
        }
        if resp.hovered() {
            let scroll = ui.input(|i| i.smooth_scroll_delta.y);
            if scroll.abs() > 0.0 {
                self.zoom = (self.zoom * (1.0 + scroll * 0.0015)).clamp(0.25, 6.0);
            }
        }
    }

    fn project_point(&self, p: [f64; 3], center: Pos2, scale_px: f32) -> (Pos2, f32) {
        let (sy, cy) = self.yaw.sin_cos();
        let (sp, cp) = self.pitch.sin_cos();
        let x = p[0] as f32;
        let y = p[1] as f32;
        let z = p[2] as f32;

        // Rotate around Y (yaw), then X (pitch)
        let x1 = x * cy + z * sy;
        let z1 = -x * sy + z * cy;
        let y2 = y * cp - z1 * sp;
        let z2 = y * sp + z1 * cp;

        let persp = 1.0 / (1.0 - (z2 * 0.045).clamp(-0.6, 0.75));
        let sx = center.x + self.pan.x + x1 * scale_px * self.zoom * persp;
        let sy_px = center.y + self.pan.y - y2 * scale_px * self.zoom * persp;
        (Pos2::new(sx, sy_px), z2)
    }

    fn draw_axes(&self, painter: &egui::Painter, rect: Rect) {
        let anchor = Pos2::new(rect.left() + 48.0, rect.bottom() - 48.0);
        let save_pan = self.pan;
        let save_zoom = self.zoom;
        let mut cam_rot = self.clone_camera();
        cam_rot.pan = Vec2::ZERO;
        cam_rot.zoom = 1.0;
        let _ = (save_pan, save_zoom);
        for (dir, label, col) in [
            ([1.0, 0.0, 0.0], "X", Color32::LIGHT_RED),
            ([0.0, 1.0, 0.0], "Y", Color32::LIGHT_GREEN),
            ([0.0, 0.0, 1.0], "Z", Color32::LIGHT_BLUE),
        ] {
            let (end, _) = cam_rot.project_point(dir, anchor, 26.0);
            painter.line_segment([anchor, end], Stroke::new(1.8, col));
            painter.text(
                end + Vec2::splat(3.0),
                egui::Align2::CENTER_CENTER,
                label,
                egui::FontId::proportional(11.0),
                col,
            );
        }
    }

    fn clone_camera(&self) -> Self {
        Self {
            yaw: self.yaw,
            pitch: self.pitch,
            zoom: self.zoom,
            pan: self.pan,
            ..Default::default()
        }
    }

    fn draw_structure_and_modes(
        &mut self,
        ui: &mut egui::Ui,
        snap: &ActiveResultsSnapshot,
        help: &mut HelpSystemState,
    ) {
        ui.horizontal_wrapped(|ui| {
            if let Some(e) = snap.total_energy_ha {
                ui.monospace(format!("E = {e:.10} Eh"));
                ui.separator();
            }
            ui.checkbox(&mut self.show_labels, "Atom Labels");
            ui.checkbox(&mut self.show_dipole, "Dipole Vector (μ)");
            ui.checkbox(&mut self.show_forces, "Gradient / Forces");
            if let Some(freq) = &snap.freq_result
                && !freq.modes.is_empty()
            {
                ui.separator();
                let r_anim = ui.checkbox(&mut self.animate_vib, "Animate Mode:");
                help.bind(ui, &r_anim, HelpTopic::Viz3DNormalModes);
                if self.selected_vib_mode >= freq.modes.len() {
                    self.selected_vib_mode = 0;
                }
                let cur_m = &freq.modes[self.selected_vib_mode];
                egui::ComboBox::from_id_salt("viz3d_mode_combo")
                    .selected_text(format!(
                        "Mode {}: {:.1} cm^-1 (IR {:.1})",
                        cur_m.mode_index, cur_m.frequency_cm1, cur_m.ir_intensity_km_per_mol
                    ))
                    .show_ui(ui, |ui| {
                        for (idx, m) in freq.modes.iter().enumerate() {
                            ui.selectable_value(
                                &mut self.selected_vib_mode,
                                idx,
                                format!(
                                    "Mode {}: {:.1} cm^-1 (IR {:.1})",
                                    m.mode_index, m.frequency_cm1, m.ir_intensity_km_per_mol
                                ),
                            );
                        }
                    });
                ui.add(egui::Slider::new(&mut self.vib_amplitude, 0.05..=1.2).text("Amp"));
            }
        });

        let has_freq = snap
            .freq_result
            .as_ref()
            .is_some_and(|f| !f.modes.is_empty());
        let canvas_h = if has_freq {
            320.0
        } else {
            ui.available_height().max(320.0)
        };
        let (rect, _) = ui.allocate_exact_size(
            Vec2::new(ui.available_width(), canvas_h),
            egui::Sense::hover(),
        );
        self.handle_camera_drag(ui, rect);

        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, 6.0, Color32::from_rgb(16, 20, 29));
        painter.rect_stroke(
            rect,
            6.0,
            Stroke::new(1.0, Color32::from_rgb(48, 60, 82)),
            egui::StrokeKind::Inside,
        );

        let Some(mol) = &snap.molecule else {
            painter.text(
                rect.center(),
                egui::Align2::CENTER_CENTER,
                "Run a calculation or load an .ochk/.fchk checkpoint to inspect 3D results.",
                egui::FontId::proportional(14.0),
                Color32::GRAY,
            );
            return;
        };

        if has_freq && self.animate_vib {
            self.vib_phase = (self.vib_phase + 0.09) % std::f32::consts::TAU;
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(24));
        }

        let mut com = [0.0_f64; 3];
        for a in &mol.atoms {
            for k in 0..3 {
                com[k] += a.position_bohr.0[k] * BOHR_TO_ANGSTROM;
            }
        }
        let na = mol.atoms.len().max(1) as f64;
        for c in &mut com {
            *c /= na;
        }

        let mut max_span = 1.5_f64;
        let disp_scale = if has_freq && self.animate_vib {
            (self.vib_phase.sin() * self.vib_amplitude) as f64
        } else {
            0.0
        };
        let active_mode = snap
            .freq_result
            .as_ref()
            .and_then(|f| f.modes.get(self.selected_vib_mode));

        let mut coords_ang: Vec<[f64; 3]> = Vec::with_capacity(mol.atoms.len());
        for (i, a) in mol.atoms.iter().enumerate() {
            let mut p = [
                a.position_bohr.0[0] * BOHR_TO_ANGSTROM - com[0],
                a.position_bohr.0[1] * BOHR_TO_ANGSTROM - com[1],
                a.position_bohr.0[2] * BOHR_TO_ANGSTROM - com[2],
            ];
            if let Some(m) = active_mode
                && let Some(d) = m.displacement_vectors.get(i)
            {
                p[0] += d[0] * disp_scale;
                p[1] += d[1] * disp_scale;
                p[2] += d[2] * disp_scale;
            }
            max_span = max_span.max(p[0].abs()).max(p[1].abs()).max(p[2].abs());
            coords_ang.push(p);
        }

        let scale_px = (rect.width().min(rect.height()) * 0.36) / (max_span as f32);
        let center = rect.center();

        // Bonds
        let n = mol.atoms.len();
        let mut bond_items = Vec::new();
        for i in 0..n {
            for j in (i + 1)..n {
                let d2 = (coords_ang[i][0] - coords_ang[j][0]).powi(2)
                    + (coords_ang[i][1] - coords_ang[j][1]).powi(2)
                    + (coords_ang[i][2] - coords_ang[j][2]).powi(2);
                let cov_sum = covalent_radius(mol.atoms[i].element.atomic_number)
                    + covalent_radius(mol.atoms[j].element.atomic_number);
                if d2.sqrt() <= cov_sum * 1.32 {
                    let (pi, zi) = self.project_point(coords_ang[i], center, scale_px);
                    let (pj, zj) = self.project_point(coords_ang[j], center, scale_px);
                    bond_items.push((0.5 * (zi + zj), pi, pj, d2.sqrt()));
                }
            }
        }
        bond_items.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, pi, pj, dist_a) in bond_items {
            painter.line_segment([pi, pj], Stroke::new(5.0, Color32::from_rgb(135, 148, 172)));
            if self.show_labels {
                let mid = Pos2::new(0.5 * (pi.x + pj.x), 0.5 * (pi.y + pj.y));
                painter.text(
                    mid,
                    egui::Align2::CENTER_CENTER,
                    format!("{dist_a:.3} A"),
                    egui::FontId::monospace(10.0),
                    Color32::from_rgb(190, 210, 235),
                );
            }
        }

        // Depth-sorted CPK atoms
        let mut atom_draw = Vec::with_capacity(n);
        for (i, a) in mol.atoms.iter().enumerate() {
            let (p2, z_depth) = self.project_point(coords_ang[i], center, scale_px);
            atom_draw.push((z_depth, i, a, p2));
        }
        atom_draw.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, idx, atom, p2) in atom_draw {
            let r_px =
                (12.0 + f32::from(atom.element.atomic_number).sqrt() * 3.5) * self.zoom.sqrt();
            let col = cpk_color(atom.element.atomic_number);
            painter.circle_filled(p2, r_px, col);
            painter.circle_stroke(p2, r_px, Stroke::new(1.2, Color32::from_rgb(20, 24, 34)));
            // Subtle specular highlight
            painter.circle_filled(
                p2 - Vec2::splat(r_px * 0.28),
                r_px * 0.28,
                Color32::from_rgba_unmultiplied(255, 255, 255, 110),
            );
            if self.show_labels {
                painter.text(
                    p2 + Vec2::new(r_px + 4.0, -r_px * 0.4),
                    egui::Align2::LEFT_CENTER,
                    format!("{}{}", atom.element.symbol, idx + 1),
                    egui::FontId::proportional(11.0),
                    Color32::WHITE,
                );
            }
        }

        // Dipole vector (gold)
        if self.show_dipole
            && let Some(mu) = snap.dipole_au
        {
            let norm_mu = (mu[0] * mu[0] + mu[1] * mu[1] + mu[2] * mu[2]).sqrt();
            if norm_mu > 1.0e-5 {
                let (p0, _) = self.project_point([0.0, 0.0, 0.0], center, scale_px);
                let end_3d = [mu[0] * 1.4, mu[1] * 1.4, mu[2] * 1.4];
                let (p1, _) = self.project_point(end_3d, center, scale_px);
                draw_arrow(&painter, p0, p1, Color32::from_rgb(255, 200, 65), 2.6);
                painter.text(
                    p1 + Vec2::new(6.0, 0.0),
                    egui::Align2::LEFT_CENTER,
                    format!(
                        "Dipole {:.3} D",
                        norm_mu * quantum_types::constants::AU_TO_DEBYE
                    ),
                    egui::FontId::proportional(11.0),
                    Color32::from_rgb(255, 215, 100),
                );
            }
        }

        // Force / normal-mode arrows
        if self.show_forces {
            if let Some(m) = active_mode {
                for (i, d) in m.displacement_vectors.iter().enumerate() {
                    if i < coords_ang.len() {
                        let base = coords_ang[i];
                        let tip = [
                            base[0] + d[0] * 1.2,
                            base[1] + d[1] * 1.2,
                            base[2] + d[2] * 1.2,
                        ];
                        let (p0, _) = self.project_point(base, center, scale_px);
                        let (p1, _) = self.project_point(tip, center, scale_px);
                        draw_arrow(&painter, p0, p1, Color32::from_rgb(95, 225, 185), 2.0);
                    }
                }
            } else if let Some(grad) = &snap.gradient_au {
                for (i, g) in grad.iter().enumerate() {
                    if i < coords_ang.len() {
                        let base = coords_ang[i];
                        let tip = [
                            base[0] - g[0] * 8.0,
                            base[1] - g[1] * 8.0,
                            base[2] - g[2] * 8.0,
                        ];
                        let (p0, _) = self.project_point(base, center, scale_px);
                        let (p1, _) = self.project_point(tip, center, scale_px);
                        draw_arrow(&painter, p0, p1, Color32::from_rgb(100, 230, 130), 2.0);
                    }
                }
            }
        }

        self.draw_axes(&painter, rect);

        if let Some(freq) = &snap.freq_result
            && !freq.modes.is_empty()
        {
            ui.add_space(6.0);
            ui.strong(format!(
                "Lorentzian IR Absorption Spectrum (FWHM = 24 cm^-1 | ZPE = {:.6} Eh | G = {:.6} Eh)",
                freq.thermochemistry.zero_point_energy_ha,
                freq.thermochemistry.sum_electronic_and_thermal_gibbs_ha
            ));
            let max_f = freq
                .modes
                .iter()
                .map(|m| m.frequency_cm1.abs())
                .fold(4000.0_f64, f64::max)
                .max(4000.0);
            let pts: PlotPoints = (0..=400)
                .map(|k| {
                    let w = (k as f64 / 400.0) * max_f;
                    let gamma = 12.0_f64;
                    let mut inten = 0.0_f64;
                    for m in &freq.modes {
                        if m.frequency_cm1 > 0.0 {
                            let dw = w - m.frequency_cm1;
                            inten += m.ir_intensity_km_per_mol * (gamma * gamma)
                                / (dw * dw + gamma * gamma);
                        }
                    }
                    [w, inten]
                })
                .collect();
            Plot::new("ir_spectrum_plot")
                .height(140.0)
                .x_axis_label("Wavenumber (cm^-1)")
                .y_axis_label("IR Intensity (km/mol)")
                .label_formatter(plot_label_formatter(
                    "Wavenumber",
                    "cm^-1",
                    "Intensity",
                    "km/mol",
                ))
                .show(ui, |plot_ui| {
                    plot_ui.line(
                        Line::new("IR Spectrum", pts).color(Color32::from_rgb(100, 210, 255)),
                    );
                });
        }
    }

    fn draw_opt_landscape_3d(&mut self, ui: &mut egui::Ui, snap: &ActiveResultsSnapshot) {
        let (rect, _) = ui.allocate_exact_size(
            Vec2::new(ui.available_width(), ui.available_height().max(360.0)),
            egui::Sense::hover(),
        );
        self.handle_camera_drag(ui, rect);
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, 6.0, Color32::from_rgb(16, 20, 29));
        painter.rect_stroke(
            rect,
            6.0,
            Stroke::new(1.0, Color32::from_rgb(48, 60, 82)),
            egui::StrokeKind::Inside,
        );

        if snap.opt_steps.is_empty() {
            painter.text(
                rect.center(),
                egui::Align2::CENTER_CENTER,
                "Run an Opt, Opt=ML, or Opt+Freq job to plot the 3D Energy Surface & Trajectory.",
                egui::FontId::proportional(14.0),
                Color32::GRAY,
            );
            return;
        }

        // Flatten coordinates and construct 2 orthogonal basis vectors along trajectory span
        let k_steps = snap.opt_steps.len();
        let flat_coords: Vec<Vec<f64>> = snap
            .opt_steps
            .iter()
            .map(|s| s.coords_bohr.iter().flat_map(|c| *c).collect())
            .collect();
        let dim = flat_coords[0].len().max(1);
        let mut mean = vec![0.0_f64; dim];
        for v in &flat_coords {
            for d in 0..dim {
                mean[d] += v[d];
            }
        }
        for m in &mut mean {
            *m /= k_steps as f64;
        }

        // Primary axis u1 = (end - start) normalized; secondary axis u2 = orthogonal residual of midpoint
        let mut u1: Vec<f64> = (0..dim)
            .map(|d| flat_coords[k_steps - 1][d] - flat_coords[0][d])
            .collect();
        normalize_vec(&mut u1);
        let mid_idx = k_steps / 2;
        let mut u2: Vec<f64> = (0..dim)
            .map(|d| flat_coords[mid_idx][d] - mean[d])
            .collect();
        let proj1: f64 = u2.iter().zip(u1.iter()).map(|(a, b)| a * b).sum();
        for d in 0..dim {
            u2[d] -= proj1 * u1[d];
        }
        normalize_vec(&mut u2);

        let e_min = snap
            .opt_steps
            .iter()
            .map(|s| s.energy_ha)
            .fold(f64::INFINITY, f64::min);
        let traj_pts: Vec<[f64; 3]> = snap
            .opt_steps
            .iter()
            .enumerate()
            .map(|(i, st)| {
                let mut q1 = 0.0;
                let mut q2 = 0.0;
                for d in 0..dim {
                    let dv = flat_coords[i][d] - mean[d];
                    q1 += dv * u1[d];
                    q2 += dv * u2[d];
                }
                let de_kcal = (st.energy_ha - e_min) * 627.509474;
                [q1, de_kcal, q2]
            })
            .collect();

        let max_q = traj_pts
            .iter()
            .flat_map(|p| [p[0].abs(), p[2].abs()])
            .fold(0.25_f64, f64::max);
        let max_e = traj_pts
            .iter()
            .map(|p| p[1])
            .fold(1.0_f64, f64::max)
            .max(0.5);
        let to_box = |p: [f64; 3]| -> [f64; 3] {
            [
                (p[0] / max_q) * 2.2,
                (p[1] / max_e) * 1.8 - 0.6,
                (p[2] / max_q) * 2.2,
            ]
        };

        let center = rect.center();
        let scale_px = rect.width().min(rect.height()) * 0.17;

        // Draw interpolated 3D surface wireframe over (q1, q2) via inverse-distance RBF interpolation
        let n_grid = 14usize;
        let mut grid_2d = vec![vec![Pos2::ZERO; n_grid]; n_grid];
        for (ix, grid_row) in grid_2d.iter_mut().enumerate().take(n_grid) {
            let q1 = (-1.1 + 2.2 * (ix as f64 / (n_grid - 1) as f64)) * max_q;
            for (iz, cell) in grid_row.iter_mut().enumerate().take(n_grid) {
                let q2 = (-1.1 + 2.2 * (iz as f64 / (n_grid - 1) as f64)) * max_q;
                let mut num = 0.0;
                let mut den = 0.0;
                for pt in &traj_pts {
                    let d2 = (q1 - pt[0]).powi(2) + (q2 - pt[2]).powi(2);
                    let w = 1.0 / (d2 + 0.04 * max_q * max_q);
                    num += w * pt[1];
                    den += w;
                }
                let e_surf = (num / den.max(1e-12))
                    + 0.25
                        * max_e
                        * ((q1 - traj_pts.last().unwrap()[0]).powi(2)
                            + (q2 - traj_pts.last().unwrap()[2]).powi(2))
                        / (max_q * max_q);
                let (p2, _) = self.project_point(
                    to_box([q1, e_surf.min(max_e * 1.35), q2]),
                    center,
                    scale_px,
                );
                *cell = p2;
            }
        }
        let wire_col = Color32::from_rgba_unmultiplied(70, 130, 190, 95);
        for ix in 0..n_grid {
            for iz in 0..n_grid {
                if ix + 1 < n_grid {
                    painter.line_segment(
                        [grid_2d[ix][iz], grid_2d[ix + 1][iz]],
                        Stroke::new(1.0, wire_col),
                    );
                }
                if iz + 1 < n_grid {
                    painter.line_segment(
                        [grid_2d[ix][iz], grid_2d[ix][iz + 1]],
                        Stroke::new(1.0, wire_col),
                    );
                }
            }
        }

        // Trajectory path + step spheres
        let mut projected_steps = Vec::with_capacity(k_steps);
        for (i, p) in traj_pts.iter().enumerate() {
            let (p2, _) = self.project_point(to_box(*p), center, scale_px);
            projected_steps.push((i, p2, p[1]));
        }
        for w in projected_steps.windows(2) {
            painter.line_segment(
                [w[0].1, w[1].1],
                Stroke::new(2.8, Color32::from_rgb(255, 190, 75)),
            );
        }
        for (i, p2, de) in &projected_steps {
            let is_last = *i + 1 == k_steps;
            let col = if is_last {
                Color32::LIGHT_GREEN
            } else if *i == 0 {
                Color32::LIGHT_RED
            } else {
                Color32::from_rgb(255, 220, 110)
            };
            painter.circle_filled(*p2, if is_last { 6.0 } else { 4.2 }, col);
            if *i == 0 || is_last {
                let lbl = if *i == 0 {
                    format!("Start ({de:.2} kcal/mol)")
                } else {
                    format!("Step {} Min ({:.6} Eh)", i + 1, e_min)
                };
                painter.text(
                    *p2 + Vec2::new(8.0, -8.0),
                    egui::Align2::LEFT_CENTER,
                    lbl,
                    egui::FontId::proportional(11.0),
                    col,
                );
            }
        }
        self.draw_axes(&painter, rect);
    }

    fn draw_isosurface_3d(&mut self, ui: &mut egui::Ui, snap: &ActiveResultsSnapshot) {
        ui.horizontal_wrapped(|ui| {
            ui.add(
                egui::Slider::new(&mut self.iso_threshold, 0.002..=0.25)
                    .logarithmic(true)
                    .text("Isovalue"),
            );
            ui.add(egui::Slider::new(&mut self.iso_point_stride, 1..=4).text("Stride"));
            if let Some(cube) = &snap.active_cube {
                let st = cube.stats();
                ui.monospace(format!(
                    "{} | Grid {}x{}x{} | Min {:.3e} | Max {:.3e}",
                    cube.comment2, st.dims[0], st.dims[1], st.dims[2], st.min, st.max
                ));
            }
        });

        let (rect, _) = ui.allocate_exact_size(
            Vec2::new(ui.available_width(), ui.available_height().max(350.0)),
            egui::Sense::hover(),
        );
        self.handle_camera_drag(ui, rect);
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, 6.0, Color32::from_rgb(16, 20, 29));
        painter.rect_stroke(
            rect,
            6.0,
            Stroke::new(1.0, Color32::from_rgb(48, 60, 82)),
            egui::StrokeKind::Inside,
        );

        let Some(cube) = &snap.active_cube else {
            painter.text(
                rect.center(),
                egui::Align2::CENTER_CENTER,
                "Generate or load a volumetric field in 'Utilities -> CubeGen' / 'CubMan' or 'Exports & Cubes' to render 3D lobes.",
                egui::FontId::proportional(13.5),
                Color32::GRAY,
            );
            return;
        };

        // Compute geometric center of atoms in Angstrom
        let mut com = [0.0_f64; 3];
        if !cube.atoms.is_empty() {
            for &(_, _, pos) in &cube.atoms {
                com[0] += pos[0] * BOHR_TO_ANGSTROM;
                com[1] += pos[1] * BOHR_TO_ANGSTROM;
                com[2] += pos[2] * BOHR_TO_ANGSTROM;
            }
            let na = cube.atoms.len() as f64;
            com[0] /= na;
            com[1] /= na;
            com[2] /= na;
        }
        let scale_px = rect.width().min(rect.height()) * 0.14;
        let center = rect.center();

        #[derive(Clone, Copy)]
        struct IsoItem {
            z: f32,
            pos: Pos2,
            radius: f32,
            col: Color32,
        }
        let mut items = Vec::with_capacity(4096);
        let [nx, ny, nz] = cube.dims;
        let stride = self.iso_point_stride.max(1);
        let thresh = self.iso_threshold;

        for ix in (0..nx).step_by(stride) {
            for iy in (0..ny).step_by(stride) {
                for iz in (0..nz).step_by(stride) {
                    let v = cube.values[(ix * ny + iy) * nz + iz];
                    if v.abs() < thresh {
                        continue;
                    }
                    // Keep boundary shell near isovalue for crisp orbital/density lobe clarity
                    if v.abs() > thresh * 4.5 {
                        continue;
                    }
                    let px_bohr = cube.origin_bohr[0] + ix as f64 * cube.voxel_axes_bohr[0][0];
                    let py_bohr = cube.origin_bohr[1] + iy as f64 * cube.voxel_axes_bohr[1][1];
                    let pz_bohr = cube.origin_bohr[2] + iz as f64 * cube.voxel_axes_bohr[2][2];
                    let p_ang = [
                        px_bohr * BOHR_TO_ANGSTROM - com[0],
                        py_bohr * BOHR_TO_ANGSTROM - com[1],
                        pz_bohr * BOHR_TO_ANGSTROM - com[2],
                    ];
                    let (p2, z) = self.project_point(p_ang, center, scale_px);
                    let col = if v >= 0.0 {
                        Color32::from_rgba_unmultiplied(70, 185, 255, 165)
                    } else {
                        Color32::from_rgba_unmultiplied(255, 115, 75, 165)
                    };
                    items.push(IsoItem {
                        z,
                        pos: p2,
                        radius: 2.6 * self.zoom.sqrt(),
                        col,
                    });
                }
            }
        }

        for &(z_at, _, pos_bohr) in &cube.atoms {
            let p_ang = [
                pos_bohr[0] * BOHR_TO_ANGSTROM - com[0],
                pos_bohr[1] * BOHR_TO_ANGSTROM - com[1],
                pos_bohr[2] * BOHR_TO_ANGSTROM - com[2],
            ];
            let (p2, z) = self.project_point(p_ang, center, scale_px);
            items.push(IsoItem {
                z,
                pos: p2,
                radius: 8.5 * self.zoom.sqrt(),
                col: cpk_color(z_at.clamp(1, 255) as u8),
            });
        }

        items.sort_by(|a, b| a.z.total_cmp(&b.z));
        for it in items {
            painter.circle_filled(it.pos, it.radius, it.col);
        }
        self.draw_axes(&painter, rect);
    }

    fn draw_scf_landscape_3d(&mut self, ui: &mut egui::Ui, snap: &ActiveResultsSnapshot) {
        let (rect, _) =
            ui.allocate_exact_size(Vec2::new(ui.available_width(), 290.0), egui::Sense::hover());
        self.handle_camera_drag(ui, rect);
        let painter = ui.painter_at(rect);
        painter.rect_filled(rect, 6.0, Color32::from_rgb(16, 20, 29));
        painter.rect_stroke(
            rect,
            6.0,
            Stroke::new(1.0, Color32::from_rgb(48, 60, 82)),
            egui::StrokeKind::Inside,
        );

        if snap.scf_energies.is_empty() {
            painter.text(
                rect.center(),
                egui::Align2::CENTER_CENTER,
                "No SCF cycle trajectory recorded yet.",
                egui::FontId::proportional(14.0),
                Color32::GRAY,
            );
        } else {
            let n = snap.scf_energies.len();
            let e_min = snap
                .scf_energies
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min);
            let e_max = snap
                .scf_energies
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max);
            let span_e = (e_max - e_min).max(1.0e-12);
            let center = rect.center();
            let scale_px = rect.width().min(rect.height()) * 0.22;

            let mut pts = Vec::with_capacity(n);
            for i in 0..n {
                let t_x = -1.8 + 3.6 * (i as f64 / n.max(2) as f64);
                let rel_e = ((snap.scf_energies[i] - e_min) / span_e).clamp(0.0, 1.0);
                let y = rel_e * 2.0 - 0.8;
                let rms = snap.scf_rms_dp.get(i).copied().unwrap_or(1.0).max(1.0e-12);
                let z = (-(rms.log10()) / 10.0).clamp(0.0, 1.4) - 0.7;
                let (p2, _) = self.project_point([t_x, y, z], center, scale_px);
                let (p_base, _) = self.project_point([t_x, -0.8, z], center, scale_px);
                pts.push((p2, p_base, snap.scf_energies[i]));
            }
            for w in pts.windows(2) {
                painter.line_segment(
                    [w[0].0, w[1].0],
                    Stroke::new(2.5, Color32::from_rgb(90, 200, 255)),
                );
            }
            for (i, (p2, p_base, e)) in pts.iter().enumerate() {
                painter.line_segment(
                    [*p_base, *p2],
                    Stroke::new(1.0, Color32::from_rgba_unmultiplied(120, 140, 180, 90)),
                );
                painter.circle_filled(*p2, 4.0, Color32::from_rgb(120, 230, 170));
                if i == 0 || i + 1 == n {
                    painter.text(
                        *p2 + Vec2::new(6.0, -8.0),
                        egui::Align2::LEFT_CENTER,
                        format!("Cyc {}: {e:.8} Eh", i + 1),
                        egui::FontId::monospace(10.5),
                        Color32::WHITE,
                    );
                }
            }
            self.draw_axes(&painter, rect);
        }

        if !snap.orbital_energies_ha.is_empty() {
            ui.add_space(6.0);
            ui.strong(format!(
                "Molecular Orbital Energies (Hartree | Occupied = 1..{}, Virtual = {}..{})",
                snap.n_occ,
                snap.n_occ + 1,
                snap.orbital_energies_ha.len()
            ));
            let occ_pts: PlotPoints = snap
                .orbital_energies_ha
                .iter()
                .enumerate()
                .take(snap.n_occ)
                .map(|(i, &e)| [(i + 1) as f64, e])
                .collect();
            let virt_pts: PlotPoints = snap
                .orbital_energies_ha
                .iter()
                .enumerate()
                .skip(snap.n_occ)
                .map(|(i, &e)| [(i + 1) as f64, e])
                .collect();
            Plot::new("mo_eigen_plot")
                .height(145.0)
                .x_axis_label("MO Index (1-based)")
                .y_axis_label("Orbital Energy (Eh)")
                .label_formatter(plot_label_formatter("MO", "", "Energy", "Eh"))
                .show(ui, |plot_ui| {
                    plot_ui.line(
                        Line::new("Occupied MOs", occ_pts).color(Color32::from_rgb(80, 190, 255)),
                    );
                    plot_ui.line(
                        Line::new("Virtual MOs", virt_pts).color(Color32::from_rgb(255, 130, 90)),
                    );
                });
        }
    }

    fn draw_spectra_and_reaction_path(&self, ui: &mut egui::Ui, snap: &ActiveResultsSnapshot) {
        let has_ir = snap
            .freq_result
            .as_ref()
            .is_some_and(|f| !f.modes.is_empty());
        let has_opt = !snap.opt_steps.is_empty();
        let has_any = has_ir
            || has_opt
            || !snap.scan_points.is_empty()
            || !snap.irc_points.is_empty()
            || !snap.raman_modes.is_empty()
            || !snap.nmr_shieldings.is_empty()
            || !snap.esp_charges.is_empty();
        if !has_any {
            ui.centered_and_justified(|ui| {
                ui.label("Run a Freq, Opt, Scan, IRC, Freq=Raman, NMR, or Pop=CHELPG calculation to view spectra and reaction paths.");
            });
            return;
        }

        egui::ScrollArea::vertical()
            .id_salt("spectra_path_scroll")
            .show(ui, |ui| {
                if let Some(freq) = &snap.freq_result
                    && !freq.modes.is_empty()
                {
                    let max_f = freq
                        .modes
                        .iter()
                        .map(|m| m.frequency_cm1 + 300.0)
                        .fold(4000.0_f64, f64::max)
                        .max(4000.0);
                    let pts: PlotPoints = (0..=400)
                        .map(|k| {
                            let w = (k as f64 / 400.0) * max_f;
                            let gamma = 20.0_f64;
                            let mut inten = 0.0_f64;
                            for m in &freq.modes {
                                if m.frequency_cm1 > 0.0 {
                                    let dw = w - m.frequency_cm1;
                                    inten += m.ir_intensity_km_per_mol * (gamma * gamma)
                                        / (dw * dw + gamma * gamma);
                                }
                            }
                            [w, inten]
                        })
                        .collect();
                    ui.strong("IR Vibrational Spectrum (km/mol)");
                    Plot::new("ir_spectrum_plot")
                        .height(165.0)
                        .x_axis_label("Wavenumber (cm^-1)")
                        .y_axis_label("IR Intensity (km/mol)")
                        .show(ui, |pui| {
                            pui.line(Line::new("IR", pts).color(Color32::from_rgb(120, 230, 150)));
                        });
                    ui.add_space(6.0);
                }

                if !snap.opt_steps.is_empty() {
                    let e0 = snap
                        .opt_steps
                        .iter()
                        .map(|s| s.energy_ha)
                        .fold(f64::INFINITY, f64::min);
                    let pts: PlotPoints = snap
                        .opt_steps
                        .iter()
                        .map(|s| [s.step as f64, (s.energy_ha - e0) * 627.509474])
                        .collect();
                    ui.strong("Geometry Optimization Energy Trajectory (kcal/mol rel. min)");
                    Plot::new("opt_traj_plot")
                        .height(165.0)
                        .x_axis_label("Opt Step")
                        .y_axis_label("ΔE (kcal/mol)")
                        .show(ui, |pui| {
                            pui.line(
                                Line::new("Opt ΔE", pts).color(Color32::from_rgb(200, 160, 255)),
                            );
                        });
                    ui.add_space(6.0);
                }

                if !snap.scan_points.is_empty() {
                    let e0 = snap
                        .scan_points
                        .iter()
                        .map(|p| p.1)
                        .fold(f64::INFINITY, f64::min);
                    let pts: PlotPoints = snap
                        .scan_points
                        .iter()
                        .map(|&(x, e)| [x, (e - e0) * 627.509474])
                        .collect();
                    ui.strong("Coordinate Scan Potential Energy Profile (kcal/mol rel. min)");
                    Plot::new("scan_pes_plot")
                        .height(165.0)
                        .x_axis_label("Scan Coordinate (Bohr / Index)")
                        .y_axis_label("ΔE (kcal/mol)")
                        .label_formatter(plot_label_formatter("Coord", "", "ΔE", "kcal/mol"))
                        .show(ui, |pui| {
                            pui.line(
                                Line::new("Scan ΔE", pts).color(Color32::from_rgb(90, 210, 255)),
                            );
                        });
                    ui.add_space(6.0);
                }

                if !snap.irc_points.is_empty() {
                    let e0 = snap
                        .irc_points
                        .iter()
                        .map(|p| p.1)
                        .fold(f64::INFINITY, f64::min);
                    let pts: PlotPoints = snap
                        .irc_points
                        .iter()
                        .map(|&(s, e)| [s, (e - e0) * 627.509474])
                        .collect();
                    ui.strong("Intrinsic Reaction Coordinate (IRC) Profile (kcal/mol rel. min)");
                    Plot::new("irc_pes_plot")
                        .height(165.0)
                        .x_axis_label("Reaction Coordinate s (amu^1/2 Bohr)")
                        .y_axis_label("ΔE (kcal/mol)")
                        .label_formatter(plot_label_formatter(
                            "s",
                            "amu^1/2 Bohr",
                            "ΔE",
                            "kcal/mol",
                        ))
                        .show(ui, |pui| {
                            pui.line(
                                Line::new("IRC Path", pts).color(Color32::from_rgb(255, 175, 85)),
                            );
                        });
                    ui.add_space(6.0);
                }

                if !snap.raman_modes.is_empty() {
                    let max_f = snap
                        .raman_modes
                        .iter()
                        .map(|m| m.0 + 300.0)
                        .fold(4000.0_f64, f64::max)
                        .max(4000.0);
                    let pts: PlotPoints = (0..=400)
                        .map(|k| {
                            let w = (k as f64 / 400.0) * max_f;
                            let gamma = 12.0_f64;
                            let mut inten = 0.0_f64;
                            for &(wf, act) in &snap.raman_modes {
                                if wf > 0.0 {
                                    let dw = w - wf;
                                    inten += act * (gamma * gamma) / (dw * dw + gamma * gamma);
                                }
                            }
                            [w, inten]
                        })
                        .collect();
                    ui.strong("Raman Scattering Activity Spectrum (Å^4 / amu)");
                    Plot::new("raman_spectrum_plot")
                        .height(165.0)
                        .x_axis_label("Wavenumber (cm^-1)")
                        .y_axis_label("Raman Activity")
                        .label_formatter(plot_label_formatter(
                            "Wavenumber",
                            "cm^-1",
                            "Activity",
                            "A^4/amu",
                        ))
                        .show(ui, |pui| {
                            pui.line(
                                Line::new("Raman", pts).color(Color32::from_rgb(130, 235, 160)),
                            );
                        });
                    ui.add_space(6.0);
                }

                ui.columns(2, |cols| {
                    if !snap.nmr_shieldings.is_empty() {
                        cols[0].strong("NMR Isotropic Shielding (ppm)");
                        egui::Grid::new("nmr_tbl")
                            .striped(true)
                            .show(&mut cols[0], |ui| {
                                ui.strong("Atom");
                                ui.strong("σ_iso (ppm)");
                                ui.end_row();
                                for (lbl, iso) in &snap.nmr_shieldings {
                                    ui.monospace(lbl);
                                    ui.monospace(format!("{iso:10.3}"));
                                    ui.end_row();
                                }
                            });
                    }
                    if !snap.esp_charges.is_empty() {
                        cols[1].strong("ESP Fitted Partial Charges (CHELPG / MK)");
                        egui::Grid::new("esp_tbl")
                            .striped(true)
                            .show(&mut cols[1], |ui| {
                                ui.strong("Atom");
                                ui.strong("q_ESP (e)");
                                ui.end_row();
                                for (lbl, q) in &snap.esp_charges {
                                    ui.monospace(lbl);
                                    ui.monospace(format!("{q:+10.5}"));
                                    ui.end_row();
                                }
                            });
                    }
                });
            });
    }
}

fn normalize_vec(v: &mut [f64]) {
    let n = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    if n > 1.0e-12 {
        for x in v {
            *x /= n;
        }
    } else if !v.is_empty() {
        v[0] = 1.0;
    }
}

fn draw_arrow(painter: &egui::Painter, start: Pos2, end: Pos2, col: Color32, width: f32) {
    painter.line_segment([start, end], Stroke::new(width, col));
    let dir = end - start;
    let len = dir.length();
    if len > 4.0 {
        let u = dir / len;
        let perp = Vec2::new(-u.y, u.x);
        let tip_len = 8.0_f32.min(len * 0.4);
        painter.line_segment(
            [end, end - u * tip_len + perp * (tip_len * 0.45)],
            Stroke::new(width, col),
        );
        painter.line_segment(
            [end, end - u * tip_len - perp * (tip_len * 0.45)],
            Stroke::new(width, col),
        );
    }
}

const fn covalent_radius(z: u8) -> f64 {
    match z {
        1 => 0.32,
        2 => 0.46,
        6 => 0.76,
        7 => 0.71,
        8 => 0.66,
        9 => 0.57,
        _ => 0.90,
    }
}

const fn cpk_color(z: u8) -> Color32 {
    match z {
        1 => Color32::from_rgb(238, 242, 248),
        2 => Color32::from_rgb(217, 255, 255),
        6 => Color32::from_rgb(75, 82, 92),
        7 => Color32::from_rgb(56, 125, 245),
        8 => Color32::from_rgb(235, 65, 65),
        9 => Color32::from_rgb(130, 224, 95),
        _ => Color32::from_rgb(190, 150, 240),
    }
}

pub(crate) fn plot_label_formatter(
    x_label: &'static str,
    x_unit: &'static str,
    y_label: &'static str,
    y_unit: &'static str,
) -> impl Fn(&egui_plot::HoverPosition<'_>) -> Option<String> {
    move |pos| {
        let xu = if x_unit.is_empty() {
            String::new()
        } else {
            format!(" {x_unit}")
        };
        let yu = if y_unit.is_empty() {
            String::new()
        } else {
            format!(" {y_unit}")
        };
        Some(match pos {
            egui_plot::HoverPosition::NearDataPoint {
                plot_name,
                position,
                ..
            } if !plot_name.is_empty() => format!(
                "{plot_name}\n{x_label}: {:.4}{xu}\n{y_label}: {:.6}{yu}",
                position.x, position.y
            ),
            egui_plot::HoverPosition::NearDataPoint { position, .. }
            | egui_plot::HoverPosition::Elsewhere { position } => {
                format!(
                    "{x_label}: {:.4}{xu}\n{y_label}: {:.6}{yu}",
                    position.x, position.y
                )
            }
        })
    }
}

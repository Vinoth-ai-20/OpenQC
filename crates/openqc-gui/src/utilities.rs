//! Preferences (`Paths`, `Display`, `Edit`, `Process`, `Route`) and
//! Scientific Utilities (`NewZMat`, `CubeGen`, `CubMan`, `FreqChk`, `FormChk`, `UnFchk`, `ChkChk`, `C8609`).

use std::fs;
use std::path::{Path, PathBuf};

use eframe::egui::{self, Color32, RichText};
use molecule_model::{
    Atom, Molecule, cartesian_to_zmatrix, molecule_to_gjf_coords, molecule_to_pdb, molecule_to_xyz,
    zmatrix_to_cartesian,
};
use output_writer::{
    CubManOp, CubeData, CubeGridQuality, CubeKind, FchkSummary, NativeCheckpoint, cubman_operate,
    evaluate_cube_data_with_spin, inspect_fchk,
};
use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};
use vibrations::{FreqConfig, FrequencyResult, analyze_hessian};

use crate::help_catalog::{HelpSystemState, HelpTopic};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PreferencesTab {
    Paths,
    Display,
    Edit,
    Process,
    Route,
}

#[derive(Debug, Clone)]
pub struct PreferencesState {
    pub open: bool,
    pub tab: PreferencesTab,
    pub ascii_editor: String,
    pub bin_path: String,
    pub scratch_path: String,
    pub output_path: String,
    pub input_path: String,
    pub pdb_viewer: String,

    pub show_toolbar: bool,
    pub show_output_pane: bool,
    pub show_status_bar: bool,
    pub auto_scroll: bool,
    pub log_font_size: f32,

    pub auto_validate: bool,
    pub gpu_mandatory: bool,
    pub cuda_ordinal: i32,
    pub auto_prewarm_gpu: bool,
    pub nproc_default: usize,

    pub default_mem: String,
    pub default_route: String,
}

impl PreferencesState {
    #[must_use]
    pub fn with_host_defaults(has_cuda: bool) -> Self {
        let work = std::env::temp_dir()
            .join("openqc_rs_jobs")
            .to_string_lossy()
            .into_owned();
        let exe_dir = std::env::current_exe()
            .ok()
            .and_then(|p| p.parent().map(|d| d.to_string_lossy().into_owned()))
            .unwrap_or_else(|| ".".into());
        Self {
            open: false,
            tab: PreferencesTab::Paths,
            ascii_editor: if cfg!(windows) {
                "notepad.exe".into()
            } else {
                "xdg-open".into()
            },
            bin_path: exe_dir,
            scratch_path: work.clone(),
            output_path: work.clone(),
            input_path: work,
            pdb_viewer: String::new(),
            show_toolbar: true,
            show_output_pane: true,
            show_status_bar: true,
            auto_scroll: true,
            log_font_size: 12.5,
            auto_validate: true,
            gpu_mandatory: has_cuda,
            cuda_ordinal: 0,
            auto_prewarm_gpu: true,
            nproc_default: 12,
            default_mem: "16GB".into(),
            default_route: "#P B3LYP/6-31G(d)".into(),
        }
    }

    pub fn show_window(
        &mut self,
        ctx: &egui::Context,
        help: &mut HelpSystemState,
    ) -> Option<String> {
        if !self.open {
            return None;
        }
        let mut applied_work_dir = None;
        let mut close_clicked = false;
        let mut is_open = self.open;
        egui::Window::new("OpenQC Preferences")
            .open(&mut is_open)
            .default_size([640.0, 380.0])
            .resizable(true)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut self.tab, PreferencesTab::Paths, "Paths");
                    ui.selectable_value(&mut self.tab, PreferencesTab::Display, "Display");
                    ui.selectable_value(&mut self.tab, PreferencesTab::Edit, "Edit");
                    ui.selectable_value(&mut self.tab, PreferencesTab::Process, "Process / GPU");
                    ui.selectable_value(&mut self.tab, PreferencesTab::Route, "Route");
                });
                ui.separator();

                match self.tab {
                    PreferencesTab::Paths => {
                        egui::Grid::new("pref_paths_grid")
                            .num_columns(3)
                            .spacing([8.0, 6.0])
                            .show(ui, |ui| {
                                ui.label("ASCII Editor:");
                                ui.text_edit_singleline(&mut self.ascii_editor);
                                ui.label("");
                                ui.end_row();

                                ui.label("Bin Path:");
                                ui.text_edit_singleline(&mut self.bin_path);
                                ui.label("");
                                ui.end_row();

                                ui.label("Scratch Path:");
                                ui.text_edit_singleline(&mut self.scratch_path);
                                if ui.button("Browse...").clicked()
                                    && let Some(p) = rfd::FileDialog::new().pick_folder()
                                {
                                    self.scratch_path = p.display().to_string();
                                }
                                ui.end_row();

                                ui.label("Output Path:");
                                ui.text_edit_singleline(&mut self.output_path);
                                if ui.button("Browse...").clicked()
                                    && let Some(p) = rfd::FileDialog::new().pick_folder()
                                {
                                    self.output_path = p.display().to_string();
                                }
                                ui.end_row();

                                ui.label("Input Path:");
                                ui.text_edit_singleline(&mut self.input_path);
                                if ui.button("Browse...").clicked()
                                    && let Some(p) = rfd::FileDialog::new().pick_folder()
                                {
                                    self.input_path = p.display().to_string();
                                }
                                ui.end_row();

                                ui.label("PDB / Workbench Viewer:");
                                ui.text_edit_singleline(&mut self.pdb_viewer);
                                if ui.button("Browse...").clicked()
                                    && let Some(p) = rfd::FileDialog::new().pick_file()
                                {
                                    self.pdb_viewer = p.display().to_string();
                                }
                                ui.end_row();
                            });
                    }
                    PreferencesTab::Display => {
                        ui.checkbox(&mut self.show_toolbar, "Show Main Toolbar");
                        ui.checkbox(&mut self.show_output_pane, "Show Processing Output Panel");
                        ui.checkbox(&mut self.show_status_bar, "Show Bottom Status Bar");
                        ui.checkbox(&mut self.auto_scroll, "Auto-Scroll Live Output");
                        ui.add(egui::Slider::new(&mut self.log_font_size, 10.0..=18.0).text("Output Font Size"));
                    }
                    PreferencesTab::Edit => {
                        ui.checkbox(&mut self.auto_validate, "Real-Time .gjf Validation (Check-Route)");
                    }
                    PreferencesTab::Process => {
                        let r_gpu = ui.checkbox(
                            &mut self.gpu_mandatory,
                            "GPU Mandatory (Enforce NVIDIA CUDA FP64; fail fast instead of CPU fallback)",
                        );
                        help.bind(ui, &r_gpu, HelpTopic::GpuMandatory);
                        ui.checkbox(&mut self.auto_prewarm_gpu, "Pre-Warm CUDA PTX Context in Background");
                        ui.horizontal(|ui| {
                            ui.label("CUDA Device Ordinal:");
                            ui.add(egui::DragValue::new(&mut self.cuda_ordinal).range(0..=7));
                        });
                        ui.horizontal(|ui| {
                            ui.label("Default CPU Threads (%nprocshared):");
                            ui.add(egui::DragValue::new(&mut self.nproc_default).range(1..=64));
                        });
                    }
                    PreferencesTab::Route => {
                        ui.label("Default Memory (%mem):");
                        ui.text_edit_singleline(&mut self.default_mem);
                        ui.label("Default Route Line:");
                        ui.text_edit_singleline(&mut self.default_route);
                    }
                }

                ui.add_space(12.0);
                ui.separator();
                ui.horizontal(|ui| {
                    if ui.button("Apply & OK").clicked() {
                        applied_work_dir = Some(self.output_path.clone());
                        close_clicked = true;
                    }
                    if ui.button("Close").clicked() {
                        close_clicked = true;
                    }
                });
            });
        self.open = is_open && !close_clicked;
        applied_work_dir
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UtilityTab {
    NewZMat,
    CubeGen,
    CubMan,
    FreqChk,
    Checkpoints,
}

pub struct UtilitiesState {
    pub open: bool,
    pub tab: UtilityTab,

    // NewZMat
    pub zmat_input: String,
    pub zmat_output: String,
    pub zmat_charge: i32,
    pub zmat_mult: u16,
    pub zmat_status: String,

    // CubeGen
    pub cubegen_kind: usize, // 0=Density, 1=Spin, 2=ESP, 3=HOMO, 4=LUMO, 5=MO #
    pub cubegen_mo_num: usize,
    pub cubegen_grid: CubeGridQuality,
    pub cubegen_status: String,

    // CubMan
    pub cubman_path_a: String,
    pub cubman_path_b: String,
    pub cubman_op: CubManOp,
    pub cubman_scale: f64,
    pub cubman_report: String,
    pub cubman_result: Option<CubeData>,

    // FreqChk
    pub freqchk_temp_k: f64,
    pub freqchk_press_atm: f64,
    pub freqchk_scale: f64,
    pub freqchk_sym_num: usize,
    pub freqchk_masses: Vec<f64>,
    pub freqchk_atom_syms: Vec<String>,
    pub freqchk_output: String,

    // ChkChk / FormChk / UnFchk / C8609
    pub chk_summary_text: String,
    pub fchk_loaded_summary: Option<FchkSummary>,
}

impl Default for UtilitiesState {
    fn default() -> Self {
        Self {
            open: false,
            tab: UtilityTab::NewZMat,
            zmat_input: "O\nH 1 rOH\nH 1 rOH 2 aHOH\n\nrOH = 0.958\naHOH = 104.5\n".into(),
            zmat_output: String::new(),
            zmat_charge: 0,
            zmat_mult: 1,
            zmat_status: String::new(),
            cubegen_kind: 2, // Default ESP / Density easy showcase
            cubegen_mo_num: 1,
            cubegen_grid: CubeGridQuality::Coarse,
            cubegen_status: String::new(),
            cubman_path_a: String::new(),
            cubman_path_b: String::new(),
            cubman_op: CubManOp::Subtract,
            cubman_scale: 1.0,
            cubman_report: String::new(),
            cubman_result: None,
            freqchk_temp_k: 298.15,
            freqchk_press_atm: 1.0,
            freqchk_scale: 1.0,
            freqchk_sym_num: 1,
            freqchk_masses: Vec::new(),
            freqchk_atom_syms: Vec::new(),
            freqchk_output: String::new(),
            chk_summary_text: String::new(),
            fchk_loaded_summary: None,
        }
    }
}

pub enum UtilityAction {
    SendCartesianToEditor(String, i32, u16),
    PreviewCubeIn3D(CubeData),
    UpdateFreqResult(FrequencyResult, Molecule),
}

impl UtilitiesState {
    pub fn show_window(
        &mut self,
        ctx: &egui::Context,
        active_molecule: Option<&Molecule>,
        active_ochk: Option<&PathBuf>,
        active_fchk: Option<&PathBuf>,
        help: &mut HelpSystemState,
    ) -> Option<UtilityAction> {
        if !self.open {
            return None;
        }
        let mut action = None;
        let mut is_open = self.open;

        egui::Window::new("OpenQC Scientific Utilities")
            .open(&mut is_open)
            .default_size([760.0, 560.0])
            .resizable(true)
            .show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| {
                    let r1 = ui.selectable_value(&mut self.tab, UtilityTab::NewZMat, "NewZMat (Z-Mat / XYZ / PDB)");
                    help.bind(ui, &r1, HelpTopic::NewZMat);
                    let r2 = ui.selectable_value(&mut self.tab, UtilityTab::CubeGen, "CubeGen (Density / ESP / MO)");
                    help.bind(ui, &r2, HelpTopic::CubeGen);
                    let r3 = ui.selectable_value(&mut self.tab, UtilityTab::CubMan, "CubMan (Cube Math)");
                    help.bind(ui, &r3, HelpTopic::CubMan);
                    let r4 = ui.selectable_value(&mut self.tab, UtilityTab::FreqChk, "FreqChk (Thermo / Isotopes)");
                    help.bind(ui, &r4, HelpTopic::FreqChk);
                    let r5 = ui.selectable_value(&mut self.tab, UtilityTab::Checkpoints, "FormChk / UnFchk / ChkChk / C8609");
                    help.bind(ui, &r5, HelpTopic::ChkChk);
                });
                ui.separator();

                match self.tab {
                    UtilityTab::NewZMat => {
                        ui.horizontal_wrapped(|ui| {
                            if ui
                                .add_enabled(active_molecule.is_some(), egui::Button::new("Import Active Job -> Z-Matrix"))
                                .clicked()
                                && let Some(mol) = active_molecule
                            {
                                self.zmat_charge = mol.charge.0;
                                self.zmat_mult = mol.multiplicity.0;
                                self.zmat_input = cartesian_to_zmatrix(mol);
                                self.zmat_output = molecule_to_gjf_coords(mol);
                                self.zmat_status = "Converted active Cartesian geometry to Z-Matrix.".into();
                            }
                            if ui.button("Z-Matrix -> Cartesian (.gjf)").clicked() {
                                match zmatrix_to_cartesian(
                                    &self.zmat_input,
                                    "NewZMat",
                                    Charge(self.zmat_charge),
                                    SpinMultiplicity(self.zmat_mult),
                                ) {
                                    Ok(mol) => {
                                        self.zmat_output = molecule_to_gjf_coords(&mol);
                                        self.zmat_status = format!("Expanded {} atoms to Cartesian coordinates.", mol.atoms.len());
                                    }
                                    Err(e) => self.zmat_status = format!("NewZMat error: {e}"),
                                }
                            }
                            if ui.button("Z-Matrix -> XYZ").clicked() {
                                match zmatrix_to_cartesian(
                                    &self.zmat_input,
                                    "NewZMat",
                                    Charge(self.zmat_charge),
                                    SpinMultiplicity(self.zmat_mult),
                                ) {
                                    Ok(mol) => {
                                        self.zmat_output = molecule_to_xyz(&mol);
                                        self.zmat_status = "Converted to .xyz.".into();
                                    }
                                    Err(e) => self.zmat_status = format!("NewZMat error: {e}"),
                                }
                            }
                            if ui.button("Z-Matrix -> PDB").clicked() {
                                match zmatrix_to_cartesian(
                                    &self.zmat_input,
                                    "NewZMat",
                                    Charge(self.zmat_charge),
                                    SpinMultiplicity(self.zmat_mult),
                                ) {
                                    Ok(mol) => {
                                        self.zmat_output = molecule_to_pdb(&mol);
                                        self.zmat_status = "Converted to .pdb.".into();
                                    }
                                    Err(e) => self.zmat_status = format!("NewZMat error: {e}"),
                                }
                            }
                        });
                        ui.horizontal(|ui| {
                            ui.label("Charge:");
                            ui.add(egui::DragValue::new(&mut self.zmat_charge));
                            ui.label("Multiplicity:");
                            ui.add(egui::DragValue::new(&mut self.zmat_mult).range(1..=16));
                            if !self.zmat_status.is_empty() {
                                ui.label(RichText::new(&self.zmat_status).color(Color32::LIGHT_BLUE));
                            }
                        });
                        ui.columns(2, |cols| {
                            cols[0].label("Internal Z-Matrix Input (supports Variables):");
                            egui::ScrollArea::vertical().id_salt("zmat_in_scroll").max_height(290.0).show(&mut cols[0], |ui| {
                                ui.add(egui::TextEdit::multiline(&mut self.zmat_input).code_editor().desired_rows(16).desired_width(f32::INFINITY));
                            });
                            cols[1].label("Converted Output (.gjf Cartesian / .xyz / .pdb):");
                            egui::ScrollArea::vertical().id_salt("zmat_out_scroll").max_height(290.0).show(&mut cols[1], |ui| {
                                ui.add(egui::TextEdit::multiline(&mut self.zmat_output).code_editor().desired_rows(16).desired_width(f32::INFINITY));
                            });
                        });
                        if !self.zmat_output.trim().is_empty()
                            && ui.button("Send Cartesian Coordinates to Job Editor").clicked()
                            && let Ok(mol) = zmatrix_to_cartesian(
                                &self.zmat_input,
                                "NewZMat",
                                Charge(self.zmat_charge),
                                SpinMultiplicity(self.zmat_mult),
                            )
                        {
                            action = Some(UtilityAction::SendCartesianToEditor(
                                molecule_to_gjf_coords(&mol),
                                self.zmat_charge,
                                self.zmat_mult,
                            ));
                        }
                    }
                    UtilityTab::CubeGen => {
                        ui.label(format!(
                            "Source .ochk: {}",
                            active_ochk.map_or_else(|| "None (run a calculation first)".into(), |p| p.display().to_string())
                        ));
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Field:");
                            for (idx, lbl) in [
                                (0, "Total Density"),
                                (1, "Spin Density"),
                                (2, "Electrostatic Potential (ESP)"),
                                (3, "HOMO"),
                                (4, "LUMO"),
                                (5, "MO #"),
                            ] {
                                ui.selectable_value(&mut self.cubegen_kind, idx, lbl);
                            }
                            if self.cubegen_kind == 5 {
                                ui.add(egui::DragValue::new(&mut self.cubegen_mo_num).range(1..=9999));
                            }
                        });
                        ui.horizontal_wrapped(|ui| {
                            ui.label("Grid:");
                            ui.selectable_value(&mut self.cubegen_grid, CubeGridQuality::Coarse, "Coarse (0.35 a0)");
                            ui.selectable_value(&mut self.cubegen_grid, CubeGridQuality::Medium, "Medium (0.20 a0)");
                            ui.selectable_value(&mut self.cubegen_grid, CubeGridQuality::Fine, "Fine (0.12 a0)");
                        });
                        ui.horizontal(|ui| {
                            let enabled = active_ochk.is_some_and(|p| p.exists());
                            if ui.add_enabled(enabled, egui::Button::new("Compute & Preview in 3D")).clicked()
                                && let Some(p) = active_ochk
                            {
                                match self.eval_cube_from_ochk(p) {
                                    Ok(cube) => {
                                        let st = cube.stats();
                                        self.cubegen_status = format!(
                                            "Computed {} ({:?}, integral={:.5}, min={:.3e}, max={:.3e})",
                                            cube.comment2, st.dims, st.integral, st.min, st.max
                                        );
                                        action = Some(UtilityAction::PreviewCubeIn3D(cube));
                                    }
                                    Err(e) => self.cubegen_status = format!("CubeGen error: {e}"),
                                }
                            }
                            if ui.add_enabled(enabled, egui::Button::new("Compute & Save .cub File...")).clicked()
                                && let Some(p) = active_ochk
                                && let Some(out) = rfd::FileDialog::new().set_file_name("openqc_field.cub").save_file()
                            {
                                match self.eval_cube_from_ochk(p).and_then(|c| {
                                    let st = c.stats();
                                    c.to_file(&out)?;
                                    Ok((c, st))
                                }) {
                                    Ok((cube, st)) => {
                                        self.cubegen_status = format!(
                                            "Saved {} ({:?}, integral={:.5})",
                                            out.display(),
                                            st.dims,
                                            st.integral
                                        );
                                        action = Some(UtilityAction::PreviewCubeIn3D(cube));
                                    }
                                    Err(e) => self.cubegen_status = format!("CubeGen error: {e}"),
                                }
                            }
                        });
                        if !self.cubegen_status.is_empty() {
                            ui.label(&self.cubegen_status);
                        }
                    }
                    UtilityTab::CubMan => {
                        ui.horizontal(|ui| {
                            ui.label("Cube A:");
                            ui.text_edit_singleline(&mut self.cubman_path_a);
                            if ui.button("Browse A...").clicked()
                                && let Some(p) = rfd::FileDialog::new().add_filter("Cube", &["cub", "cube"]).pick_file()
                            {
                                self.cubman_path_a = p.display().to_string();
                            }
                        });
                        ui.horizontal(|ui| {
                            ui.label("Cube B:");
                            ui.text_edit_singleline(&mut self.cubman_path_b);
                            if ui.button("Browse B...").clicked()
                                && let Some(p) = rfd::FileDialog::new().add_filter("Cube", &["cub", "cube"]).pick_file()
                            {
                                self.cubman_path_b = p.display().to_string();
                            }
                        });
                        ui.horizontal_wrapped(|ui| {
                            ui.selectable_value(&mut self.cubman_op, CubManOp::Add, "Add (A + k*B)");
                            ui.selectable_value(&mut self.cubman_op, CubManOp::Subtract, "Subtract (A - k*B)");
                            ui.selectable_value(&mut self.cubman_op, CubManOp::Scale, "Scale (k * A)");
                            ui.selectable_value(&mut self.cubman_op, CubManOp::Square, "Square (A^2)");
                            ui.selectable_value(&mut self.cubman_op, CubManOp::Product, "Product (A * B)");
                            ui.add(egui::DragValue::new(&mut self.cubman_scale).speed(0.05).prefix("k="));
                        });
                        ui.horizontal(|ui| {
                            if ui.button("Inspect Cube A Stats").clicked() {
                                match CubeData::from_file(PathBuf::from(&self.cubman_path_a).as_path()) {
                                    Ok(c) => {
                                        let s = c.stats();
                                        self.cubman_report = format!(
                                            "Dims: {:?} ({} voxels)\nMin: {:.6e}\nMax: {:.6e}\nIntegral: {:.6e}\nRMS: {:.6e}",
                                            s.dims, s.n_voxels, s.min, s.max, s.integral, s.rms
                                        );
                                        self.cubman_result = Some(c.clone());
                                        action = Some(UtilityAction::PreviewCubeIn3D(c));
                                    }
                                    Err(e) => self.cubman_report = format!("Error: {e}"),
                                }
                            }
                            if ui.button("Execute CubMan & Preview 3D").clicked() {
                                let res = (|| -> quantum_types::Result<CubeData> {
                                    let ca = CubeData::from_file(PathBuf::from(&self.cubman_path_a).as_path())?;
                                    let cb = if self.cubman_path_b.trim().is_empty() {
                                        None
                                    } else {
                                        Some(CubeData::from_file(PathBuf::from(&self.cubman_path_b).as_path())?)
                                    };
                                    cubman_operate(&ca, cb.as_ref(), self.cubman_op, self.cubman_scale)
                                })();
                                match res {
                                    Ok(out_c) => {
                                        let s = out_c.stats();
                                        self.cubman_report = format!(
                                            "Result Dims: {:?}\nMin: {:.6e} | Max: {:.6e}\nIntegral: {:.6e} | RMS: {:.6e}",
                                            s.dims, s.min, s.max, s.integral, s.rms
                                        );
                                        self.cubman_result = Some(out_c.clone());
                                        action = Some(UtilityAction::PreviewCubeIn3D(out_c));
                                    }
                                    Err(e) => self.cubman_report = format!("CubMan error: {e}"),
                                }
                            }
                            if let Some(res_c) = &self.cubman_result
                                && ui.button("Save Output .cub...").clicked()
                                && let Some(out) = rfd::FileDialog::new().set_file_name("cubman_out.cub").save_file()
                            {
                                let _ = res_c.to_file(&out);
                            }
                        });
                        if !self.cubman_report.is_empty() {
                            ui.code(&self.cubman_report);
                        }
                    }
                    UtilityTab::FreqChk => {
                        ui.horizontal_wrapped(|ui| {
                            if ui.button("Load Active .ochk").clicked()
                                && let Some(p) = active_ochk
                                && let Ok(chk) = NativeCheckpoint::load_from_file(p)
                            {
                                self.freqchk_atom_syms = chk.molecule.atoms.iter().map(|a| a.element.symbol.to_string()).collect();
                                self.freqchk_masses = chk.molecule.atoms.iter().map(|a| a.mass_amu).collect();
                                self.freqchk_output = if chk.frequency_result.is_some() {
                                    format!("Loaded Hessian from {} ({} atoms). Adjust T/P/Masses and click Recompute.", p.display(), chk.molecule.atoms.len())
                                } else {
                                    "Loaded .ochk has no Hessian; run a Freq or Opt+Freq job first.".into()
                                };
                            }
                            if ui.button("Load .fchk...").clicked()
                                && let Some(p) = rfd::FileDialog::new().add_filter("Formatted Checkpoint", &["fchk"]).pick_file()
                                && let Ok(txt) = fs::read_to_string(&p)
                                && let Ok(sum) = inspect_fchk(&txt)
                            {
                                self.freqchk_atom_syms = sum
                                    .atomic_numbers
                                    .iter()
                                    .map(|&z| Element::from_atomic_number(z.min(255) as u8).map_or("X".to_string(), |e| e.symbol.to_string()))
                                    .collect();
                                self.freqchk_masses = sum.atomic_masses_amu.clone();
                                self.freqchk_output = format!("Loaded .fchk (has_hessian={}): {}", sum.has_hessian, p.display());
                                self.fchk_loaded_summary = Some(sum);
                            }
                            if ui.button("Set All H -> D (2.014102 amu)").clicked() {
                                for (sym, m) in self.freqchk_atom_syms.iter().zip(self.freqchk_masses.iter_mut()) {
                                    if sym == "H" {
                                        *m = 2.014_101_778;
                                    }
                                }
                            }
                        });
                        ui.horizontal_wrapped(|ui| {
                            ui.label("T (K):");
                            ui.add(egui::DragValue::new(&mut self.freqchk_temp_k).range(1.0..=5000.0));
                            ui.label("P (atm):");
                            ui.add(egui::DragValue::new(&mut self.freqchk_press_atm).speed(0.1).range(0.01..=1000.0));
                            ui.label("Scale:");
                            ui.add(egui::DragValue::new(&mut self.freqchk_scale).speed(0.005).range(0.5..=1.2));
                            ui.label("Symmetry #:");
                            ui.add(egui::DragValue::new(&mut self.freqchk_sym_num).range(1..=60));
                        });
                        if !self.freqchk_masses.is_empty() {
                            ui.horizontal_wrapped(|ui| {
                                ui.label("Isotope Masses (amu):");
                                for (i, (sym, mass)) in self.freqchk_atom_syms.iter().zip(self.freqchk_masses.iter_mut()).enumerate() {
                                    ui.add(egui::DragValue::new(mass).speed(0.01).prefix(format!("{sym}{}: ", i + 1)));
                                }
                            });
                        }
                        if ui.button("Recompute Vibrational Frequencies & RRHO Thermochemistry").clicked() {
                            match self.run_freqchk(active_ochk) {
                                Ok((freq, mol)) => {
                                    let mut txt = format!(
                                        "FreqChk T={:.2} K, P={:.2} atm, Scale={:.4}, Sym={}\nZPE = {:.6} Eh | H_corr = {:.6} Eh | G_corr = {:.6} Eh | S = {:.3} cal/mol-K\nModes:\n",
                                        freq.thermochemistry.temperature_k,
                                        freq.thermochemistry.pressure_atm,
                                        self.freqchk_scale,
                                        freq.thermochemistry.rotational_symmetry_number,
                                        freq.thermochemistry.zero_point_energy_ha,
                                        freq.thermochemistry.thermal_correction_enthalpy_ha,
                                        freq.thermochemistry.thermal_correction_gibbs_ha,
                                        freq.thermochemistry.entropy_total_cal_per_mol_k,
                                    );
                                    for m in &freq.modes {
                                        txt.push_str(&format!(
                                            "  Mode {:>2}: {:9.2} cm^-1 | RedMass {:6.3} | IR {:7.2} km/mol\n",
                                            m.mode_index, m.frequency_cm1, m.reduced_mass_amu, m.ir_intensity_km_per_mol
                                        ));
                                    }
                                    self.freqchk_output = txt;
                                    action = Some(UtilityAction::UpdateFreqResult(freq, mol));
                                }
                                Err(e) => self.freqchk_output = format!("FreqChk error: {e}"),
                            }
                        }
                        if !self.freqchk_output.is_empty() {
                            egui::ScrollArea::vertical().max_height(260.0).show(ui, |ui| {
                                ui.code(&self.freqchk_output);
                            });
                        }
                    }
                    UtilityTab::Checkpoints => {
                        ui.horizontal_wrapped(|ui| {
                            if ui.button("ChkChk (Inspect Active .ochk)").clicked() {
                                if let Some(p) = active_ochk
                                    && let Ok(chk) = NativeCheckpoint::load_from_file(p)
                                {
                                    self.chk_summary_text = format!(
                                        "File: {}\nTitle: {}\nRoute: {}\nBasis: {} ({} AOs)\nCharge/Mult: {} / {}\nTotal Energy: {:.12} Eh\nOpt Steps Saved: {} | Hessian Saved: {}",
                                        p.display(),
                                        chk.title,
                                        chk.route_line,
                                        chk.basis_name,
                                        chk.rhf.n_basis,
                                        chk.molecule.charge.0,
                                        chk.molecule.multiplicity.0,
                                        chk.rhf.total_energy_ha,
                                        chk.opt_steps.len(),
                                        chk.frequency_result.is_some()
                                    );
                                } else {
                                    self.chk_summary_text = "No active .ochk checkpoint loaded.".into();
                                }
                            }
                            if ui.button("UnFchk / Inspect .fchk...").clicked()
                                && let Some(p) = rfd::FileDialog::new().add_filter("Formatted Checkpoint", &["fchk"]).pick_file()
                                && let Ok(txt) = fs::read_to_string(&p)
                            {
                                match inspect_fchk(&txt) {
                                    Ok(sum) => {
                                        self.chk_summary_text = format!(
                                            "File: {}\nTitle: {}\nHeader: {}\nNAtoms: {} | NElec: {} | Charge/Mult: {}/{} | NBasis: {}\nTotal Energy: {:?}\nHas Gradient: {} | Has Hessian: {}",
                                            p.display(),
                                            sum.title,
                                            sum.method_basis_line,
                                            sum.n_atoms,
                                            sum.n_electrons,
                                            sum.charge,
                                            sum.multiplicity,
                                            sum.n_basis,
                                            sum.total_energy_ha,
                                            sum.has_gradient,
                                            sum.has_hessian
                                        );
                                        self.fchk_loaded_summary = Some(sum);
                                    }
                                    Err(e) => self.chk_summary_text = format!("UnFchk error: {e}"),
                                }
                            }
                            if ui
                                .add_enabled(active_fchk.is_some_and(|p| p.exists()), egui::Button::new("Inspect Active .fchk"))
                                .clicked()
                                && let Some(p) = active_fchk
                                && let Ok(txt) = fs::read_to_string(p)
                                && let Ok(sum) = inspect_fchk(&txt)
                            {
                                self.chk_summary_text = format!(
                                    "Active .fchk: {}\nTitle: {}\nHeader: {}\nNAtoms: {} | NBasis: {} | Energy: {:?}\nGradient: {} | Hessian: {}",
                                    p.display(), sum.title, sum.method_basis_line, sum.n_atoms, sum.n_basis, sum.total_energy_ha, sum.has_gradient, sum.has_hessian
                                );
                            }
                            if ui
                                .add_enabled(active_ochk.is_some_and(|p| p.exists()), egui::Button::new("FormChk (.ochk -> .fchk)..."))
                                .clicked()
                                && let Some(p) = active_ochk
                                && let Ok(chk) = NativeCheckpoint::load_from_file(p)
                                && let Some(out) = rfd::FileDialog::new().set_file_name("export.fchk").save_file()
                            {
                                let mut fchk = output_writer::format_fchk(&chk.title, &chk.basis_name, &chk.molecule, &chk.basis, &chk.rhf);
                                if let Some(freq) = &chk.frequency_result {
                                    output_writer::append_fchk_freq_section(&mut fchk, &chk.molecule, freq);
                                }
                                let _ = fs::write(&out, fchk);
                                self.chk_summary_text = format!("FormChk wrote {}", out.display());
                            }
                            if ui
                                .add_enabled(active_molecule.is_some(), egui::Button::new("C8609 Export .xyz..."))
                                .clicked()
                                && let Some(mol) = active_molecule
                                && let Some(out) = rfd::FileDialog::new().set_file_name("structure.xyz").save_file()
                            {
                                let _ = fs::write(&out, molecule_to_xyz(mol));
                                self.chk_summary_text = format!("Exported XYZ to {}", out.display());
                            }
                            if ui
                                .add_enabled(active_molecule.is_some(), egui::Button::new("Export .pdb..."))
                                .clicked()
                                && let Some(mol) = active_molecule
                                && let Some(out) = rfd::FileDialog::new().set_file_name("structure.pdb").save_file()
                            {
                                let _ = fs::write(&out, molecule_to_pdb(mol));
                                self.chk_summary_text = format!("Exported PDB to {}", out.display());
                            }
                        });
                        if !self.chk_summary_text.is_empty() {
                            ui.code(&self.chk_summary_text);
                        }
                    }
                }
            });

        self.open = is_open;
        action
    }

    fn eval_cube_from_ochk(&self, chk_path: &Path) -> quantum_types::Result<CubeData> {
        let chk = NativeCheckpoint::load_from_file(chk_path)?;
        let kind = match self.cubegen_kind {
            0 => CubeKind::Density,
            1 => CubeKind::SpinDensity,
            2 => CubeKind::PotentialScf,
            3 => CubeKind::MolecularOrbital(chk.rhf.n_occ.saturating_sub(1)),
            4 => CubeKind::MolecularOrbital(chk.rhf.n_occ),
            _ => CubeKind::MolecularOrbital(self.cubegen_mo_num.saturating_sub(1)),
        };
        evaluate_cube_data_with_spin(
            &chk.molecule,
            &chk.basis,
            &chk.rhf,
            chk.spin_density_matrix.as_deref(),
            kind,
            self.cubegen_grid,
        )
    }

    fn run_freqchk(
        &self,
        active_ochk: Option<&PathBuf>,
    ) -> quantum_types::Result<(FrequencyResult, Molecule)> {
        if let Some(p) = active_ochk
            && p.exists()
            && let Ok(chk) = NativeCheckpoint::load_from_file(p)
            && let Some(prev_freq) = chk.frequency_result
        {
            let mut mol = chk.molecule.clone();
            for (a, &m) in mol.atoms.iter_mut().zip(self.freqchk_masses.iter()) {
                if m > 0.1 {
                    a.mass_amu = m;
                }
            }
            let cfg = FreqConfig {
                step_bohr: 5.0e-3,
                temperature_k: self.freqchk_temp_k,
                pressure_atm: self.freqchk_press_atm,
                symmetry_number: self.freqchk_sym_num.max(1),
                scale_factor: self.freqchk_scale,
            };
            let res = analyze_hessian(
                &mol,
                prev_freq.electronic_energy_ha,
                prev_freq.hessian_hartree_per_bohr2,
                prev_freq.dipole_derivatives_au,
                &cfg,
            )?;
            return Ok((res, mol));
        }

        if let Some(sum) = &self.fchk_loaded_summary
            && let Some(hess) = &sum.hessian_full
        {
            let mut atoms = Vec::with_capacity(sum.coords_bohr.len());
            for (i, &pos) in sum.coords_bohr.iter().enumerate() {
                let z = sum.atomic_numbers.get(i).copied().unwrap_or(1);
                let el = Element::from_atomic_number(z.min(255) as u8)?;
                let mut a = Atom::from_bohr(el, Bohr3(pos));
                if let Some(&m) = self.freqchk_masses.get(i).filter(|&&v| v > 0.1) {
                    a.mass_amu = m;
                }
                atoms.push(a);
            }
            let mol = Molecule::new(
                "FreqChk_fchk",
                atoms,
                Charge(sum.charge),
                SpinMultiplicity(sum.multiplicity),
            )?;
            let cfg = FreqConfig {
                step_bohr: 5.0e-3,
                temperature_k: self.freqchk_temp_k,
                pressure_atm: self.freqchk_press_atm,
                symmetry_number: self.freqchk_sym_num.max(1),
                scale_factor: self.freqchk_scale,
            };
            let n_dim = 3 * mol.atoms.len();
            let res = analyze_hessian(
                &mol,
                sum.total_energy_ha.unwrap_or(0.0),
                hess.clone(),
                vec![0.0; 3 * n_dim],
                &cfg,
            )?;
            return Ok((res, mol));
        }

        Err(quantum_types::EngineError::InvalidGeometry(
            "no Hessian loaded; run Freq/Opt+Freq or load an .fchk with Force Constants".into(),
        ))
    }
}

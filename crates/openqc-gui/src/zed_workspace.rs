//! OpenQB-aligned Zed multi-pane IDE workspace layout for `OpenQcGuiApp`.
//! Features:
//! - Unified Zed Titlebar with Command Palette pill, Execution Pill Cluster, GPU badge, Theme & Density & Dock toggles
//! - Independent geometric vector icons (`icons.rs`) matching OpenQB
//! - Left Dock (`Ctrl+B`): Explorer & Batch Queue, Document Outline (`--Link1--` tree), Sample Presets
//! - Center Workspace: Zed-tabbed Job Editor (Structured / Route Builder / Split Syntax Preview),
//!   Colorized Output Log, 3D Results Visualizer, Convergence Plot, Exports & Cubes, Hardware & GPU
//! - Right Dock (`Ctrl+\`): Live Properties & GPU Telemetry Inspector + Contextual Help
//! - Bottom Dock (`Ctrl+J`): Live Route Diagnostics & Job Progress/Link Telemetry
//! - Zed Status Bar + Fuzzy Command Palette (`Ctrl+Shift+P`)

use std::fs;

use eframe::egui::{self, RichText};
use egui_plot::{Line, Plot, PlotPoints};

use crate::help_catalog::HelpTopic;
use crate::icons::{Icon, paint_icon, zed_icon_pill};
use crate::presets::{JobStepForm, SAMPLE_DECKS};
use crate::utilities::{UtilityAction, UtilityTab};
use crate::viz_3d::VizMode;
use crate::zed_theme::{
    UiDensity, ZedThemeMode, ZedTokens, apply_zed_visuals, card_frame, dock_frame, editor_frame,
    gjf_line_color, log_line_color, titlebar_frame, zed_badge, zed_dock_header, zed_status_dot,
    zed_tab_button_icon,
};
use crate::{BatchStatus, BottomDockTab, CenterTab, EditorViewMode, LeftDockTab, OpenQcGuiApp};
use output_writer::{CubeGridQuality, CubeKind, NativeCheckpoint, evaluate_cube_data_with_spin};

impl OpenQcGuiApp {
    pub(crate) fn render_zed_app(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let tokens = ZedTokens::from_mode(self.theme_mode);
        apply_zed_visuals(&ctx, &tokens, self.ui_density);

        self.help.begin_frame();
        self.handle_shortcuts(&ctx);
        self.poll_worker();
        if self.active_job_id.is_some() || self.prewarm_rx.is_some() {
            ctx.request_repaint_after(std::time::Duration::from_millis(80));
        }

        // 1. Unified Zed Titlebar
        self.render_zed_titlebar(ui, &ctx, &tokens);

        // 2. Zed Status Bar (bottom-most)
        if self.preferences.show_status_bar {
            self.render_zed_status_bar(ui, &tokens);
        }

        // 3. Left Dock (Explorer & Batch, Outline, Presets)
        if self.left_dock_open {
            self.render_zed_left_dock(ui, &tokens);
        }

        // 4. Right Dock (Inspector & Inline Contextual Help)
        if self.right_dock_open {
            self.render_zed_right_dock(ui, &tokens);
        }

        // 5. Bottom Dock (Diagnostics & Job Progress)
        if self.bottom_dock_open {
            self.render_zed_bottom_dock(ui, &tokens);
        }

        // 6. Central Tabbed Workspace
        self.render_zed_center_workspace(ui, &tokens);

        // 7. Command Palette & Floating Modals
        if let Some(cmd) = self.cmd_palette.show(&ctx, &tokens) {
            self.execute_palette_command(cmd);
        }
        if let Some(new_out) = self.preferences.show_window(&ctx, &mut self.help) {
            self.work_dir = new_out;
        }
        if let Some(act) = self.utilities.show_window(
            &ctx,
            self.results_snapshot.molecule.as_ref(),
            self.selected_checkpoint_path.as_ref(),
            self.selected_fchk_path.as_ref(),
            &mut self.help,
        ) {
            match act {
                UtilityAction::SendCartesianToEditor(coords, q, m) => {
                    self.sync_step_forms_from_gjf();
                    if let Some(s) = self.step_forms.first_mut() {
                        s.charge_mult = format!("{q} {m}");
                        s.molecule_spec = coords;
                    }
                    self.sync_gjf_from_step_forms();
                    self.center_tab = CenterTab::JobEditor;
                    self.status_banner =
                        "Imported converted Cartesian coordinates into Job Editor.".into();
                }
                UtilityAction::PreviewCubeIn3D(cube) => {
                    self.results_snapshot.active_cube = Some(cube);
                    self.viz_3d.mode = VizMode::VolumetricIsosurface3D;
                    self.center_tab = CenterTab::Results3D;
                }
                UtilityAction::UpdateFreqResult(freq, mol) => {
                    self.results_snapshot.freq_result = Some(freq);
                    self.results_snapshot.molecule = Some(mol);
                    self.viz_3d.mode = VizMode::StructureAndModes;
                    self.center_tab = CenterTab::Results3D;
                }
            }
        }
        if let Some((stem, gjf)) = self.help.show_tutorial_window(&ctx) {
            self.load_sample_deck(stem, gjf);
            self.center_tab = CenterTab::JobEditor;
        }
        if self.about_open {
            let mut open = self.about_open;
            egui::Window::new("About OpenQC")
                .open(&mut open)
                .collapsible(false)
                .resizable(false)
                .show(&ctx, |ui| {
                    ui.heading(format!("OpenQC v{}", env!("CARGO_PKG_VERSION")));
                    ui.label("Independent, Open-Source Pure-Rust Quantum Chemistry Workbench");
                    ui.label("Dual-licensed under MIT OR Apache-2.0");
                    ui.separator();
                    ui.label("Gaussian and GaussView are trademarks of Gaussian, Inc. ORCA and other product names are trademarks of their owners. This project is independent and is not affiliated with, endorsed by or sponsored by any of them. It contains no proprietary software and does not require it.");
                });
            self.about_open = open;
        }
        self.help.show_interactive_tooltip(&ctx);
    }

    fn render_zed_titlebar(&mut self, ui: &mut egui::Ui, ctx: &egui::Context, t: &ZedTokens) {
        egui::Panel::top("zed_titlebar")
            .frame(titlebar_frame(t))
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    zed_badge(ui, "OpenQC", t.background, t.text_accent);
                    ui.label(
                        RichText::new(format!("{}.gjf", self.job_stem))
                            .monospace()
                            .small()
                            .color(t.text_muted),
                    );
                    ui.separator();

                    // Compact Menu Bar
                    egui::MenuBar::new().ui(ui, |ui| {
                        ui.menu_button("File", |ui| {
                            let r_new = ui.button("New   Ctrl+N");
                            self.help.bind(ui, &r_new, HelpTopic::NewJob);
                            if r_new.clicked() {
                                self.new_blank_job();
                                ui.close();
                            }
                            let r_open = ui.button("Open...   Ctrl+O");
                            self.help.bind(ui, &r_open, HelpTopic::OpenJob);
                            if r_open.clicked() {
                                self.open_job_dialog();
                                ui.close();
                            }
                            let r_mod = ui.button("Modify...   Ctrl+M");
                            self.help.bind(ui, &r_mod, HelpTopic::ModifyJob);
                            if r_mod.clicked() {
                                self.editor_mode = EditorViewMode::StructuredRoute;
                                self.center_tab = CenterTab::JobEditor;
                                self.sync_step_forms_from_gjf();
                                ui.close();
                            }
                            ui.separator();
                            ui.menu_button("Load Sample Deck", |ui| {
                                for sample in SAMPLE_DECKS {
                                    if ui.button(sample.label).clicked() {
                                        self.load_sample_deck(sample.stem, sample.gjf);
                                        self.center_tab = CenterTab::JobEditor;
                                        ui.close();
                                    }
                                }
                            });
                            if ui.button("Save .gjf...").clicked() {
                                if let Some(path) = rfd::FileDialog::new()
                                    .set_file_name(format!("{}.gjf", self.job_stem))
                                    .save_file()
                                    && fs::write(&path, &self.gjf_text).is_ok()
                                {
                                    self.status_banner = format!("Saved {}", path.display());
                                }
                                ui.close();
                            }
                            ui.separator();
                            let r_pref = ui.button("Preferences   Ctrl+P");
                            self.help.bind(ui, &r_pref, HelpTopic::Preferences);
                            if r_pref.clicked() {
                                self.preferences.open = true;
                                ui.close();
                            }
                            ui.separator();
                            if ui.button("Exit   Alt+F4").clicked() {
                                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                            }
                        });

                        ui.menu_button("Process", |ui| {
                            let valid = self.validate_current_deck().is_ok();
                            let is_active = self.active_job_id.is_some();
                            let r_run = ui
                                .add_enabled(valid, egui::Button::new("Begin Processing   Ctrl+R"));
                            self.help.bind(ui, &r_run, HelpTopic::BeginProcessing);
                            if r_run.clicked() {
                                self.enqueue_current_job(true);
                                ui.close();
                            }
                            ui.separator();
                            let r_pause = ui.add_enabled(
                                is_active && !self.is_paused_ui,
                                egui::Button::new("Pause"),
                            );
                            self.help.bind(ui, &r_pause, HelpTopic::PauseJob);
                            if r_pause.clicked() {
                                self.pause_active_job();
                                ui.close();
                            }
                            let r_pnext =
                                ui.add_enabled(is_active, egui::Button::new("Pause @Next Link"));
                            self.help.bind(ui, &r_pnext, HelpTopic::PauseNextLink);
                            if r_pnext.clicked() {
                                self.pause_next_link();
                                ui.close();
                            }
                            let r_res =
                                ui.add_enabled(self.is_paused_ui, egui::Button::new("Resume"));
                            self.help.bind(ui, &r_res, HelpTopic::ResumeJob);
                            if r_res.clicked() {
                                self.resume_active_job();
                                ui.close();
                            }
                            ui.separator();
                            let r_kill =
                                ui.add_enabled(is_active, egui::Button::new("Kill Job   Ctrl+K"));
                            self.help.bind(ui, &r_kill, HelpTopic::KillJob);
                            if r_kill.clicked() {
                                self.kill_active_job();
                                ui.close();
                            }
                            let r_eb =
                                ui.add_enabled(self.batch_running, egui::Button::new("End Batch"));
                            self.help.bind(ui, &r_eb, HelpTopic::EndBatch);
                            if r_eb.clicked() {
                                self.batch_running = false;
                                self.status_banner =
                                    "Batch will stop after current job completes.".into();
                                ui.close();
                            }
                            let r_kb = ui.add_enabled(
                                is_active || self.batch_running,
                                egui::Button::new("Kill Batch"),
                            );
                            self.help.bind(ui, &r_kb, HelpTopic::KillBatch);
                            if r_kb.clicked() {
                                self.kill_batch();
                                ui.close();
                            }
                        });

                        ui.menu_button("Utilities", |ui| {
                            let r_bl = ui.button("Edit Batch List");
                            self.help.bind(ui, &r_bl, HelpTopic::EditBatchList);
                            if r_bl.clicked() {
                                self.left_dock_open = true;
                                self.left_dock_tab = LeftDockTab::ExplorerAndBatch;
                                ui.close();
                            }
                            ui.separator();
                            for (lbl, tab, topic) in [
                                (
                                    "NewZMat (Z-Matrix / XYZ / PDB)",
                                    UtilityTab::NewZMat,
                                    HelpTopic::NewZMat,
                                ),
                                (
                                    "CubeGen (Density / ESP / MO)",
                                    UtilityTab::CubeGen,
                                    HelpTopic::CubeGen,
                                ),
                                ("CubMan (Cube Math)", UtilityTab::CubMan, HelpTopic::CubMan),
                                (
                                    "FreqChk (Thermo / Isotopes)",
                                    UtilityTab::FreqChk,
                                    HelpTopic::FreqChk,
                                ),
                                (
                                    "FormChk (.ochk -> .fchk)",
                                    UtilityTab::Checkpoints,
                                    HelpTopic::FormChk,
                                ),
                                (
                                    "UnFchk (.fchk Inspector)",
                                    UtilityTab::Checkpoints,
                                    HelpTopic::UnFchk,
                                ),
                                (
                                    "ChkChk (Checkpoint Summary)",
                                    UtilityTab::Checkpoints,
                                    HelpTopic::ChkChk,
                                ),
                                (
                                    "C8609 / Format Converter",
                                    UtilityTab::Checkpoints,
                                    HelpTopic::FormatConverter,
                                ),
                            ] {
                                let r = ui.button(lbl);
                                self.help.bind(ui, &r, topic);
                                if r.clicked() {
                                    self.utilities.tab = tab;
                                    self.utilities.open = true;
                                    ui.close();
                                }
                            }
                            ui.separator();
                            let r_vw = ui.button("External PDB / Molecular-Workbench Viewer");
                            self.help.bind(ui, &r_vw, HelpTopic::ExternalViewer);
                            if r_vw.clicked() {
                                self.launch_molecular_workbench();
                                ui.close();
                            }
                        });

                        ui.menu_button("View", |ui| {
                            ui.checkbox(
                                &mut self.left_dock_open,
                                "Left Dock (Explorer & Batch)   Ctrl+B",
                            );
                            ui.checkbox(
                                &mut self.bottom_dock_open,
                                "Bottom Dock (Diagnostics & Progress)   Ctrl+J",
                            );
                            ui.checkbox(
                                &mut self.right_dock_open,
                                "Right Dock (Inspector & Help)   Ctrl+\\",
                            );
                            ui.separator();
                            ui.menu_button("Theme", |ui| {
                                for m in ZedThemeMode::ALL {
                                    if ui
                                        .selectable_value(&mut self.theme_mode, m, m.label())
                                        .clicked()
                                    {
                                        ui.close();
                                    }
                                }
                            });
                            ui.menu_button("UI Density", |ui| {
                                for d in UiDensity::ALL {
                                    if ui
                                        .selectable_value(&mut self.ui_density, d, d.label())
                                        .clicked()
                                    {
                                        ui.close();
                                    }
                                }
                            });
                            ui.separator();
                            ui.checkbox(&mut self.preferences.show_toolbar, "Execution Toolbar");
                            ui.checkbox(
                                &mut self.preferences.show_output_pane,
                                "Processing Output",
                            );
                            ui.checkbox(&mut self.preferences.show_status_bar, "Status Bar");
                            ui.separator();
                            if ui.button("3D Results Visualizer").clicked() {
                                self.center_tab = CenterTab::Results3D;
                                ui.close();
                            }
                            if ui.button("Editor (Open .gjf externally)").clicked() {
                                self.launch_external_editor(false);
                                ui.close();
                            }
                            if ui
                                .add_enabled(
                                    self.selected_log_path.is_some(),
                                    egui::Button::new("Editor -> Output File"),
                                )
                                .clicked()
                            {
                                self.launch_external_editor(true);
                                ui.close();
                            }
                        });

                        ui.menu_button("Help", |ui| {
                            if ui.button("Contents & Interactive Tutorials   F1").clicked() {
                                self.help.drawer_open = true;
                                ui.close();
                            }
                            if ui.button("Command Palette   Ctrl+Shift+P").clicked() {
                                self.cmd_palette.open_palette();
                                ui.close();
                            }
                            ui.separator();
                            if ui.button("About OpenQC...").clicked() {
                                self.about_open = true;
                                ui.close();
                            }
                        });
                    });

                    ui.separator();

                    // OpenQB-style Command Palette Trigger Pill with QuickGo vector icon
                    if zed_icon_pill(
                        ui,
                        t,
                        false,
                        Icon::QuickGo,
                        "Search commands, routes, utilities...   Ctrl+Shift+P",
                    )
                    .clicked()
                    {
                        self.cmd_palette.open_palette();
                    }

                    // Right-aligned Execution Pill Cluster + GPU + Theme + Dock Toggles
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        let r_rd = zed_icon_pill(ui, t, self.right_dock_open, Icon::DockRight, "");
                        r_rd.clone().on_hover_text("Toggle Right Dock (Ctrl+\\)");
                        if r_rd.clicked() {
                            self.right_dock_open = !self.right_dock_open;
                        }
                        let r_bd =
                            zed_icon_pill(ui, t, self.bottom_dock_open, Icon::DockBottom, "");
                        r_bd.clone().on_hover_text("Toggle Bottom Dock (Ctrl+J)");
                        if r_bd.clicked() {
                            self.bottom_dock_open = !self.bottom_dock_open;
                        }
                        let r_ld = zed_icon_pill(ui, t, self.left_dock_open, Icon::DockLeft, "");
                        r_ld.clone().on_hover_text("Toggle Left Dock (Ctrl+B)");
                        if r_ld.clicked() {
                            self.left_dock_open = !self.left_dock_open;
                        }

                        ui.separator();

                        if zed_icon_pill(ui, t, false, Icon::Preferences, "")
                            .on_hover_text("Preferences (Ctrl+P)")
                            .clicked()
                        {
                            self.preferences.open = true;
                        }
                        if zed_icon_pill(ui, t, false, Icon::ThemeToggle, self.theme_mode.label())
                            .clicked()
                        {
                            self.theme_mode = self.theme_mode.cycle();
                        }

                        let gpu_col = if self.preferences.gpu_mandatory {
                            t.status_success
                        } else {
                            t.text_accent
                        };
                        let r_gpu = ui.checkbox(
                            &mut self.preferences.gpu_mandatory,
                            RichText::new("GPU Mandatory")
                                .small()
                                .strong()
                                .color(gpu_col),
                        );
                        self.help.bind(ui, &r_gpu, HelpTopic::GpuMandatory);

                        if self.preferences.show_toolbar {
                            ui.separator();
                            let valid = self.validate_current_deck().is_ok();
                            let is_active = self.active_job_id.is_some();

                            let b_batch = zed_icon_pill(ui, t, false, Icon::BatchQueue, "+ Batch");
                            self.help.bind(ui, &b_batch, HelpTopic::EditBatchList);
                            if b_batch.clicked() {
                                self.enqueue_current_job(false);
                            }

                            let b_kill = ui
                                .add_enabled_ui(is_active, |ui| {
                                    zed_icon_pill(ui, t, false, Icon::Kill, "Kill")
                                })
                                .inner;
                            self.help.bind(ui, &b_kill, HelpTopic::KillJob);
                            if b_kill.clicked() {
                                self.kill_active_job();
                            }

                            let b_res = ui
                                .add_enabled_ui(self.is_paused_ui, |ui| {
                                    zed_icon_pill(ui, t, false, Icon::RunCalc, "Resume")
                                })
                                .inner;
                            self.help.bind(ui, &b_res, HelpTopic::ResumeJob);
                            if b_res.clicked() {
                                self.resume_active_job();
                            }

                            let b_pnext = ui
                                .add_enabled_ui(is_active, |ui| {
                                    zed_icon_pill(ui, t, false, Icon::PauseNext, "")
                                })
                                .inner;
                            self.help.bind(ui, &b_pnext, HelpTopic::PauseNextLink);
                            if b_pnext.clicked() {
                                self.pause_next_link();
                            }

                            let b_pause = ui
                                .add_enabled_ui(is_active && !self.is_paused_ui, |ui| {
                                    zed_icon_pill(ui, t, false, Icon::Pause, "")
                                })
                                .inner;
                            self.help.bind(ui, &b_pause, HelpTopic::PauseJob);
                            if b_pause.clicked() {
                                self.pause_active_job();
                            }

                            let b_run = ui
                                .add_enabled_ui(valid, |ui| {
                                    zed_icon_pill(ui, t, valid, Icon::RunCalc, "Run")
                                })
                                .inner;
                            self.help.bind(ui, &b_run, HelpTopic::BeginProcessing);
                            if b_run.clicked() {
                                self.enqueue_current_job(true);
                            }
                        }
                    });
                });
            });
    }

    fn render_zed_status_bar(&mut self, ui: &mut egui::Ui, t: &ZedTokens) {
        egui::Panel::bottom("zed_status_bar")
            .frame(titlebar_frame(t))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    zed_badge(ui, "main", t.text_accent, t.elevated_surface_bg);
                    match self.validate_current_deck() {
                        Ok(_) => {
                            zed_status_dot(ui, t, t.status_success, "0 route errors");
                        }
                        Err(_) => {
                            zed_status_dot(ui, t, t.status_error, "1 route error");
                        }
                    }
                    ui.separator();
                    if let Some(t0) = self.active_started_at {
                        ui.label(
                            RichText::new(format!("{:.1}s", t0.elapsed().as_secs_f64()))
                                .small()
                                .monospace()
                                .color(t.status_warning),
                        );
                        ui.separator();
                    }
                    ui.label(
                        RichText::new(&self.help.status_bar_hint)
                            .small()
                            .color(t.text_accent),
                    );
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.label(
                            RichText::new(self.theme_mode.label())
                                .small()
                                .color(t.text_placeholder),
                        );
                        ui.separator();
                        ui.label(
                            RichText::new(format!("Steps: {}", self.step_forms.len()))
                                .small()
                                .monospace()
                                .color(t.text_muted),
                        );
                        ui.separator();
                        ui.label(
                            RichText::new(self.effective_backend_name())
                                .small()
                                .monospace()
                                .color(t.cyan),
                        );
                        ui.separator();
                        ui.label(
                            RichText::new(&self.status_banner)
                                .small()
                                .color(t.text_muted),
                        );
                    });
                });
            });
    }

    fn render_zed_left_dock(&mut self, ui: &mut egui::Ui, t: &ZedTokens) {
        egui::Panel::left("zed_left_dock")
            .resizable(true)
            .default_size(270.0)
            .min_size(210.0)
            .frame(dock_frame(t))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.selectable_value(
                        &mut self.left_dock_tab,
                        LeftDockTab::ExplorerAndBatch,
                        "Batch & Files",
                    );
                    ui.selectable_value(&mut self.left_dock_tab, LeftDockTab::Outline, "Outline");
                    ui.selectable_value(&mut self.left_dock_tab, LeftDockTab::Presets, "Presets");
                });
                ui.separator();

                match self.left_dock_tab {
                    LeftDockTab::ExplorerAndBatch => {
                        zed_dock_header(ui, t, "Workspace File");
                        ui.horizontal_wrapped(|ui| {
                            let b_new = zed_icon_pill(ui, t, false, Icon::FileNew, "New");
                            self.help.bind(ui, &b_new, HelpTopic::NewJob);
                            if b_new.clicked() {
                                self.new_blank_job();
                                self.center_tab = CenterTab::JobEditor;
                            }
                            let b_open = zed_icon_pill(ui, t, false, Icon::FileOpen, "Open");
                            self.help.bind(ui, &b_open, HelpTopic::OpenJob);
                            if b_open.clicked() {
                                self.open_job_dialog();
                            }
                            if zed_icon_pill(ui, t, false, Icon::FileSave, "Save").clicked()
                                && let Some(path) = rfd::FileDialog::new()
                                    .set_file_name(format!("{}.gjf", self.job_stem))
                                    .save_file()
                                && fs::write(&path, &self.gjf_text).is_ok()
                            {
                                self.status_banner = format!("Saved {}", path.display());
                            }
                        });
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("Stem:").small().color(t.text_muted));
                            ui.text_edit_singleline(&mut self.job_stem);
                        });
                        ui.separator();

                        zed_dock_header(
                            ui,
                            t,
                            &format!("Batch Queue ({})", self.batch_queue.len()),
                        );
                        ui.horizontal_wrapped(|ui| {
                            let has_pending = self
                                .batch_queue
                                .iter()
                                .any(|j| j.status == BatchStatus::Pending);
                            if ui
                                .add_enabled(
                                    has_pending && self.active_job_id.is_none(),
                                    egui::Button::new("Run All").small(),
                                )
                                .clicked()
                            {
                                self.batch_running = true;
                                self.start_next_pending_batch_job();
                            }
                            if ui.small_button("Load .bcf").clicked()
                                && let Some(path) = rfd::FileDialog::new()
                                    .add_filter("Batch List", &["bcf"])
                                    .pick_file()
                                && let Ok(txt) = fs::read_to_string(&path)
                            {
                                self.load_bcf_text(&txt);
                            }
                            if ui.small_button("Clear Done").clicked() {
                                self.batch_queue.retain(|j| {
                                    j.status == BatchStatus::Pending
                                        || j.status == BatchStatus::Running
                                });
                            }
                        });
                        ui.add_space(4.0);

                        let mut run_id = None;
                        let mut load_idx = None;
                        let mut remove_idx = None;
                        let mut swap_pair: Option<(usize, usize)> = None;
                        let len = self.batch_queue.len();

                        egui::ScrollArea::vertical()
                            .id_salt("zed_batch_scroll")
                            .show(ui, |ui| {
                                for (idx, entry) in self.batch_queue.iter().enumerate() {
                                    card_frame(t).show(ui, |ui| {
                                        let col = match entry.status {
                                            BatchStatus::Pending => t.text_muted,
                                            BatchStatus::Running => t.text_accent,
                                            BatchStatus::Completed => t.status_success,
                                            BatchStatus::Failed => t.status_error,
                                            BatchStatus::Cancelled => t.status_warning,
                                        };
                                        ui.horizontal(|ui| {
                                            let (dr, _) = ui.allocate_exact_size(
                                                egui::vec2(8.0, 8.0),
                                                egui::Sense::hover(),
                                            );
                                            ui.painter().circle_filled(dr.center(), 3.5, col);
                                            ui.strong(format!("#{} {}", entry.id, entry.stem));
                                            ui.with_layout(
                                                egui::Layout::right_to_left(egui::Align::Center),
                                                |ui| {
                                                    ui.label(
                                                        RichText::new(format!(
                                                            "{:.1}s",
                                                            entry.elapsed_secs
                                                        ))
                                                        .small()
                                                        .monospace()
                                                        .color(t.text_placeholder),
                                                    );
                                                },
                                            );
                                        });
                                        if let Some(e) = entry.energy_ha {
                                            ui.label(
                                                RichText::new(format!("E = {e:.8} Eh"))
                                                    .small()
                                                    .monospace()
                                                    .color(t.cyan),
                                            );
                                        } else {
                                            ui.label(
                                                RichText::new(&entry.summary)
                                                    .small()
                                                    .color(t.text_muted),
                                            );
                                        }
                                        ui.horizontal(|ui| {
                                            let is_start = idx == self.batch_start_index;
                                            if ui
                                                .selectable_label(
                                                    is_start,
                                                    if is_start { "* Start" } else { "Start@" },
                                                )
                                                .clicked()
                                            {
                                                self.batch_start_index = idx;
                                            }
                                            if entry.status == BatchStatus::Pending
                                                && self.active_job_id.is_none()
                                                && ui.small_button("Run").clicked()
                                            {
                                                run_id = Some(entry.id);
                                            }
                                            if !entry.log_text.is_empty()
                                                && ui.small_button("Log").clicked()
                                            {
                                                load_idx = Some(idx);
                                            }
                                            if idx > 0
                                                && entry.status != BatchStatus::Running
                                                && ui.small_button("Up").clicked()
                                            {
                                                swap_pair = Some((idx, idx - 1));
                                            }
                                            if idx + 1 < len
                                                && entry.status != BatchStatus::Running
                                                && ui.small_button("Dn").clicked()
                                            {
                                                swap_pair = Some((idx, idx + 1));
                                            }
                                            if entry.status != BatchStatus::Running
                                                && ui.small_button("Del").clicked()
                                            {
                                                remove_idx = Some(idx);
                                            }
                                        });
                                    });
                                }
                                if self.batch_queue.is_empty() {
                                    ui.label(
                                        RichText::new(
                                            "No jobs in batch queue.\nClick '+ Batch' or 'Run'.",
                                        )
                                        .small()
                                        .color(t.text_placeholder),
                                    );
                                }
                            });

                        if let Some((a, b)) = swap_pair {
                            self.batch_queue.swap(a, b);
                        }
                        if let Some(id) = run_id {
                            self.start_job_by_id(id);
                        }
                        if let Some(idx) = load_idx {
                            let e = &self.batch_queue[idx];
                            self.full_log_text = e.log_text.clone();
                            self.selected_log_path = e.log_path.clone();
                            self.selected_fchk_path = e.fchk_path.clone();
                            self.selected_checkpoint_path = e.ochk_path.clone();
                            self.center_tab = CenterTab::OutputLog;
                        }
                        if let Some(idx) = remove_idx {
                            self.batch_queue.remove(idx);
                        }
                    }
                    LeftDockTab::Outline => {
                        zed_dock_header(ui, t, "Deck Outline (--Link1--)");
                        egui::ScrollArea::vertical()
                            .id_salt("zed_outline_scroll")
                            .show(ui, |ui| {
                                for (idx, step) in self.step_forms.iter().enumerate() {
                                    let selected = idx == self.active_step_idx;
                                    let n_atoms = step
                                        .molecule_spec
                                        .lines()
                                        .filter(|l| !l.trim().is_empty())
                                        .count();
                                    if ui
                                        .selectable_label(
                                            selected,
                                            format!("Step {} ({} lines)", idx + 1, n_atoms),
                                        )
                                        .clicked()
                                    {
                                        self.active_step_idx = idx;
                                        self.center_tab = CenterTab::JobEditor;
                                    }
                                    ui.indent(format!("outline_step_{idx}"), |ui| {
                                        if !step.link0_section.trim().is_empty() {
                                            ui.label(
                                                RichText::new(
                                                    step.link0_section.lines().next().unwrap_or(""),
                                                )
                                                .small()
                                                .monospace()
                                                .color(t.purple),
                                            );
                                        }
                                        ui.label(
                                            RichText::new(step.route_section.trim())
                                                .small()
                                                .monospace()
                                                .color(t.text_accent),
                                        );
                                        ui.label(
                                            RichText::new(format!(
                                                "q/m: {}",
                                                step.charge_mult.trim()
                                            ))
                                            .small()
                                            .monospace()
                                            .color(t.status_warning),
                                        );
                                    });
                                    ui.add_space(4.0);
                                }
                            });
                    }
                    LeftDockTab::Presets => {
                        zed_dock_header(ui, t, "Sample Chemistry Decks");
                        egui::ScrollArea::vertical()
                            .id_salt("zed_presets_scroll")
                            .show(ui, |ui| {
                                for sample in SAMPLE_DECKS {
                                    if ui.button(sample.label).clicked() {
                                        self.load_sample_deck(sample.stem, sample.gjf);
                                        self.center_tab = CenterTab::JobEditor;
                                    }
                                }
                            });
                    }
                }
            });
    }

    fn render_zed_right_dock(&mut self, ui: &mut egui::Ui, t: &ZedTokens) {
        egui::Panel::right("zed_right_dock")
            .resizable(true)
            .default_size(290.0)
            .min_size(220.0)
            .frame(dock_frame(t))
            .show(ui, |ui| {
                zed_dock_header(ui, t, "Properties & Telemetry");
                card_frame(t).show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("Backend:").small().color(t.text_muted));
                        ui.label(
                            RichText::new(self.effective_backend_name())
                                .small()
                                .monospace()
                                .color(t.cyan),
                        );
                    });
                    if let Some(e_tot) = self.results_snapshot.total_energy_ha {
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("Total Energy:").small().color(t.text_muted));
                            ui.label(
                                RichText::new(format!("{e_tot:.8} Eh"))
                                    .small()
                                    .monospace()
                                    .color(t.status_success),
                            );
                        });
                        if let Some(dip) = self.results_snapshot.dipole_au {
                            let dip_d = (dip[0] * dip[0] + dip[1] * dip[1] + dip[2] * dip[2])
                                .sqrt()
                                * 2.541746;
                            ui.horizontal(|ui| {
                                ui.label(RichText::new("Dipole:").small().color(t.text_muted));
                                ui.label(
                                    RichText::new(format!("{dip_d:.4} D"))
                                        .small()
                                        .monospace()
                                        .color(t.text),
                                );
                            });
                        }
                        if let Some(mol) = &self.results_snapshot.molecule {
                            ui.horizontal(|ui| {
                                ui.label(
                                    RichText::new("Atoms / SCF Cycles:")
                                        .small()
                                        .color(t.text_muted),
                                );
                                ui.label(
                                    RichText::new(format!(
                                        "{} / {}",
                                        mol.atoms.len(),
                                        self.results_snapshot.scf_energies.len()
                                    ))
                                    .small()
                                    .monospace(),
                                );
                            });
                        }
                    } else {
                        ui.label(
                            RichText::new("Run a job to inspect SCF energy, dipole, and orbitals.")
                                .small()
                                .color(t.text_placeholder),
                        );
                    }
                    if let Some(tel) = &self.last_gpu_telemetry {
                        ui.separator();
                        ui.label(
                            RichText::new(tel.device_name.as_str())
                                .small()
                                .strong()
                                .color(t.status_success),
                        );
                        ui.label(
                            RichText::new(format!(
                                "{} kernels, {} DGEMM, {:.2} ms",
                                tel.kernel_launches, tel.dgemm_calls, tel.gpu_compute_ms
                            ))
                            .small()
                            .monospace()
                            .color(t.text_muted),
                        );
                    }
                });

                ui.add_space(6.0);
                zed_dock_header(ui, t, "Quick Utilities");
                ui.horizontal_wrapped(|ui| {
                    for (lbl, tab) in [
                        ("NewZMat", UtilityTab::NewZMat),
                        ("CubeGen", UtilityTab::CubeGen),
                        ("CubMan", UtilityTab::CubMan),
                        ("FreqChk", UtilityTab::FreqChk),
                        ("FormChk", UtilityTab::Checkpoints),
                    ] {
                        if ui.small_button(lbl).clicked() {
                            self.utilities.tab = tab;
                            self.utilities.open = true;
                        }
                    }
                    if ui.small_button("3D Workbench").clicked() {
                        self.launch_molecular_workbench();
                    }
                });

                ui.add_space(8.0);
                ui.separator();
                zed_dock_header(ui, t, "Contextual Help & Tutorials");
                ui.label(
                    RichText::new(&self.help.status_bar_hint)
                        .small()
                        .color(t.text_accent),
                );
                ui.horizontal(|ui| {
                    if zed_icon_pill(ui, t, false, Icon::Help, "Tutorials (F1)").clicked() {
                        self.help.drawer_open = true;
                    }
                    if zed_icon_pill(ui, t, false, Icon::QuickGo, "Cmd Palette").clicked() {
                        self.cmd_palette.open_palette();
                    }
                });
            });
    }

    fn render_zed_bottom_dock(&mut self, ui: &mut egui::Ui, t: &ZedTokens) {
        egui::Panel::bottom("zed_bottom_dock")
            .resizable(true)
            .default_size(110.0)
            .min_size(76.0)
            .frame(dock_frame(t))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.selectable_value(
                        &mut self.bottom_dock_tab,
                        BottomDockTab::Diagnostics,
                        "Diagnostics",
                    );
                    ui.selectable_value(
                        &mut self.bottom_dock_tab,
                        BottomDockTab::Progress,
                        "Progress & Link Telemetry",
                    );
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        let frac = if self.active_job_id.is_some() {
                            ((self.scf_trace.len() as f32) / 14.0).clamp(0.08, 0.92)
                        } else if self.stage_banner.contains("Complete") {
                            1.0
                        } else {
                            0.0
                        };
                        ui.add(
                            egui::ProgressBar::new(frac)
                                .desired_width(220.0)
                                .text(&self.stage_banner),
                        );
                    });
                });
                ui.separator();

                match self.bottom_dock_tab {
                    BottomDockTab::Diagnostics => match self.validate_current_deck() {
                        Ok((n_bas, summary)) => {
                            ui.horizontal(|ui| {
                                zed_badge(ui, "VALID", t.background, t.status_success);
                                ui.label(
                                    RichText::new(format!("{summary} ({n_bas} basis functions)"))
                                        .monospace()
                                        .small()
                                        .color(t.text),
                                );
                            });
                        }
                        Err(e) => {
                            ui.horizontal(|ui| {
                                zed_badge(ui, "ERROR", t.background, t.status_error);
                                ui.label(
                                    RichText::new(e).monospace().small().color(t.status_error),
                                );
                            });
                        }
                    },
                    BottomDockTab::Progress => {
                        let pending = self
                            .batch_queue
                            .iter()
                            .filter(|j| j.status == BatchStatus::Pending)
                            .count();
                        ui.horizontal_wrapped(|ui| {
                            ui.label(RichText::new("Batch:").small().strong().color(t.text_muted));
                            ui.monospace(format!("{} ({pending} pending)", self.batch_queue.len()));
                            ui.separator();
                            ui.label(
                                RichText::new("Active:")
                                    .small()
                                    .strong()
                                    .color(t.text_muted),
                            );
                            ui.monospace(self.active_job_id.map_or_else(
                                || "None".into(),
                                |id| format!("#{id} ({})", self.job_stem),
                            ));
                            ui.separator();
                            ui.label(
                                RichText::new("Output:")
                                    .small()
                                    .strong()
                                    .color(t.text_muted),
                            );
                            ui.monospace(
                                self.selected_log_path
                                    .as_ref()
                                    .and_then(|pt| pt.file_name())
                                    .and_then(|s| s.to_str())
                                    .unwrap_or("None"),
                            );
                            ui.separator();
                            ui.label(
                                RichText::new(&self.prewarm_status)
                                    .small()
                                    .color(t.text_placeholder),
                            );
                        });
                    }
                }
            });
    }

    fn render_zed_center_workspace(&mut self, ui: &mut egui::Ui, t: &ZedTokens) {
        egui::CentralPanel::default()
            .frame(editor_frame(t))
            .show(ui, |ui| {
                // Zed Editor Tab Bar with OpenQB vector icons
                ui.horizontal_wrapped(|ui| {
                    for (tab, icon, label, topic) in [
                        (CenterTab::JobEditor, Icon::RouteEditor, format!("{}.gjf", self.job_stem), HelpTopic::RouteSection),
                        (CenterTab::OutputLog, Icon::LogFile, "Output (.log)".into(), HelpTopic::OutputLog),
                        (CenterTab::Results3D, Icon::Graph3D, "3D Results".into(), HelpTopic::Viz3DMolecule),
                        (CenterTab::ConvergencePlot, Icon::Convergence, "Convergence".into(), HelpTopic::ConvergencePlot),
                        (CenterTab::ExportsAndCubes, Icon::Cubes, "Exports & Cubes".into(), HelpTopic::CubeGen),
                        (CenterTab::HardwareBackends, Icon::HardwareGpu, "Hardware & GPU".into(), HelpTopic::CudaBackend),
                    ] {
                        let active = self.center_tab == tab;
                        let resp = zed_tab_button_icon(ui, t, active, icon, &label);
                        self.help.bind(ui, &resp, topic);
                        if resp.clicked() {
                            self.center_tab = tab;
                        }
                    }
                });
                ui.separator();

                match self.center_tab {
                    CenterTab::JobEditor => self.render_job_editor_tab(ui, t),
                    CenterTab::OutputLog => self.render_output_log_tab(ui, t),
                    CenterTab::Results3D => self.viz_3d.ui(ui, &self.results_snapshot, &mut self.help),
                    CenterTab::ConvergencePlot => {
                        if self.scf_trace.is_empty() {
                            ui.label(RichText::new("Run a calculation to observe live SCF total energy convergence (Eh).").color(t.text_muted));
                        } else {
                            let pts: PlotPoints = self
                                .scf_trace
                                .iter()
                                .enumerate()
                                .map(|(idx, &e)| [(idx + 1) as f64, e])
                                .collect();
                            Plot::new("scf_convergence_plot")
                                .x_axis_label("SCF Cycle")
                                .y_axis_label("Total Energy (Eh)")
                                .label_formatter(crate::viz_3d::plot_label_formatter("Cycle", "", "E", "Eh"))
                                .show(ui, |plot_ui| {
                                    plot_ui.line(Line::new("SCF Total Energy", pts));
                                });
                        }
                    }
                    CenterTab::ExportsAndCubes => self.render_exports_tab(ui, t),
                    CenterTab::HardwareBackends => self.render_hardware_tab(ui, t),
                }
            });
    }

    fn render_job_editor_tab(&mut self, ui: &mut egui::Ui, t: &ZedTokens) {
        ui.horizontal_wrapped(|ui| {
            let r_s = ui.selectable_value(
                &mut self.editor_mode,
                EditorViewMode::StructuredRoute,
                "Structured Input",
            );
            self.help.bind(ui, &r_s, HelpTopic::NewJob);
            let r_r = ui.selectable_value(
                &mut self.editor_mode,
                EditorViewMode::RawRouteBuilder,
                "Route Builder & Raw",
            );
            self.help.bind(ui, &r_r, HelpTopic::RouteSection);
            ui.separator();
            ui.checkbox(&mut self.split_raw_preview, "Split Syntax Preview");
            ui.separator();
            let r_cr = ui.button("Check-Route");
            self.help.bind(ui, &r_cr, HelpTopic::CheckRoute);
            if r_cr.clicked() {
                match self.validate_current_deck() {
                    Ok((_, msg)) => self.status_banner = format!("Check-Route OK: {msg}"),
                    Err(e) => self.status_banner = format!("Check-Route Error: {e}"),
                }
            }
        });
        ui.separator();

        let total_w = ui.available_width();
        let left_w = if self.split_raw_preview && total_w > 640.0 {
            total_w * 0.58
        } else {
            total_w
        };

        ui.horizontal_top(|ui| {
            ui.allocate_ui(egui::vec2(left_w, ui.available_height()), |ui| {
                ui.vertical(|ui| {
                    match self.editor_mode {
                        EditorViewMode::StructuredRoute => {
                            ui.horizontal_wrapped(|ui| {
                                let r_add = ui.button("+ Additional Step");
                                self.help.bind(ui, &r_add, HelpTopic::AdditionalSteps);
                                if r_add.clicked() {
                                    self.step_forms.push(JobStepForm {
                                        link0_section: format!("%chk={}.chk", self.job_stem),
                                        route_section: "#P B3LYP/6-31G(d) Freq Geom=AllCheck Guess=Read".into(),
                                        title_section: format!("Step {} Follow-up", self.step_forms.len() + 1),
                                        charge_mult: String::new(),
                                        molecule_spec: String::new(),
                                    });
                                    self.active_step_idx = self.step_forms.len() - 1;
                                    self.sync_gjf_from_step_forms();
                                }
                                for s_idx in 0..self.step_forms.len() {
                                    ui.selectable_value(&mut self.active_step_idx, s_idx, format!("Step {}", s_idx + 1));
                                }
                                if self.step_forms.len() > 1 && ui.small_button("Remove Step").clicked() {
                                    self.step_forms.remove(self.active_step_idx);
                                    self.active_step_idx = self.active_step_idx.min(self.step_forms.len().saturating_sub(1));
                                    self.sync_gjf_from_step_forms();
                                }
                                ui.separator();
                                ui.label("Set-Start:");
                                let max_s = self.step_forms.len().max(1);
                                let r_ss = ui.add(egui::DragValue::new(&mut self.start_step_one_based).range(1..=max_s).prefix("Step "));
                                self.help.bind(ui, &r_ss, HelpTopic::SetStart);
                            });
                            ui.separator();
                            egui::ScrollArea::vertical().id_salt("zed_struct_scroll").show(ui, |ui| {
                                let mut edited = false;
                                if let Some(step) = self.step_forms.get_mut(self.active_step_idx) {
                                    ui.label(RichText::new("% Section (Link 0):").small().color(t.purple));
                                    let r0 = ui.add(egui::TextEdit::multiline(&mut step.link0_section).code_editor().desired_rows(2).desired_width(f32::INFINITY));
                                    self.help.bind(ui, &r0, HelpTopic::Link0Section);
                                    edited |= r0.changed();

                                    ui.label(RichText::new("Route Section (#):").small().color(t.text_accent));
                                    let r1 = ui.add(egui::TextEdit::multiline(&mut step.route_section).code_editor().desired_rows(2).desired_width(f32::INFINITY));
                                    self.help.bind(ui, &r1, HelpTopic::RouteSection);
                                    edited |= r1.changed();

                                    ui.label(RichText::new("Title Section:").small().color(t.status_success));
                                    let r2 = ui.add(egui::TextEdit::singleline(&mut step.title_section).desired_width(f32::INFINITY));
                                    self.help.bind(ui, &r2, HelpTopic::TitleSection);
                                    edited |= r2.changed();

                                    ui.label(RichText::new("Charge & Multiplicity:").small().color(t.status_warning));
                                    let r3 = ui.add(egui::TextEdit::singleline(&mut step.charge_mult).desired_width(140.0));
                                    self.help.bind(ui, &r3, HelpTopic::ChargeMultiplicity);
                                    edited |= r3.changed();

                                    ui.horizontal(|ui| {
                                        ui.label(RichText::new("Molecule Specification (Angstroms or Z-Matrix):").small().color(t.cyan));
                                        if ui.small_button("NewZMat...").clicked() {
                                            self.utilities.tab = UtilityTab::NewZMat;
                                            self.utilities.open = true;
                                        }
                                    });
                                    let r4 = ui.add(egui::TextEdit::multiline(&mut step.molecule_spec).code_editor().desired_rows(12).desired_width(f32::INFINITY));
                                    self.help.bind(ui, &r4, HelpTopic::MoleculeSpec);
                                    edited |= r4.changed();
                                }
                                if edited {
                                    self.sync_gjf_from_step_forms();
                                }
                            });
                        }
                        EditorViewMode::RawRouteBuilder => {
                            egui::ScrollArea::vertical().id_salt("zed_rb_scroll").show(ui, |ui| {
                                egui::Grid::new("zed_route_builder_grid")
                                    .num_columns(2)
                                    .spacing([8.0, 5.0])
                                    .show(ui, |ui| {
                                        ui.label("Job Type:");
                                        let rb_j = egui::ComboBox::from_id_salt("rb_job")
                                            .selected_text(self.route_builder.job_kind)
                                            .show_ui(ui, |ui| {
                                                for j in [
                                                    "SP", "Force", "Opt", "Opt=TS", "Opt=QST2", "Opt=QST3",
                                                    "Scan (Relaxed)", "IRC", "Freq", "Freq (Raman+Anharm)", "Opt Freq",
                                                ] {
                                                    ui.selectable_value(&mut self.route_builder.job_kind, j, j);
                                                }
                                            });
                                        self.help.bind(ui, &rb_j.response, HelpTopic::JobKind);
                                        ui.end_row();

                                        ui.label("Method:");
                                        let rb_m = egui::ComboBox::from_id_salt("rb_method")
                                            .selected_text(self.route_builder.method)
                                            .show_ui(ui, |ui| {
                                                for m in [
                                                    "RHF", "UHF", "ROHF", "SVWN5", "PBE", "BLYP", "B3LYP",
                                                    "PBE0", "TPSS", "M06-2X", "wB97X-D", "MP2", "UMP2",
                                                    "CCSD", "CCSD(T)", "CASSCF(4,4)", "CIS",
                                                    "TD-DFT (TDA)", "TD-DFT (RPA)",
                                                ] {
                                                    ui.selectable_value(&mut self.route_builder.method, m, m);
                                                }
                                            });
                                        self.help.bind(ui, &rb_m.response, HelpTopic::ElectronicMethod);
                                        ui.end_row();

                                        ui.label("Basis Set:");
                                        let rb_b = egui::ComboBox::from_id_salt("rb_basis")
                                            .selected_text(self.route_builder.basis)
                                            .show_ui(ui, |ui| {
                                                for b in [
                                                    "STO-3G", "3-21G", "4-31G", "6-31G", "6-31G(d)",
                                                    "6-31G(d,p)", "6-31+G(d)", "6-311G", "6-311G(d)",
                                                    "6-311G(d,p)", "cc-pVDZ", "aug-cc-pVDZ",
                                                    "def2-SVP", "LANL2DZ", "Gen", "GenECP",
                                                ] {
                                                    ui.selectable_value(&mut self.route_builder.basis, b, b);
                                                }
                                            });
                                        self.help.bind(ui, &rb_b.response, HelpTopic::BasisSet);
                                        ui.end_row();

                                        ui.label("Opt Algorithm:");
                                        let rb_opt = egui::ComboBox::from_id_salt("rb_opt_alg")
                                            .selected_text(self.route_builder.opt_algorithm)
                                            .show_ui(ui, |ui| {
                                                for alg in ["TrustRadius BFGS", "ML-Kriging BFGS (Opt=ML)"] {
                                                    ui.selectable_value(&mut self.route_builder.opt_algorithm, alg, alg);
                                                }
                                            });
                                        self.help.bind(ui, &rb_opt.response, HelpTopic::OptAlgorithmMl);
                                        ui.end_row();

                                        ui.label("Solvation:");
                                        ui.horizontal(|ui| {
                                            let rb_s = egui::ComboBox::from_id_salt("rb_solv")
                                                .selected_text(self.route_builder.solvation)
                                                .show_ui(ui, |ui| {
                                                    for s in ["None", "CPCM", "IEFPCM", "COSMO", "SMD"] {
                                                        ui.selectable_value(&mut self.route_builder.solvation, s, s);
                                                    }
                                                });
                                            self.help.bind(ui, &rb_s.response, HelpTopic::SolvationScrf);
                                            if self.route_builder.solvation != "None" {
                                                egui::ComboBox::from_id_salt("rb_solvent")
                                                    .selected_text(self.route_builder.solvent)
                                                    .show_ui(ui, |ui| {
                                                        for sv in ["Water", "DMSO", "Methanol", "Ethanol", "Acetonitrile", "Chloroform", "Toluene", "CCl4", "Fluorobenzene"] {
                                                            ui.selectable_value(&mut self.route_builder.solvent, sv, sv);
                                                        }
                                                    });
                                            }
                                        });
                                        ui.end_row();

                                        ui.label("Options:");
                                        ui.horizontal_wrapped(|ui| {
                                            let sdftd3_found =
                                                dispersion::probe_sdftd3().is_some();
                                            if !sdftd3_found {
                                                self.route_builder.dispersion_d3bj = false;
                                            }
                                            let r_d3 = ui
                                                .add_enabled(
                                                    sdftd3_found,
                                                    egui::Checkbox::new(
                                                        &mut self.route_builder.dispersion_d3bj,
                                                        "D3(BJ)",
                                                    ),
                                                )
                                                .on_hover_text(if sdftd3_found {
                                                    "Empirical D3(BJ) dispersion via optional runtime s-dftd3 (no ATM term)"
                                                } else {
                                                    "s-dftd3 library not found. Install via conda-forge simple-dftd3 or set OPENQC_DFTD3_LIB."
                                                });
                                            self.help.bind(ui, &r_d3, HelpTopic::DispersionD3BJ);
                                            let r_tight = ui.checkbox(&mut self.route_builder.scf_tight, "SCF=Tight");
                                            self.help.bind(ui, &r_tight, HelpTopic::ScfTight);
                                            let nmr_allowed = matches!(self.route_builder.method, "RHF" | "HF");
                                            if !nmr_allowed {
                                                self.route_builder.nmr = false;
                                            }
                                            let r_nmr = ui
                                                .add_enabled(nmr_allowed, egui::Checkbox::new(&mut self.route_builder.nmr, "NMR"))
                                                .on_hover_text(if nmr_allowed {
                                                    "HF NMR uses common gauge origin, not GIAO (EXPERIMENTAL)"
                                                } else {
                                                    "NMR is only supported for RHF in this release; DFT NMR is not yet implemented"
                                                });
                                            self.help.bind(ui, &r_nmr, HelpTopic::NmrAndPopulation);
                                            let r_ch = ui.checkbox(&mut self.route_builder.pop_chelpg, "Pop=CHELPG");
                                            self.help.bind(ui, &r_ch, HelpTopic::NmrAndPopulation);
                                            let r_nbo = ui.checkbox(&mut self.route_builder.pop_nbo, "Pop=NBO");
                                            self.help.bind(ui, &r_nbo, HelpTopic::NmrAndPopulation);
                                            let r_grid = egui::ComboBox::from_id_salt("rb_grid")
                                                .selected_text(self.route_builder.grid)
                                                .show_ui(ui, |ui| {
                                                    for g in ["UltraFine", "Fine", "Medium", "Coarse"] {
                                                        ui.selectable_value(&mut self.route_builder.grid, g, g);
                                                    }
                                                });
                                            self.help.bind(ui, &r_grid.response, HelpTopic::DftGrid);
                                        });
                                        ui.end_row();

                                        ui.label("Backend:");
                                        let rb_bk = egui::ComboBox::from_id_salt("rb_backend")
                                            .selected_text(self.effective_backend_name())
                                            .show_ui(ui, |ui| {
                                                for bk in ["cuda-required", "cuda", "auto", "cpu"] {
                                                    if ui.selectable_value(&mut self.selected_backend, bk, bk).clicked() {
                                                        self.preferences.gpu_mandatory = bk == "cuda-required";
                                                    }
                                                }
                                            });
                                        self.help.bind(ui, &rb_bk.response, HelpTopic::CudaBackend);
                                        ui.end_row();
                                    });

                                ui.horizontal(|ui| {
                                    if ui.button("Apply Route Settings to .gjf").clicked() {
                                        self.gjf_text = self.route_builder.apply_to_gjf(&self.gjf_text);
                                        self.sync_step_forms_from_gjf();
                                    }
                                    if let Ok(deck) = input_parser::parse_gjf(&self.gjf_text)
                                        && let Some(banner) = input_parser::format_experimental_banner(&deck)
                                    {
                                        ui.colored_label(
                                            egui::Color32::from_rgb(235, 179, 71),
                                            "EXPERIMENTAL",
                                        )
                                        .on_hover_text(banner);
                                    }
                                });
                                ui.separator();
                                if ui
                                    .add(egui::TextEdit::multiline(&mut self.gjf_text).code_editor().desired_rows(16).desired_width(f32::INFINITY))
                                    .changed()
                                {
                                    self.sync_step_forms_from_gjf();
                                }
                            });
                        }
                    }
                });
            });

            if self.split_raw_preview && total_w > 640.0 {
                ui.separator();
                ui.vertical(|ui| {
                    zed_dock_header(ui, t, "Live .gjf Syntax Preview");
                    egui::ScrollArea::vertical().id_salt("zed_gjf_preview_scroll").show(ui, |ui| {
                        for (idx, line) in self.gjf_text.lines().enumerate() {
                            ui.horizontal(|ui| {
                                ui.label(RichText::new(format!("{:>3}", idx + 1)).monospace().small().color(t.text_placeholder));
                                ui.label(RichText::new(line).monospace().color(gjf_line_color(line, t)));
                            });
                        }
                    });
                });
            }
        });
    }

    fn render_output_log_tab(&mut self, ui: &mut egui::Ui, t: &ZedTokens) {
        if !self.preferences.show_output_pane {
            ui.label("Processing Output panel hidden in View menu.");
            return;
        }
        ui.horizontal(|ui| {
            let (ir, _) = ui.allocate_exact_size(egui::vec2(14.0, 14.0), egui::Sense::hover());
            paint_icon(ui.painter(), ir, Icon::QuickGo, t.text_muted);
            ui.label("Find:");
            let r_find = ui.text_edit_singleline(&mut self.search_query);
            self.help.bind(ui, &r_find, HelpTopic::FindOutput);
            if ui.small_button("Clear").clicked() {
                self.search_query.clear();
            }
            if let Some(ref log_path) = self.selected_log_path {
                self.log_index.sync_file(log_path);
                if ui.small_button("Copy all").clicked() {
                    let all = self.log_index.read_all_text();
                    if !all.is_empty() {
                        ui.ctx().copy_text(all);
                        self.status_banner = "Copied full log file to clipboard.".into();
                    }
                }
                if ui.small_button("Open log file").clicked() {
                    open_path_in_os(log_path);
                }
            }
        });
        let q = self.search_query.trim().to_ascii_lowercase();
        let font_size = self.preferences.log_font_size;
        let row_height = (font_size + 4.0).max(16.0);

        if self.selected_log_path.as_ref().is_some_and(|p| p.exists())
            && self.log_index.total_lines() > 0
        {
            if !q.is_empty() {
                self.log_index.search_whole_file(&q);
                let match_count = self.log_index.find_matches.len();
                ui.horizontal(|ui| {
                    ui.label(
                        RichText::new(format!("{match_count} match(es) across full file"))
                            .small()
                            .color(t.text_muted),
                    );
                });
                let matches = self.log_index.find_matches.clone();
                egui::ScrollArea::vertical()
                    .id_salt("zed_output_scroll_find")
                    .auto_shrink([false, false])
                    .show_rows(ui, row_height, matches.len(), |ui, row_range| {
                        for idx in row_range {
                            let line_no = matches[idx];
                            if let Some(line) = self
                                .log_index
                                .read_line_range(line_no, line_no + 1)
                                .into_iter()
                                .next()
                            {
                                ui.label(
                                    RichText::new(format!("{:>6}: {line}", line_no + 1))
                                        .monospace()
                                        .size(font_size)
                                        .color(t.text_accent),
                                );
                            }
                        }
                    });
            } else {
                let total = self.log_index.total_lines();
                egui::ScrollArea::vertical()
                    .id_salt("zed_output_scroll")
                    .auto_shrink([false, false])
                    .stick_to_bottom(self.preferences.auto_scroll && self.active_job_id.is_some())
                    .show_rows(ui, row_height, total, |ui, row_range| {
                        let lines = self
                            .log_index
                            .read_line_range(row_range.start, row_range.end);
                        for line in &lines {
                            ui.label(
                                RichText::new(line)
                                    .monospace()
                                    .size(font_size)
                                    .color(log_line_color(line, t)),
                            );
                        }
                    });
            }
        } else {
            egui::ScrollArea::both()
                .id_salt("zed_output_scroll_fallback")
                .stick_to_bottom(self.preferences.auto_scroll && self.active_job_id.is_some())
                .show(ui, |ui| {
                    for line in &self.live_output_lines {
                        if q.is_empty() || line.to_ascii_lowercase().contains(&q) {
                            ui.label(
                                RichText::new(line)
                                    .monospace()
                                    .size(font_size)
                                    .color(log_line_color(line, t)),
                            );
                        }
                    }
                });
        }
    }

    fn render_exports_tab(&mut self, ui: &mut egui::Ui, t: &ZedTokens) {
        ui.heading("Checkpoint, Formatted Checkpoint & Volumetric Cube Utility");
        ui.label(
            RichText::new(format!(
                "Active .log:  {}",
                self.selected_log_path
                    .as_ref()
                    .map_or_else(|| "None".into(), |pt| pt.display().to_string())
            ))
            .monospace()
            .small()
            .color(t.text_muted),
        );
        ui.label(
            RichText::new(format!(
                "Active .fchk: {}",
                self.selected_fchk_path
                    .as_ref()
                    .map_or_else(|| "None".into(), |pt| pt.display().to_string())
            ))
            .monospace()
            .small()
            .color(t.text_muted),
        );
        ui.label(
            RichText::new(format!(
                "Active .ochk: {}",
                self.selected_checkpoint_path
                    .as_ref()
                    .map_or_else(|| "None".into(), |pt| pt.display().to_string())
            ))
            .monospace()
            .small()
            .color(t.text_muted),
        );
        ui.horizontal(|ui| {
            if ui.button("Browse Existing .ochk...").clicked()
                && let Some(pt) = rfd::FileDialog::new()
                    .add_filter("OpenQC Checkpoint", &["ochk"])
                    .pick_file()
            {
                self.selected_checkpoint_path = Some(pt);
            }
            if zed_icon_pill(ui, t, false, Icon::Utilities, "Open Utilities Workbench...").clicked()
            {
                self.utilities.tab = UtilityTab::CubeGen;
                self.utilities.open = true;
            }
        });
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            ui.label("Scalar Field:");
            for (idx, lbl) in [
                (0, "Total Density"),
                (1, "Spin Density"),
                (2, "Electrostatic Potential (ESP)"),
                (3, "HOMO"),
                (4, "LUMO"),
                (5, "MO #"),
            ] {
                ui.selectable_value(&mut self.cube_kind_idx, idx, lbl);
            }
            if self.cube_kind_idx == 5 {
                ui.add(egui::DragValue::new(&mut self.cube_mo_index).range(1..=9999));
            }
        });
        ui.horizontal_wrapped(|ui| {
            ui.label("Grid Resolution:");
            ui.selectable_value(
                &mut self.cube_grid,
                CubeGridQuality::Coarse,
                "Coarse (0.35 a0)",
            );
            ui.selectable_value(
                &mut self.cube_grid,
                CubeGridQuality::Medium,
                "Medium (0.20 a0)",
            );
            ui.selectable_value(&mut self.cube_grid, CubeGridQuality::Fine, "Fine (0.12 a0)");
        });
        ui.horizontal(|ui| {
            let enabled = self
                .selected_checkpoint_path
                .as_ref()
                .is_some_and(|pt| pt.exists());
            if ui
                .add_enabled(enabled, egui::Button::new("Render in 3D Isosurface"))
                .clicked()
                && let Some(chk_path) = &self.selected_checkpoint_path
                && let Ok(chk) = NativeCheckpoint::load_from_file(chk_path)
            {
                let kind = match self.cube_kind_idx {
                    0 => CubeKind::Density,
                    1 => CubeKind::SpinDensity,
                    2 => CubeKind::PotentialScf,
                    3 => CubeKind::MolecularOrbital(chk.rhf.n_occ.saturating_sub(1)),
                    4 => CubeKind::MolecularOrbital(chk.rhf.n_occ),
                    _ => CubeKind::MolecularOrbital(self.cube_mo_index.saturating_sub(1)),
                };
                match evaluate_cube_data_with_spin(
                    &chk.molecule,
                    &chk.basis,
                    &chk.rhf,
                    chk.spin_density_matrix.as_deref(),
                    kind,
                    self.cube_grid,
                ) {
                    Ok(cube) => {
                        let st = cube.stats();
                        self.cube_status = format!(
                            "Rendered {} ({:?}, integral={:.5})",
                            cube.comment2, st.dims, st.integral
                        );
                        self.results_snapshot.active_cube = Some(cube);
                        self.viz_3d.mode = VizMode::VolumetricIsosurface3D;
                        self.center_tab = CenterTab::Results3D;
                    }
                    Err(e) => self.cube_status = format!("Cube error: {e}"),
                }
            }

            if ui
                .add_enabled(enabled, egui::Button::new("Save .cub File..."))
                .clicked()
                && let Some(chk_path) = &self.selected_checkpoint_path
                && let Ok(chk) = NativeCheckpoint::load_from_file(chk_path)
            {
                let kind = match self.cube_kind_idx {
                    0 => CubeKind::Density,
                    1 => CubeKind::SpinDensity,
                    2 => CubeKind::PotentialScf,
                    3 => CubeKind::MolecularOrbital(chk.rhf.n_occ.saturating_sub(1)),
                    4 => CubeKind::MolecularOrbital(chk.rhf.n_occ),
                    _ => CubeKind::MolecularOrbital(self.cube_mo_index.saturating_sub(1)),
                };
                let default_name = format!("{}_prop.cub", self.job_stem);
                if let Some(out) = rfd::FileDialog::new()
                    .set_file_name(default_name)
                    .save_file()
                {
                    match evaluate_cube_data_with_spin(
                        &chk.molecule,
                        &chk.basis,
                        &chk.rhf,
                        chk.spin_density_matrix.as_deref(),
                        kind,
                        self.cube_grid,
                    ) {
                        Ok(cube) => {
                            let st = cube.stats();
                            let _ = cube.to_file(&out);
                            self.cube_status = format!(
                                "Wrote {} ({:?}, integral={:.6})",
                                out.display(),
                                st.dims,
                                st.integral
                            );
                            self.results_snapshot.active_cube = Some(cube);
                        }
                        Err(e) => self.cube_status = format!("Cube error: {e}"),
                    }
                }
            }
        });
        if !self.cube_status.is_empty() {
            ui.label(RichText::new(&self.cube_status).color(t.cyan));
        }
    }

    fn render_hardware_tab(&mut self, ui: &mut egui::Ui, t: &ZedTokens) {
        ui.heading("Detected Compute Hardware & GPU Telemetry");
        for cap in &self.capabilities {
            card_frame(t).show(ui, |ui| {
                ui.monospace(format!(
                    "{:?}: {} | Threads: {} | FP64: {} | VRAM(MiB): {}",
                    cap.backend,
                    cap.device_name,
                    cap.logical_threads,
                    cap.supports_fp64,
                    cap.vram_bytes
                        .map_or_else(|| "N/A".into(), |b| (b / (1024 * 1024)).to_string())
                ));
            });
        }
        ui.separator();
        if let Some(tel) = &self.last_gpu_telemetry {
            ui.strong("Latest Job CUDA GPU Execution Telemetry:");
            ui.monospace(format!(
                "Device: {} | Kernels: {} | DGEMM calls: {} | HtoD: {:.2} MiB | DtoH: {:.2} MiB | Active GPU Time: {:.2} ms",
                tel.device_name,
                tel.kernel_launches,
                tel.dgemm_calls,
                (tel.bytes_htod as f64) / (1024.0 * 1024.0),
                (tel.bytes_dtoh as f64) / (1024.0 * 1024.0),
                tel.gpu_compute_ms
            ));
        }
        ui.separator();
        let r_bench = ui.button("Run 512x512 FP64 CPU vs CUDA DGEMM Benchmark");
        self.help.bind(ui, &r_bench, HelpTopic::GpuBenchmark);
        if r_bench.clicked() {
            self.run_inline_benchmark();
        }
        for line in &self.benchmark_report {
            ui.monospace(line);
        }
    }
}

fn open_path_in_os(path: &std::path::Path) {
    #[cfg(target_os = "windows")]
    {
        let _ = std::process::Command::new("cmd")
            .args(["/C", "start", "", &path.to_string_lossy()])
            .spawn();
    }
    #[cfg(target_os = "macos")]
    {
        let _ = std::process::Command::new("open").arg(path).spawn();
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        let _ = std::process::Command::new("xdg-open").arg(path).spawn();
    }
}

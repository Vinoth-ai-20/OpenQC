//! Zed-style fuzzy Command Palette (`Ctrl+Shift+P` / `Ctrl+P`) for OpenQC.

use eframe::egui::{self, Align2, CornerRadius, Key, Margin, RichText, Stroke};

use crate::presets::SAMPLE_DECKS;
use crate::utilities::UtilityTab;
use crate::zed_theme::ZedTokens;

#[derive(Debug, Clone)]
pub enum PaletteCommand {
    NewJob,
    OpenJob,
    SaveJob,
    RunJob,
    PauseJob,
    PauseNextLink,
    ResumeJob,
    KillJob,
    AddToBatch,
    CheckRoute,
    ToggleTheme,
    ToggleLeftDock,
    ToggleRightDock,
    ToggleBottomDock,
    FocusJobEditor,
    FocusOutputLog,
    FocusResults3D,
    FocusConvergence,
    FocusExports,
    FocusBackends,
    OpenUtility(UtilityTab),
    OpenPreferences,
    OpenTutorials,
    OpenWorkbench,
    RunGpuBenchmark,
    LoadSample(usize),
}

struct PaletteItem {
    category: &'static str,
    label: String,
    shortcut: &'static str,
    cmd: PaletteCommand,
}

#[derive(Default)]
pub struct CommandPaletteState {
    pub open: bool,
    pub query: String,
    pub selected_idx: usize,
    focus_input: bool,
}

impl CommandPaletteState {
    pub fn open_palette(&mut self) {
        self.open = true;
        self.query.clear();
        self.selected_idx = 0;
        self.focus_input = true;
    }

    pub fn show(&mut self, ctx: &egui::Context, p: &ZedTokens) -> Option<PaletteCommand> {
        if !self.open {
            return None;
        }

        if ctx.input(|i| i.key_pressed(Key::Escape)) {
            self.open = false;
            return None;
        }

        let mut items = vec![
            PaletteItem {
                category: "Process",
                label: "Begin Processing (Run Calculation)".into(),
                shortcut: "Ctrl+R",
                cmd: PaletteCommand::RunJob,
            },
            PaletteItem {
                category: "Process",
                label: "Add Current Job to Batch Queue".into(),
                shortcut: "",
                cmd: PaletteCommand::AddToBatch,
            },
            PaletteItem {
                category: "Process",
                label: "Check-Route: Validate Current Deck".into(),
                shortcut: "",
                cmd: PaletteCommand::CheckRoute,
            },
            PaletteItem {
                category: "Process",
                label: "Pause Active Calculation".into(),
                shortcut: "",
                cmd: PaletteCommand::PauseJob,
            },
            PaletteItem {
                category: "Process",
                label: "Pause @Next Link".into(),
                shortcut: "",
                cmd: PaletteCommand::PauseNextLink,
            },
            PaletteItem {
                category: "Process",
                label: "Resume Paused Calculation".into(),
                shortcut: "",
                cmd: PaletteCommand::ResumeJob,
            },
            PaletteItem {
                category: "Process",
                label: "Kill Active Job".into(),
                shortcut: "Ctrl+K",
                cmd: PaletteCommand::KillJob,
            },
            PaletteItem {
                category: "File",
                label: "New Blank Job (.gjf)".into(),
                shortcut: "Ctrl+N",
                cmd: PaletteCommand::NewJob,
            },
            PaletteItem {
                category: "File",
                label: "Open .gjf / .bcf File...".into(),
                shortcut: "Ctrl+O",
                cmd: PaletteCommand::OpenJob,
            },
            PaletteItem {
                category: "File",
                label: "Save Current .gjf...".into(),
                shortcut: "",
                cmd: PaletteCommand::SaveJob,
            },
            PaletteItem {
                category: "File",
                label: "Preferences".into(),
                shortcut: "Ctrl+P",
                cmd: PaletteCommand::OpenPreferences,
            },
            PaletteItem {
                category: "View",
                label: "Cycle Theme (One Dark / One Light / Nord / Dracula / Gruvbox / Solarized)"
                    .into(),
                shortcut: "",
                cmd: PaletteCommand::ToggleTheme,
            },
            PaletteItem {
                category: "View",
                label: "Toggle Left Dock (Explorer & Batch)".into(),
                shortcut: "Ctrl+B",
                cmd: PaletteCommand::ToggleLeftDock,
            },
            PaletteItem {
                category: "View",
                label: "Toggle Bottom Dock (Diagnostics & Progress)".into(),
                shortcut: "Ctrl+J",
                cmd: PaletteCommand::ToggleBottomDock,
            },
            PaletteItem {
                category: "View",
                label: "Toggle Right Dock (Inspector & Tutorials)".into(),
                shortcut: "Ctrl+\\",
                cmd: PaletteCommand::ToggleRightDock,
            },
            PaletteItem {
                category: "Tab",
                label: "Go to Job Editor & Route Builder".into(),
                shortcut: "",
                cmd: PaletteCommand::FocusJobEditor,
            },
            PaletteItem {
                category: "Tab",
                label: "Go to Processing Output (.log)".into(),
                shortcut: "",
                cmd: PaletteCommand::FocusOutputLog,
            },
            PaletteItem {
                category: "Tab",
                label: "Go to 3D Results Visualizer".into(),
                shortcut: "",
                cmd: PaletteCommand::FocusResults3D,
            },
            PaletteItem {
                category: "Tab",
                label: "Go to SCF Convergence Plot".into(),
                shortcut: "",
                cmd: PaletteCommand::FocusConvergence,
            },
            PaletteItem {
                category: "Tab",
                label: "Go to Exports & Volumetric Cubes".into(),
                shortcut: "",
                cmd: PaletteCommand::FocusExports,
            },
            PaletteItem {
                category: "Tab",
                label: "Go to Hardware & GPU Telemetry".into(),
                shortcut: "",
                cmd: PaletteCommand::FocusBackends,
            },
            PaletteItem {
                category: "Utility",
                label: "NewZMat (Z-Matrix / XYZ / PDB Converter)".into(),
                shortcut: "",
                cmd: PaletteCommand::OpenUtility(UtilityTab::NewZMat),
            },
            PaletteItem {
                category: "Utility",
                label: "CubeGen (Density / ESP / MO Cube)".into(),
                shortcut: "",
                cmd: PaletteCommand::OpenUtility(UtilityTab::CubeGen),
            },
            PaletteItem {
                category: "Utility",
                label: "CubMan (Cube Math & Difference)".into(),
                shortcut: "",
                cmd: PaletteCommand::OpenUtility(UtilityTab::CubMan),
            },
            PaletteItem {
                category: "Utility",
                label: "FreqChk (Thermochemistry & Isotopes)".into(),
                shortcut: "",
                cmd: PaletteCommand::OpenUtility(UtilityTab::FreqChk),
            },
            PaletteItem {
                category: "Utility",
                label: "FormChk / UnFchk / ChkChk / C8609".into(),
                shortcut: "",
                cmd: PaletteCommand::OpenUtility(UtilityTab::Checkpoints),
            },
            PaletteItem {
                category: "GPU",
                label: "Run 512x512 FP64 CPU vs CUDA Benchmark".into(),
                shortcut: "",
                cmd: PaletteCommand::RunGpuBenchmark,
            },
            PaletteItem {
                category: "External",
                label: "Launch Molecular-Workbench 3D Viewer".into(),
                shortcut: "",
                cmd: PaletteCommand::OpenWorkbench,
            },
            PaletteItem {
                category: "Help",
                label: "Open Interactive Tutorials & Reference".into(),
                shortcut: "F1",
                cmd: PaletteCommand::OpenTutorials,
            },
        ];

        for (idx, sample) in SAMPLE_DECKS.iter().enumerate() {
            items.push(PaletteItem {
                category: "Sample",
                label: format!("Load Sample: {}", sample.label),
                shortcut: "",
                cmd: PaletteCommand::LoadSample(idx),
            });
        }

        let q = self.query.trim().to_ascii_lowercase();
        let filtered: Vec<&PaletteItem> = items
            .iter()
            .filter(|it| {
                q.is_empty()
                    || it.label.to_ascii_lowercase().contains(&q)
                    || it.category.to_ascii_lowercase().contains(&q)
            })
            .collect();

        if self.selected_idx >= filtered.len() && !filtered.is_empty() {
            self.selected_idx = filtered.len() - 1;
        }
        if ctx.input(|i| i.key_pressed(Key::ArrowDown)) && !filtered.is_empty() {
            self.selected_idx = (self.selected_idx + 1) % filtered.len();
        }
        if ctx.input(|i| i.key_pressed(Key::ArrowUp)) && !filtered.is_empty() {
            self.selected_idx = self
                .selected_idx
                .checked_sub(1)
                .unwrap_or(filtered.len() - 1);
        }

        let mut chosen: Option<PaletteCommand> = None;
        if ctx.input(|i| i.key_pressed(Key::Enter))
            && let Some(item) = filtered.get(self.selected_idx)
        {
            chosen = Some(item.cmd.clone());
            self.open = false;
            return chosen;
        }

        egui::Window::new("Command Palette")
            .title_bar(false)
            .collapsible(false)
            .resizable(false)
            .anchor(Align2::CENTER_TOP, egui::vec2(0.0, 56.0))
            .fixed_size(egui::vec2(560.0, 380.0))
            .frame(
                egui::Frame::new()
                    .fill(p.elevated_surface_bg)
                    .stroke(Stroke::new(1.0, p.border))
                    .corner_radius(CornerRadius::same(8))
                    .inner_margin(Margin::same(10)),
            )
            .show(ctx, |ui| {
                let edit = ui.add(
                    egui::TextEdit::singleline(&mut self.query)
                        .hint_text("Type a command, utility, or sample deck...")
                        .desired_width(f32::INFINITY)
                        .font(egui::FontId::proportional(14.0)),
                );
                if self.focus_input {
                    edit.request_focus();
                    self.focus_input = false;
                }
                if edit.changed() {
                    self.selected_idx = 0;
                }
                ui.separator();

                egui::ScrollArea::vertical()
                    .id_salt("zed_cmd_palette_scroll")
                    .max_height(315.0)
                    .show(ui, |ui| {
                        for (idx, item) in filtered.iter().enumerate() {
                            let is_sel = idx == self.selected_idx;
                            let bg = if is_sel {
                                p.border_selected
                            } else {
                                egui::Color32::TRANSPARENT
                            };
                            let resp = egui::Frame::new()
                                .fill(bg)
                                .corner_radius(CornerRadius::same(4))
                                .inner_margin(Margin::symmetric(8, 5))
                                .show(ui, |ui| {
                                    ui.horizontal(|ui| {
                                        ui.label(
                                            RichText::new(format!("[{}]", item.category))
                                                .small()
                                                .strong()
                                                .color(p.text_accent),
                                        );
                                        ui.label(RichText::new(&item.label).color(p.text));
                                        ui.with_layout(
                                            egui::Layout::right_to_left(egui::Align::Center),
                                            |ui| {
                                                if !item.shortcut.is_empty() {
                                                    ui.label(
                                                        RichText::new(item.shortcut)
                                                            .small()
                                                            .monospace()
                                                            .color(p.text_placeholder),
                                                    );
                                                }
                                            },
                                        );
                                    });
                                })
                                .response
                                .interact(egui::Sense::click());
                            if resp.hovered() {
                                self.selected_idx = idx;
                            }
                            if resp.clicked() {
                                chosen = Some(item.cmd.clone());
                                self.open = false;
                            }
                        }
                        if filtered.is_empty() {
                            ui.label(RichText::new("No matching commands.").color(p.text_muted));
                        }
                    });
            });

        chosen
    }
}

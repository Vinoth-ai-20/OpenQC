//! Zed-inspired design language (`Zed One Dark` & `Zed One Light`) for OpenQC.
//! Provides flat hairline borders, muted slate surfaces, crisp typography,
//! semantic status tokens, and syntax highlighting for `.gjf` & `.log` streams.

use eframe::egui::{self, Color32, CornerRadius, Margin, RichText, Stroke};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ZedThemeMode {
    OneDark,
    OneLight,
}

impl ZedThemeMode {
    pub fn label(self) -> &'static str {
        match self {
            Self::OneDark => "Zed One Dark",
            Self::OneLight => "Zed One Light",
        }
    }

    pub fn toggle(self) -> Self {
        match self {
            Self::OneDark => Self::OneLight,
            Self::OneLight => Self::OneDark,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ZedPalette {
    pub mode: ZedThemeMode,
    pub bg_app: Color32,
    pub bg_surface: Color32,
    pub bg_editor: Color32,
    pub bg_elevated: Color32,
    pub bg_hover: Color32,
    pub bg_selection: Color32,
    pub border_subtle: Color32,
    pub border_strong: Color32,
    pub border_focus: Color32,
    pub text_primary: Color32,
    pub text_muted: Color32,
    pub text_dim: Color32,
    pub accent_blue: Color32,
    pub accent_indigo: Color32,
    pub green: Color32,
    pub amber: Color32,
    pub red: Color32,
    pub purple: Color32,
    pub cyan: Color32,
}

impl ZedPalette {
    pub fn from_mode(mode: ZedThemeMode) -> Self {
        match mode {
            ZedThemeMode::OneDark => Self {
                mode,
                bg_app: Color32::from_rgb(30, 32, 38),        // #1e2026 titlebar/status
                bg_surface: Color32::from_rgb(35, 38, 46),    // #23262e docks/tabbar
                bg_editor: Color32::from_rgb(40, 44, 52),     // #282c34 One Dark canvas
                bg_elevated: Color32::from_rgb(47, 52, 63),   // #2f343f popovers/palette
                bg_hover: Color32::from_rgb(54, 60, 72),      // #363c48 hover
                bg_selection: Color32::from_rgb(56, 72, 102), // #384866 selection
                border_subtle: Color32::from_rgb(50, 56, 68), // #323844 hairline
                border_strong: Color32::from_rgb(66, 74, 90), // #424a5a
                border_focus: Color32::from_rgb(97, 175, 239),
                text_primary: Color32::from_rgb(220, 224, 229),
                text_muted: Color32::from_rgb(142, 150, 164),
                text_dim: Color32::from_rgb(92, 99, 112),
                accent_blue: Color32::from_rgb(97, 175, 239),   // #61afef
                accent_indigo: Color32::from_rgb(116, 143, 252), // #748ffc
                green: Color32::from_rgb(152, 195, 121),        // #98c379
                amber: Color32::from_rgb(229, 192, 123),        // #e5c07b
                red: Color32::from_rgb(224, 108, 117),          // #e06c75
                purple: Color32::from_rgb(198, 120, 221),       // #c678dd
                cyan: Color32::from_rgb(86, 182, 194),          // #56b6c2
            },
            ZedThemeMode::OneLight => Self {
                mode,
                bg_app: Color32::from_rgb(233, 235, 239),
                bg_surface: Color32::from_rgb(242, 243, 246),
                bg_editor: Color32::from_rgb(250, 250, 252),
                bg_elevated: Color32::from_rgb(255, 255, 255),
                bg_hover: Color32::from_rgb(224, 228, 235),
                bg_selection: Color32::from_rgb(203, 222, 248),
                border_subtle: Color32::from_rgb(214, 218, 224),
                border_strong: Color32::from_rgb(184, 190, 200),
                border_focus: Color32::from_rgb(9, 105, 218),
                text_primary: Color32::from_rgb(36, 41, 47),
                text_muted: Color32::from_rgb(94, 102, 114),
                text_dim: Color32::from_rgb(140, 148, 160),
                accent_blue: Color32::from_rgb(9, 105, 218),
                accent_indigo: Color32::from_rgb(66, 99, 235),
                green: Color32::from_rgb(26, 127, 55),
                amber: Color32::from_rgb(154, 103, 0),
                red: Color32::from_rgb(207, 34, 46),
                purple: Color32::from_rgb(130, 80, 223),
                cyan: Color32::from_rgb(14, 116, 144),
            },
        }
    }
}

pub fn apply_zed_visuals(ctx: &egui::Context, p: &ZedPalette) {
    let mut visuals = match p.mode {
        ZedThemeMode::OneDark => egui::Visuals::dark(),
        ZedThemeMode::OneLight => egui::Visuals::light(),
    };
    visuals.window_fill = p.bg_elevated;
    visuals.panel_fill = p.bg_surface;
    visuals.extreme_bg_color = p.bg_editor;
    visuals.faint_bg_color = p.bg_app;
    visuals.code_bg_color = p.bg_editor;
    visuals.override_text_color = Some(p.text_primary);
    visuals.hyperlink_color = p.accent_blue;
    visuals.warn_fg_color = p.amber;
    visuals.error_fg_color = p.red;

    visuals.window_stroke = Stroke::new(1.0, p.border_strong);
    visuals.window_corner_radius = CornerRadius::same(6);
    visuals.window_shadow = egui::Shadow::NONE;
    visuals.popup_shadow = egui::Shadow::NONE;

    visuals.selection.bg_fill = p.bg_selection;
    visuals.selection.stroke = Stroke::new(1.0, p.border_focus);

    visuals.widgets.noninteractive.bg_fill = p.bg_surface;
    visuals.widgets.noninteractive.weak_bg_fill = p.bg_app;
    visuals.widgets.noninteractive.bg_stroke = Stroke::new(1.0, p.border_subtle);
    visuals.widgets.noninteractive.fg_stroke = Stroke::new(1.0, p.text_primary);
    visuals.widgets.noninteractive.corner_radius = CornerRadius::same(4);

    visuals.widgets.inactive.bg_fill = p.bg_elevated;
    visuals.widgets.inactive.weak_bg_fill = p.bg_surface;
    visuals.widgets.inactive.bg_stroke = Stroke::new(1.0, p.border_subtle);
    visuals.widgets.inactive.fg_stroke = Stroke::new(1.0, p.text_primary);
    visuals.widgets.inactive.corner_radius = CornerRadius::same(4);

    visuals.widgets.hovered.bg_fill = p.bg_hover;
    visuals.widgets.hovered.weak_bg_fill = p.bg_hover;
    visuals.widgets.hovered.bg_stroke = Stroke::new(1.0, p.border_strong);
    visuals.widgets.hovered.fg_stroke = Stroke::new(1.0, p.text_primary);
    visuals.widgets.hovered.corner_radius = CornerRadius::same(4);

    visuals.widgets.active.bg_fill = p.bg_selection;
    visuals.widgets.active.weak_bg_fill = p.bg_selection;
    visuals.widgets.active.bg_stroke = Stroke::new(1.0, p.border_focus);
    visuals.widgets.active.fg_stroke = Stroke::new(1.0, p.text_primary);
    visuals.widgets.active.corner_radius = CornerRadius::same(4);

    ctx.set_visuals(visuals);

    ctx.all_styles_mut(|style| {
        style.spacing.item_spacing = egui::vec2(6.0, 5.0);
        style.spacing.button_padding = egui::vec2(8.0, 4.0);
        style.spacing.window_margin = Margin::same(10);
    });
}

pub fn titlebar_frame(p: &ZedPalette) -> egui::Frame {
    egui::Frame::new()
        .fill(p.bg_app)
        .stroke(Stroke::new(1.0, p.border_subtle))
        .inner_margin(Margin::symmetric(10, 5))
}

pub fn dock_frame(p: &ZedPalette) -> egui::Frame {
    egui::Frame::new()
        .fill(p.bg_surface)
        .stroke(Stroke::new(1.0, p.border_subtle))
        .inner_margin(Margin::same(8))
}

pub fn editor_frame(p: &ZedPalette) -> egui::Frame {
    egui::Frame::new()
        .fill(p.bg_editor)
        .inner_margin(Margin::same(8))
}

pub fn card_frame(p: &ZedPalette) -> egui::Frame {
    egui::Frame::new()
        .fill(p.bg_elevated)
        .stroke(Stroke::new(1.0, p.border_subtle))
        .corner_radius(CornerRadius::same(5))
        .inner_margin(Margin::same(8))
}

pub fn zed_badge(ui: &mut egui::Ui, text: &str, fg: Color32, bg: Color32) -> egui::Response {
    egui::Frame::new()
        .fill(bg)
        .corner_radius(CornerRadius::same(4))
        .inner_margin(Margin::symmetric(6, 2))
        .show(ui, |ui| {
            ui.label(RichText::new(text).small().strong().color(fg));
        })
        .response
}

pub fn zed_tab_button(
    ui: &mut egui::Ui,
    p: &ZedPalette,
    active: bool,
    label: &str,
) -> egui::Response {
    let bg = if active { p.bg_editor } else { p.bg_surface };
    let fg = if active { p.text_primary } else { p.text_muted };
    let btn = egui::Button::new(RichText::new(label).size(12.5).color(fg))
        .fill(bg)
        .stroke(if active {
            Stroke::new(1.0, p.border_subtle)
        } else {
            Stroke::NONE
        })
        .corner_radius(CornerRadius {
            nw: 4,
            ne: 4,
            sw: 0,
            se: 0,
        });
    let resp = ui.add(btn);
    if active {
        let rect = resp.rect;
        ui.painter().line_segment(
            [
                egui::pos2(rect.left() + 2.0, rect.top() + 1.0),
                egui::pos2(rect.right() - 2.0, rect.top() + 1.0),
            ],
            Stroke::new(2.0, p.accent_blue),
        );
    }
    resp
}

pub fn zed_dock_header(ui: &mut egui::Ui, p: &ZedPalette, title: &str) {
    ui.label(
        RichText::new(title.to_ascii_uppercase())
            .size(10.5)
            .strong()
            .color(p.text_dim),
    );
}

pub fn gjf_line_color(line: &str, p: &ZedPalette) -> Color32 {
    let t = line.trim();
    if t.starts_with('%') {
        p.purple
    } else if t.starts_with('#') {
        p.accent_blue
    } else if t.eq_ignore_ascii_case("--link1--") {
        p.accent_indigo
    } else if t.starts_with('!') {
        p.text_dim
    } else if t.split_whitespace().count() == 2
        && t.split_whitespace().all(|tok| tok.parse::<i32>().is_ok())
    {
        p.amber
    } else if t.split_whitespace().count() >= 4 {
        p.cyan
    } else {
        p.green
    }
}

pub fn log_line_color(line: &str, p: &ZedPalette) -> Color32 {
    let lower = line.to_ascii_lowercase();
    if lower.contains("error") || lower.contains("failed") || lower.contains("abort") {
        p.red
    } else if lower.contains("normal termination")
        || lower.contains("scf done")
        || lower.contains("stationary point found")
        || lower.contains("converged")
    {
        p.green
    } else if lower.contains("warning") || lower.contains("pause") {
        p.amber
    } else if lower.contains("cycle") || lower.contains("step") || lower.contains("link") {
        p.cyan
    } else {
        p.text_primary
    }
}

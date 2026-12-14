//! OpenQB-aligned Zed design token system (`One Dark`, `One Light`, `Nord`, `Dracula`,
//! `Gruvbox Dark`, `Solarized Dark`, `Solarized Light`) and `UiDensity` settings.

use eframe::egui::{self, Color32, CornerRadius, Margin, RichText, Sense, Stroke};

use crate::icons::{Icon, paint_icon};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ZedThemeMode {
    OneDark,
    OneLight,
    Nord,
    Dracula,
    GruvboxDark,
    SolarizedDark,
    SolarizedLight,
}

impl ZedThemeMode {
    pub const ALL: [Self; 7] = [
        Self::OneDark,
        Self::OneLight,
        Self::Nord,
        Self::Dracula,
        Self::GruvboxDark,
        Self::SolarizedDark,
        Self::SolarizedLight,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::OneDark => "One Dark",
            Self::OneLight => "One Light",
            Self::Nord => "Nord",
            Self::Dracula => "Dracula",
            Self::GruvboxDark => "Gruvbox Dark",
            Self::SolarizedDark => "Solarized Dark",
            Self::SolarizedLight => "Solarized Light",
        }
    }

    pub fn cycle(self) -> Self {
        match self {
            Self::OneDark => Self::OneLight,
            Self::OneLight => Self::Nord,
            Self::Nord => Self::Dracula,
            Self::Dracula => Self::GruvboxDark,
            Self::GruvboxDark => Self::SolarizedDark,
            Self::SolarizedDark => Self::SolarizedLight,
            Self::SolarizedLight => Self::OneDark,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UiDensity {
    Compact,
    Standard,
    Comfortable,
}

impl UiDensity {
    pub const ALL: [Self; 3] = [Self::Compact, Self::Standard, Self::Comfortable];

    pub fn label(self) -> &'static str {
        match self {
            Self::Compact => "Compact",
            Self::Standard => "Standard",
            Self::Comfortable => "Comfortable",
        }
    }
}

fn hex_rgba(s: &str) -> Color32 {
    let h = s.trim_start_matches('#');
    let r = u8::from_str_radix(&h[0..2], 16).unwrap_or(0);
    let g = u8::from_str_radix(&h[2..4], 16).unwrap_or(0);
    let b = u8::from_str_radix(&h[4..6], 16).unwrap_or(0);
    let a = if h.len() >= 8 {
        u8::from_str_radix(&h[6..8], 16).unwrap_or(255)
    } else {
        255
    };
    Color32::from_rgba_unmultiplied(r, g, b, a)
}

#[derive(Debug, Clone, Copy)]
#[allow(dead_code)]
pub struct ZedTokens {
    pub dark_mode: bool,
    pub background: Color32,
    pub panel_bg: Color32,
    pub elevated_surface_bg: Color32,
    pub tab_bar_bg: Color32,
    pub tab_inactive_bg: Color32,
    pub tab_active_bg: Color32,
    pub border: Color32,
    pub border_variant: Color32,
    pub border_focused: Color32,
    pub border_selected: Color32,
    pub element_bg: Color32,
    pub element_hover: Color32,
    pub element_active: Color32,
    pub element_selected: Color32,
    pub text: Color32,
    pub text_muted: Color32,
    pub text_placeholder: Color32,
    pub text_accent: Color32,
    pub status_success: Color32,
    pub status_warning: Color32,
    pub status_error: Color32,
    pub purple: Color32,
    pub cyan: Color32,
}

impl ZedTokens {
    pub fn from_mode(mode: ZedThemeMode) -> Self {
        match mode {
            ZedThemeMode::OneDark => Self {
                dark_mode: true,
                background: hex_rgba("#3b414dff"),
                panel_bg: hex_rgba("#2f343eff"),
                elevated_surface_bg: hex_rgba("#2f343eff"),
                tab_bar_bg: hex_rgba("#2f343eff"),
                tab_inactive_bg: hex_rgba("#2f343eff"),
                tab_active_bg: hex_rgba("#282c33ff"),
                border: hex_rgba("#464b57ff"),
                border_variant: hex_rgba("#363c46ff"),
                border_focused: hex_rgba("#47679eff"),
                border_selected: hex_rgba("#293b5bff"),
                element_bg: hex_rgba("#2e343eff"),
                element_hover: hex_rgba("#363c46ff"),
                element_active: hex_rgba("#454a56ff"),
                element_selected: hex_rgba("#454a56ff"),
                text: hex_rgba("#dce0e5ff"),
                text_muted: hex_rgba("#a9afbcff"),
                text_placeholder: hex_rgba("#878a98ff"),
                text_accent: hex_rgba("#74ade8ff"),
                status_success: hex_rgba("#89ca78ff"),
                status_warning: hex_rgba("#e5c07bff"),
                status_error: hex_rgba("#ef596fff"),
                purple: hex_rgba("#c678ddff"),
                cyan: hex_rgba("#56b6c2ff"),
            },
            ZedThemeMode::OneLight => Self {
                dark_mode: false,
                background: hex_rgba("#dcdcddff"),
                panel_bg: hex_rgba("#ebebecff"),
                elevated_surface_bg: hex_rgba("#f5f5f6ff"),
                tab_bar_bg: hex_rgba("#ebebecff"),
                tab_inactive_bg: hex_rgba("#ebebecff"),
                tab_active_bg: hex_rgba("#fafafaff"),
                border: hex_rgba("#c8c9ceff"),
                border_variant: hex_rgba("#dcdde0ff"),
                border_focused: hex_rgba("#5c78e2ff"),
                border_selected: hex_rgba("#d3ddfaff"),
                element_bg: hex_rgba("#e4e5e7ff"),
                element_hover: hex_rgba("#d6d7daff"),
                element_active: hex_rgba("#c8c9ceff"),
                element_selected: hex_rgba("#d3ddfaff"),
                text: hex_rgba("#242529ff"),
                text_muted: hex_rgba("#7e8087ff"),
                text_placeholder: hex_rgba("#90939bff"),
                text_accent: hex_rgba("#3b6de0ff"),
                status_success: hex_rgba("#2d8a4eff"),
                status_warning: hex_rgba("#b7791fff"),
                status_error: hex_rgba("#d13b4bff"),
                purple: hex_rgba("#8250dfff"),
                cyan: hex_rgba("#0e7490ff"),
            },
            ZedThemeMode::Nord => Self {
                dark_mode: true,
                background: hex_rgba("#2e3440ff"),
                panel_bg: hex_rgba("#292e39ff"),
                elevated_surface_bg: hex_rgba("#3b4252ff"),
                tab_bar_bg: hex_rgba("#292e39ff"),
                tab_inactive_bg: hex_rgba("#2e3440ff"),
                tab_active_bg: hex_rgba("#3b4252ff"),
                border: hex_rgba("#4c566aff"),
                border_variant: hex_rgba("#3b4252ff"),
                border_focused: hex_rgba("#88c0d0ff"),
                border_selected: hex_rgba("#364e62ff"),
                element_bg: hex_rgba("#3b4252ff"),
                element_hover: hex_rgba("#434c5eff"),
                element_active: hex_rgba("#4c566aff"),
                element_selected: hex_rgba("#434c5eff"),
                text: hex_rgba("#eceff4ff"),
                text_muted: hex_rgba("#aeb8c9ff"),
                text_placeholder: hex_rgba("#7b88a1ff"),
                text_accent: hex_rgba("#88c0d0ff"),
                status_success: hex_rgba("#a3be8cff"),
                status_warning: hex_rgba("#ebcb8bff"),
                status_error: hex_rgba("#bf616aff"),
                purple: hex_rgba("#b48eadff"),
                cyan: hex_rgba("#8fbcbbff"),
            },
            ZedThemeMode::Dracula => Self {
                dark_mode: true,
                background: hex_rgba("#282a36ff"),
                panel_bg: hex_rgba("#21222cff"),
                elevated_surface_bg: hex_rgba("#2d303eff"),
                tab_bar_bg: hex_rgba("#21222cff"),
                tab_inactive_bg: hex_rgba("#21222cff"),
                tab_active_bg: hex_rgba("#282a36ff"),
                border: hex_rgba("#44475aff"),
                border_variant: hex_rgba("#343746ff"),
                border_focused: hex_rgba("#bd93f9ff"),
                border_selected: hex_rgba("#3c325bff"),
                element_bg: hex_rgba("#313443ff"),
                element_hover: hex_rgba("#3b3f51ff"),
                element_active: hex_rgba("#44475aff"),
                element_selected: hex_rgba("#44475aff"),
                text: hex_rgba("#f8f8f2ff"),
                text_muted: hex_rgba("#adb5d1ff"),
                text_placeholder: hex_rgba("#6272a4ff"),
                text_accent: hex_rgba("#bd93f9ff"),
                status_success: hex_rgba("#50fa7bff"),
                status_warning: hex_rgba("#ffb86cff"),
                status_error: hex_rgba("#ff5555ff"),
                purple: hex_rgba("#ff79c6ff"),
                cyan: hex_rgba("#8be9fdff"),
            },
            ZedThemeMode::GruvboxDark => Self {
                dark_mode: true,
                background: hex_rgba("#282828ff"),
                panel_bg: hex_rgba("#1d2021ff"),
                elevated_surface_bg: hex_rgba("#32302fff"),
                tab_bar_bg: hex_rgba("#1d2021ff"),
                tab_inactive_bg: hex_rgba("#282828ff"),
                tab_active_bg: hex_rgba("#32302fff"),
                border: hex_rgba("#504945ff"),
                border_variant: hex_rgba("#3c3836ff"),
                border_focused: hex_rgba("#fabd2fff"),
                border_selected: hex_rgba("#4d3f22ff"),
                element_bg: hex_rgba("#32302fff"),
                element_hover: hex_rgba("#3c3836ff"),
                element_active: hex_rgba("#504945ff"),
                element_selected: hex_rgba("#504945ff"),
                text: hex_rgba("#ebdbb2ff"),
                text_muted: hex_rgba("#bdae93ff"),
                text_placeholder: hex_rgba("#928374ff"),
                text_accent: hex_rgba("#fabd2fff"),
                status_success: hex_rgba("#b8bb26ff"),
                status_warning: hex_rgba("#fabd2fff"),
                status_error: hex_rgba("#fb4934ff"),
                purple: hex_rgba("#d3869bff"),
                cyan: hex_rgba("#8ec07cff"),
            },
            ZedThemeMode::SolarizedDark => Self {
                dark_mode: true,
                background: hex_rgba("#002b36ff"),
                panel_bg: hex_rgba("#00212bff"),
                elevated_surface_bg: hex_rgba("#073642ff"),
                tab_bar_bg: hex_rgba("#00212bff"),
                tab_inactive_bg: hex_rgba("#002b36ff"),
                tab_active_bg: hex_rgba("#073642ff"),
                border: hex_rgba("#1e4c58ff"),
                border_variant: hex_rgba("#0c3d49ff"),
                border_focused: hex_rgba("#268bd2ff"),
                border_selected: hex_rgba("#10465fff"),
                element_bg: hex_rgba("#073642ff"),
                element_hover: hex_rgba("#0e4756ff"),
                element_active: hex_rgba("#185767ff"),
                element_selected: hex_rgba("#185767ff"),
                text: hex_rgba("#eee8d5ff"),
                text_muted: hex_rgba("#93a1a1ff"),
                text_placeholder: hex_rgba("#657b83ff"),
                text_accent: hex_rgba("#2aa198ff"),
                status_success: hex_rgba("#859900ff"),
                status_warning: hex_rgba("#b58900ff"),
                status_error: hex_rgba("#dc322fff"),
                purple: hex_rgba("#6c71c4ff"),
                cyan: hex_rgba("#2aa198ff"),
            },
            ZedThemeMode::SolarizedLight => Self {
                dark_mode: false,
                background: hex_rgba("#eee8d5ff"),
                panel_bg: hex_rgba("#fdf6e3ff"),
                elevated_surface_bg: hex_rgba("#f5efd9ff"),
                tab_bar_bg: hex_rgba("#eee8d5ff"),
                tab_inactive_bg: hex_rgba("#eee8d5ff"),
                tab_active_bg: hex_rgba("#fdf6e3ff"),
                border: hex_rgba("#d3cbb7ff"),
                border_variant: hex_rgba("#e2dac5ff"),
                border_focused: hex_rgba("#268bd2ff"),
                border_selected: hex_rgba("#d5e6f2ff"),
                element_bg: hex_rgba("#eee8d5ff"),
                element_hover: hex_rgba("#e2dac5ff"),
                element_active: hex_rgba("#d3cbb7ff"),
                element_selected: hex_rgba("#d5e6f2ff"),
                text: hex_rgba("#586e75ff"),
                text_muted: hex_rgba("#839496ff"),
                text_placeholder: hex_rgba("#93a1a1ff"),
                text_accent: hex_rgba("#268bd2ff"),
                status_success: hex_rgba("#859900ff"),
                status_warning: hex_rgba("#b58900ff"),
                status_error: hex_rgba("#dc322fff"),
                purple: hex_rgba("#6c71c4ff"),
                cyan: hex_rgba("#2aa198ff"),
            },
        }
    }
}

pub fn apply_zed_visuals(ctx: &egui::Context, t: &ZedTokens, density: UiDensity) {
    let mut visuals = if t.dark_mode {
        egui::Visuals::dark()
    } else {
        egui::Visuals::light()
    };
    visuals.window_fill = t.elevated_surface_bg;
    visuals.panel_fill = t.panel_bg;
    visuals.extreme_bg_color = t.tab_active_bg;
    visuals.faint_bg_color = t.background;
    visuals.code_bg_color = t.tab_active_bg;
    visuals.override_text_color = Some(t.text);
    visuals.hyperlink_color = t.text_accent;
    visuals.warn_fg_color = t.status_warning;
    visuals.error_fg_color = t.status_error;

    visuals.window_stroke = Stroke::new(1.0, t.border);
    visuals.window_corner_radius = CornerRadius::same(6);
    visuals.window_shadow = egui::Shadow::NONE;
    visuals.popup_shadow = egui::Shadow::NONE;

    visuals.selection.bg_fill = t.border_selected;
    visuals.selection.stroke = Stroke::new(1.0, t.border_focused);

    visuals.widgets.noninteractive.bg_fill = t.panel_bg;
    visuals.widgets.noninteractive.weak_bg_fill = t.background;
    visuals.widgets.noninteractive.bg_stroke = Stroke::new(1.0, t.border_variant);
    visuals.widgets.noninteractive.fg_stroke = Stroke::new(1.0, t.text);
    visuals.widgets.noninteractive.corner_radius = CornerRadius::same(4);

    visuals.widgets.inactive.bg_fill = t.element_bg;
    visuals.widgets.inactive.weak_bg_fill = t.panel_bg;
    visuals.widgets.inactive.bg_stroke = Stroke::new(1.0, t.border_variant);
    visuals.widgets.inactive.fg_stroke = Stroke::new(1.0, t.text);
    visuals.widgets.inactive.corner_radius = CornerRadius::same(4);

    visuals.widgets.hovered.bg_fill = t.element_hover;
    visuals.widgets.hovered.weak_bg_fill = t.element_hover;
    visuals.widgets.hovered.bg_stroke = Stroke::new(1.0, t.border);
    visuals.widgets.hovered.fg_stroke = Stroke::new(1.0, t.text);
    visuals.widgets.hovered.corner_radius = CornerRadius::same(4);

    visuals.widgets.active.bg_fill = t.element_active;
    visuals.widgets.active.weak_bg_fill = t.element_active;
    visuals.widgets.active.bg_stroke = Stroke::new(1.0, t.border_focused);
    visuals.widgets.active.fg_stroke = Stroke::new(1.0, t.text);
    visuals.widgets.active.corner_radius = CornerRadius::same(4);

    ctx.set_visuals(visuals);

    let (item_sp, btn_pad, win_mar) = match density {
        UiDensity::Compact => (egui::vec2(5.0, 3.5), egui::vec2(6.0, 3.0), 8),
        UiDensity::Standard => (egui::vec2(6.0, 5.0), egui::vec2(8.0, 4.0), 10),
        UiDensity::Comfortable => (egui::vec2(8.0, 6.5), egui::vec2(10.0, 5.5), 12),
    };
    ctx.all_styles_mut(|style| {
        style.spacing.item_spacing = item_sp;
        style.spacing.button_padding = btn_pad;
        style.spacing.window_margin = Margin::same(win_mar);
    });
}

pub fn titlebar_frame(t: &ZedTokens) -> egui::Frame {
    egui::Frame::new()
        .fill(t.background)
        .stroke(Stroke::new(1.0, t.border_variant))
        .inner_margin(Margin::symmetric(10, 5))
}

pub fn dock_frame(t: &ZedTokens) -> egui::Frame {
    egui::Frame::new()
        .fill(t.panel_bg)
        .stroke(Stroke::new(1.0, t.border_variant))
        .inner_margin(Margin::same(8))
}

pub fn editor_frame(t: &ZedTokens) -> egui::Frame {
    egui::Frame::new()
        .fill(t.tab_active_bg)
        .inner_margin(Margin::same(8))
}

pub fn card_frame(t: &ZedTokens) -> egui::Frame {
    egui::Frame::new()
        .fill(t.elevated_surface_bg)
        .stroke(Stroke::new(1.0, t.border_variant))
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

pub fn zed_status_dot(
    ui: &mut egui::Ui,
    t: &ZedTokens,
    dot_color: Color32,
    label: &str,
) -> egui::Response {
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 5.0;
        let (dot_rect, _) = ui.allocate_exact_size(egui::vec2(8.0, 8.0), Sense::hover());
        ui.painter()
            .circle_filled(dot_rect.center(), 3.5, dot_color);
        ui.label(RichText::new(label).small().color(t.text_muted))
    })
    .response
}

pub fn zed_tab_button_icon(
    ui: &mut egui::Ui,
    t: &ZedTokens,
    active: bool,
    icon: Icon,
    label: &str,
) -> egui::Response {
    let bg = if active {
        t.tab_active_bg
    } else {
        t.tab_inactive_bg
    };
    let fg = if active { t.text } else { t.text_muted };
    let icon_col = if active { t.text_accent } else { t.text_muted };
    let resp = egui::Frame::new()
        .fill(bg)
        .stroke(if active {
            Stroke::new(1.0, t.border_variant)
        } else {
            Stroke::NONE
        })
        .corner_radius(CornerRadius {
            nw: 4,
            ne: 4,
            sw: 0,
            se: 0,
        })
        .inner_margin(Margin::symmetric(8, 4))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 5.0;
                let (ir, _) = ui.allocate_exact_size(egui::vec2(13.0, 13.0), Sense::hover());
                paint_icon(ui.painter(), ir, icon, icon_col);
                ui.label(RichText::new(label).size(12.5).color(fg));
            });
        })
        .response
        .interact(Sense::click());
    if active {
        let rect = resp.rect;
        ui.painter().line_segment(
            [
                egui::pos2(rect.left() + 2.0, rect.top() + 1.0),
                egui::pos2(rect.right() - 2.0, rect.top() + 1.0),
            ],
            Stroke::new(2.0, t.text_accent),
        );
    }
    resp
}

pub fn zed_dock_header(ui: &mut egui::Ui, t: &ZedTokens, title: &str) {
    ui.label(
        RichText::new(title.to_ascii_uppercase())
            .size(10.5)
            .strong()
            .color(t.text_placeholder),
    );
}

pub fn gjf_line_color(line: &str, t: &ZedTokens) -> Color32 {
    let tr = line.trim();
    if tr.starts_with('%') {
        t.purple
    } else if tr.starts_with('#') {
        t.text_accent
    } else if tr.eq_ignore_ascii_case("--link1--") {
        t.status_warning
    } else if tr.starts_with('!') {
        t.text_placeholder
    } else if tr
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|s| !s.is_empty())
        .count()
        == 2
        && tr
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|s| !s.is_empty())
            .all(|tok| tok.parse::<i32>().is_ok())
    {
        t.status_warning
    } else if tr
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|s| !s.is_empty())
        .count()
        >= 4
    {
        t.cyan
    } else {
        t.status_success
    }
}

pub fn log_line_color(line: &str, t: &ZedTokens) -> Color32 {
    let lower = line.to_ascii_lowercase();
    if lower.contains("error") || lower.contains("failed") || lower.contains("abort") {
        t.status_error
    } else if lower.contains("normal termination")
        || lower.contains("scf done")
        || lower.contains("stationary point found")
        || lower.contains("converged")
    {
        t.status_success
    } else if lower.contains("warning") || lower.contains("pause") {
        t.status_warning
    } else if lower.contains("cycle") || lower.contains("step") || lower.contains("link") {
        t.cyan
    } else {
        t.text
    }
}

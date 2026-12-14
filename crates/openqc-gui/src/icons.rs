//! Independent geometric vector icons painted via `egui::Painter` (matching OpenQB's icon system),
//! with automatic `ZedTokens` theme tinting and zero external font-glyph or emoji gaps.

use eframe::egui::{
    self, Color32, CornerRadius, Frame, Margin, Pos2, Rect, Response, RichText, Sense, Stroke, Ui,
};

use crate::zed_theme::ZedTokens;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Icon {
    FileNew,
    FileOpen,
    FileSave,
    RunCalc,
    Pause,
    PauseNext,
    Kill,
    BatchQueue,
    RouteEditor,
    LogFile,
    Graph3D,
    Convergence,
    Cubes,
    HardwareGpu,
    QuickGo,
    ThemeToggle,
    DockLeft,
    DockBottom,
    DockRight,
    Preferences,
    Help,
    Utilities,
}

/// Paints a crisp geometric vector icon inside `rect`.
pub fn paint_icon(painter: &egui::Painter, rect: Rect, icon: Icon, color: Color32) {
    let c = rect.center();
    let s = rect.width().min(rect.height()) * 0.5;
    let stroke = Stroke::new(1.35, color);
    let thin = Stroke::new(1.0, color);

    match icon {
        Icon::FileNew => {
            let doc = Rect::from_center_size(c, egui::vec2(s * 1.15, s * 1.45));
            painter.rect_stroke(doc, 1.5, stroke, egui::StrokeKind::Middle);
            painter.line_segment(
                [
                    c + egui::vec2(-s * 0.28, 0.0),
                    c + egui::vec2(s * 0.28, 0.0),
                ],
                stroke,
            );
            painter.line_segment(
                [
                    c + egui::vec2(0.0, -s * 0.28),
                    c + egui::vec2(0.0, s * 0.28),
                ],
                stroke,
            );
        }
        Icon::FileOpen => {
            let body = Rect::from_min_max(
                Pos2::new(c.x - s * 0.7, c.y - s * 0.35),
                Pos2::new(c.x + s * 0.7, c.y + s * 0.55),
            );
            painter.rect_stroke(body, 1.5, stroke, egui::StrokeKind::Middle);
            painter.line_segment(
                [
                    Pos2::new(c.x - s * 0.7, c.y - s * 0.35),
                    Pos2::new(c.x - s * 0.2, c.y - s * 0.6),
                ],
                stroke,
            );
            painter.line_segment(
                [
                    Pos2::new(c.x - s * 0.2, c.y - s * 0.6),
                    Pos2::new(c.x + s * 0.25, c.y - s * 0.35),
                ],
                stroke,
            );
        }
        Icon::FileSave => {
            let box_r = Rect::from_center_size(c, egui::vec2(s * 1.35, s * 1.35));
            painter.rect_stroke(box_r, 1.5, stroke, egui::StrokeKind::Middle);
            let slot = Rect::from_min_max(
                Pos2::new(c.x - s * 0.35, box_r.top()),
                Pos2::new(c.x + s * 0.35, c.y - s * 0.1),
            );
            painter.rect_stroke(slot, 0.5, thin, egui::StrokeKind::Middle);
        }
        Icon::RunCalc => {
            let pts = vec![
                c + egui::vec2(-s * 0.42, -s * 0.52),
                c + egui::vec2(s * 0.56, 0.0),
                c + egui::vec2(-s * 0.42, s * 0.52),
            ];
            painter.add(egui::Shape::convex_polygon(pts, color, Stroke::NONE));
        }
        Icon::Pause => {
            let l = Rect::from_center_size(
                c + egui::vec2(-s * 0.26, 0.0),
                egui::vec2(s * 0.26, s * 1.05),
            );
            let r = Rect::from_center_size(
                c + egui::vec2(s * 0.26, 0.0),
                egui::vec2(s * 0.26, s * 1.05),
            );
            painter.rect_filled(l, 0.5, color);
            painter.rect_filled(r, 0.5, color);
        }
        Icon::PauseNext => {
            let l = Rect::from_center_size(
                c + egui::vec2(-s * 0.35, 0.0),
                egui::vec2(s * 0.22, s * 0.95),
            );
            painter.rect_filled(l, 0.5, color);
            let pts = vec![
                c + egui::vec2(0.0, -s * 0.42),
                c + egui::vec2(s * 0.55, 0.0),
                c + egui::vec2(0.0, s * 0.42),
            ];
            painter.add(egui::Shape::convex_polygon(pts, color, Stroke::NONE));
        }
        Icon::Kill => {
            let sq = Rect::from_center_size(c, egui::vec2(s * 0.95, s * 0.95));
            painter.rect_filled(sq, 1.0, color);
        }
        Icon::BatchQueue => {
            let top = Rect::from_center_size(
                c + egui::vec2(0.0, -s * 0.32),
                egui::vec2(s * 1.3, s * 0.46),
            );
            let bot = Rect::from_center_size(
                c + egui::vec2(0.0, s * 0.32),
                egui::vec2(s * 1.3, s * 0.46),
            );
            painter.rect_stroke(top, 1.0, stroke, egui::StrokeKind::Middle);
            painter.rect_stroke(bot, 1.0, stroke, egui::StrokeKind::Middle);
            painter.circle_filled(top.left_center() + egui::vec2(3.5, 0.0), 1.5, color);
            painter.circle_filled(bot.left_center() + egui::vec2(3.5, 0.0), 1.5, color);
        }
        Icon::RouteEditor => {
            let doc = Rect::from_center_size(c, egui::vec2(s * 1.2, s * 1.4));
            painter.rect_stroke(doc, 1.5, stroke, egui::StrokeKind::Middle);
            painter.line_segment(
                [
                    c + egui::vec2(-s * 0.32, -s * 0.24),
                    c + egui::vec2(s * 0.32, -s * 0.24),
                ],
                thin,
            );
            painter.line_segment(
                [
                    c + egui::vec2(-s * 0.32, s * 0.08),
                    c + egui::vec2(s * 0.18, s * 0.08),
                ],
                thin,
            );
        }
        Icon::LogFile => {
            let doc = Rect::from_center_size(c, egui::vec2(s * 1.15, s * 1.4));
            painter.rect_stroke(doc, 1.5, stroke, egui::StrokeKind::Middle);
            for y_off in [-0.28_f32, 0.0, 0.28] {
                painter.line_segment(
                    [
                        c + egui::vec2(-s * 0.3, s * y_off),
                        c + egui::vec2(s * 0.3, s * y_off),
                    ],
                    thin,
                );
            }
        }
        Icon::Graph3D => {
            painter.circle_stroke(c, s * 0.62, stroke);
            painter.line_segment(
                [
                    c + egui::vec2(-s * 0.68, 0.0),
                    c + egui::vec2(s * 0.68, 0.0),
                ],
                thin,
            );
            painter.circle_filled(c, s * 0.18, color);
        }
        Icon::Convergence => {
            painter.line_segment(
                [
                    c + egui::vec2(-s * 0.55, -s * 0.55),
                    c + egui::vec2(-s * 0.55, s * 0.55),
                ],
                stroke,
            );
            painter.line_segment(
                [
                    c + egui::vec2(-s * 0.55, s * 0.55),
                    c + egui::vec2(s * 0.6, s * 0.55),
                ],
                stroke,
            );
            painter.line_segment(
                [
                    c + egui::vec2(-s * 0.45, -s * 0.35),
                    c + egui::vec2(0.0, s * 0.1),
                ],
                stroke,
            );
            painter.line_segment(
                [
                    c + egui::vec2(0.0, s * 0.1),
                    c + egui::vec2(s * 0.5, s * 0.22),
                ],
                stroke,
            );
        }
        Icon::Cubes => {
            let r = Rect::from_center_size(c, egui::vec2(s * 1.15, s * 1.15));
            painter.rect_stroke(r, 1.0, stroke, egui::StrokeKind::Middle);
            painter.circle_stroke(c, s * 0.28, thin);
        }
        Icon::HardwareGpu => {
            let chip = Rect::from_center_size(c, egui::vec2(s * 1.1, s * 1.1));
            painter.rect_stroke(chip, 1.0, stroke, egui::StrokeKind::Middle);
            painter.rect_filled(
                Rect::from_center_size(c, egui::vec2(s * 0.42, s * 0.42)),
                0.5,
                color,
            );
        }
        Icon::QuickGo => {
            painter.circle_stroke(c + egui::vec2(-s * 0.1, -s * 0.1), s * 0.45, stroke);
            painter.line_segment(
                [
                    c + egui::vec2(s * 0.22, s * 0.22),
                    c + egui::vec2(s * 0.6, s * 0.6),
                ],
                stroke,
            );
        }
        Icon::ThemeToggle => {
            painter.circle_stroke(c, s * 0.55, stroke);
            painter.circle_filled(c + egui::vec2(-s * 0.15, 0.0), s * 0.28, color);
        }
        Icon::DockLeft => {
            let r = Rect::from_center_size(c, egui::vec2(s * 1.4, s * 1.15));
            painter.rect_stroke(r, 1.0, stroke, egui::StrokeKind::Middle);
            painter.line_segment(
                [
                    Pos2::new(c.x - s * 0.18, r.top()),
                    Pos2::new(c.x - s * 0.18, r.bottom()),
                ],
                thin,
            );
        }
        Icon::DockBottom => {
            let r = Rect::from_center_size(c, egui::vec2(s * 1.4, s * 1.15));
            painter.rect_stroke(r, 1.0, stroke, egui::StrokeKind::Middle);
            painter.line_segment(
                [
                    Pos2::new(r.left(), c.y + s * 0.15),
                    Pos2::new(r.right(), c.y + s * 0.15),
                ],
                thin,
            );
        }
        Icon::DockRight => {
            let r = Rect::from_center_size(c, egui::vec2(s * 1.4, s * 1.15));
            painter.rect_stroke(r, 1.0, stroke, egui::StrokeKind::Middle);
            painter.line_segment(
                [
                    Pos2::new(c.x + s * 0.18, r.top()),
                    Pos2::new(c.x + s * 0.18, r.bottom()),
                ],
                thin,
            );
        }
        Icon::Preferences => {
            painter.circle_stroke(c, s * 0.52, stroke);
            painter.circle_filled(c, s * 0.18, color);
        }
        Icon::Help => {
            painter.circle_stroke(c, s * 0.62, stroke);
            painter.circle_filled(c + egui::vec2(0.0, s * 0.32), s * 0.11, color);
            painter.line_segment(
                [c + egui::vec2(0.0, -s * 0.28), c + egui::vec2(0.0, s * 0.1)],
                stroke,
            );
        }
        Icon::Utilities => {
            painter.line_segment(
                [
                    c + egui::vec2(-s * 0.45, -s * 0.45),
                    c + egui::vec2(s * 0.45, s * 0.45),
                ],
                stroke,
            );
            painter.circle_stroke(c + egui::vec2(-s * 0.35, -s * 0.35), s * 0.22, thin);
        }
    }
}

/// Renders a crisp Zed pill button with a leading geometric vector icon.
pub fn zed_icon_pill(
    ui: &mut Ui,
    tokens: &ZedTokens,
    active: bool,
    icon: Icon,
    label: &str,
) -> Response {
    let fill = if active {
        tokens.border_selected
    } else {
        tokens.element_bg
    };
    let stroke = if active {
        tokens.border_focused
    } else {
        tokens.border_variant
    };
    let fg = if active {
        tokens.text
    } else {
        tokens.text_muted
    };
    let icon_col = if active { tokens.text_accent } else { fg };

    let resp = Frame::new()
        .fill(fill)
        .stroke(Stroke::new(1.0, stroke))
        .corner_radius(CornerRadius::same(4))
        .inner_margin(Margin::symmetric(6, 3))
        .show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 5.0;
                let (ir, _) = ui.allocate_exact_size(egui::vec2(13.0, 13.0), Sense::hover());
                paint_icon(ui.painter(), ir, icon, icon_col);
                if !label.is_empty() {
                    let mut rt = RichText::new(label).small().color(fg);
                    if active {
                        rt = rt.strong();
                    }
                    ui.label(rt);
                }
            });
        })
        .response
        .interact(Sense::click());

    if resp.hovered() && !active {
        ui.painter().rect_stroke(
            resp.rect,
            4.0,
            Stroke::new(1.0, tokens.border),
            egui::StrokeKind::Inside,
        );
    }
    resp
}

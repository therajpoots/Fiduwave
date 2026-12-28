//! Visual theme of the application: the dark and light palettes, system fonts (Segoe UI,
//! Segoe UI Semibold, Consolas and the Segoe MDL2 icon font on Windows, with egui's bundled
//! fonts as the fallback everywhere), text sizes, spacing and a few shared widgets (tool
//! buttons, segmented controls, pills, section headers). Everything is offline: fonts are read
//! from the local font folder, never downloaded.

use egui::{Color32, CornerRadius, FontFamily, FontId, Margin, RichText, Stroke, TextStyle, Vec2};
use std::sync::atomic::{AtomicBool, Ordering};

/// Name of the font family that carries the semibold face (headings, node titles).
pub const SEMIBOLD: &str = "semibold";

static ICON_FONT: AtomicBool = AtomicBool::new(false);

/// Colours of one theme.
#[derive(Clone, Copy, Debug)]
pub struct Palette {
    /// The desk behind the panes.
    pub bg_app: Color32,
    /// Menu bar, toolbar, status bar, dialogs.
    pub bg_panel: Color32,
    /// Pane background.
    pub bg_pane: Color32,
    /// Cards, buttons and striped rows inside a pane.
    pub bg_pane_alt: Color32,
    /// Text fields, plots, the console.
    pub bg_input: Color32,
    pub border: Color32,
    pub border_strong: Color32,
    pub text: Color32,
    pub text_weak: Color32,
    pub text_muted: Color32,
    pub accent: Color32,
    pub accent_soft: Color32,
    pub selection: Color32,
    pub success: Color32,
    pub warning: Color32,
    pub danger: Color32,
    pub tab_bar: Color32,
}

pub fn palette(dark: bool) -> Palette {
    if dark {
        Palette {
            bg_app: Color32::from_rgb(22, 24, 29),
            bg_panel: Color32::from_rgb(30, 33, 40),
            bg_pane: Color32::from_rgb(35, 38, 46),
            bg_pane_alt: Color32::from_rgb(44, 48, 58),
            bg_input: Color32::from_rgb(23, 25, 32),
            border: Color32::from_rgb(54, 58, 72),
            border_strong: Color32::from_rgb(78, 84, 100),
            text: Color32::from_rgb(230, 232, 238),
            text_weak: Color32::from_rgb(170, 175, 188),
            text_muted: Color32::from_rgb(124, 130, 146),
            accent: Color32::from_rgb(86, 148, 255),
            accent_soft: Color32::from_rgb(45, 72, 120),
            selection: Color32::from_rgb(55, 80, 122),
            success: Color32::from_rgb(70, 190, 100),
            warning: Color32::from_rgb(232, 170, 60),
            danger: Color32::from_rgb(240, 96, 90),
            tab_bar: Color32::from_rgb(27, 29, 35),
        }
    } else {
        Palette {
            bg_app: Color32::from_rgb(214, 217, 224),
            bg_panel: Color32::from_rgb(243, 244, 247),
            bg_pane: Color32::from_rgb(255, 255, 255),
            bg_pane_alt: Color32::from_rgb(243, 245, 249),
            bg_input: Color32::from_rgb(255, 255, 255),
            border: Color32::from_rgb(213, 216, 224),
            border_strong: Color32::from_rgb(184, 188, 200),
            text: Color32::from_rgb(30, 33, 40),
            text_weak: Color32::from_rgb(85, 91, 105),
            text_muted: Color32::from_rgb(138, 143, 156),
            accent: Color32::from_rgb(47, 111, 224),
            accent_soft: Color32::from_rgb(214, 227, 251),
            selection: Color32::from_rgb(207, 224, 255),
            success: Color32::from_rgb(44, 154, 63),
            warning: Color32::from_rgb(199, 134, 27),
            danger: Color32::from_rgb(217, 67, 62),
            tab_bar: Color32::from_rgb(233, 235, 240),
        }
    }
}

/// Reads a system font file if it exists (offline: the local font folder only).
fn system_font(file: &str) -> Option<Vec<u8>> {
    let dirs: Vec<std::path::PathBuf> = {
        let mut v = Vec::new();
        if let Ok(windir) = std::env::var("WINDIR") {
            v.push(std::path::PathBuf::from(windir).join("Fonts"));
        }
        v.push(std::path::PathBuf::from(r"C:\Windows\Fonts"));
        if let Ok(local) = std::env::var("LOCALAPPDATA") {
            v.push(std::path::PathBuf::from(local).join("Microsoft").join("Windows").join("Fonts"));
        }
        v
    };
    dirs.iter().map(|d| d.join(file)).find(|p| p.exists()).and_then(|p| std::fs::read(p).ok())
}

/// Installs the fonts: Segoe UI for text, Segoe UI Semibold for headings, Consolas for code and
/// Segoe MDL2 Assets for icons, each only when the file is present. egui's bundled fonts stay in
/// the chain as fallbacks, so every character still renders on a machine without them.
pub fn install_fonts(ctx: &egui::Context) {
    let mut fonts = egui::FontDefinitions::default();
    let mut proportional_first: Vec<String> = Vec::new();
    let mut semibold_first: Vec<String> = Vec::new();
    let mut mono_first: Vec<String> = Vec::new();
    if let Some(bytes) = system_font("segoeui.ttf") {
        fonts.font_data.insert("segoe_ui".into(), std::sync::Arc::new(egui::FontData::from_owned(bytes)));
        proportional_first.push("segoe_ui".into());
    }
    if let Some(bytes) = system_font("seguisb.ttf") {
        fonts.font_data.insert("segoe_ui_semibold".into(), std::sync::Arc::new(egui::FontData::from_owned(bytes)));
        semibold_first.push("segoe_ui_semibold".into());
    } else if let Some(bytes) = system_font("segoeuib.ttf") {
        fonts.font_data.insert("segoe_ui_semibold".into(), std::sync::Arc::new(egui::FontData::from_owned(bytes)));
        semibold_first.push("segoe_ui_semibold".into());
    }
    if let Some(bytes) = system_font("consola.ttf") {
        fonts.font_data.insert("consolas".into(), std::sync::Arc::new(egui::FontData::from_owned(bytes)));
        mono_first.push("consolas".into());
    }
    let icons = system_font("segmdl2.ttf").map(|bytes| {
        // the icon glyphs sit a little high next to text; nudge them down
        let data = egui::FontData::from_owned(bytes).tweak(egui::FontTweak { y_offset_factor: 0.06, ..Default::default() });
        fonts.font_data.insert("segoe_mdl2".into(), std::sync::Arc::new(data));
        "segoe_mdl2".to_string()
    });
    ICON_FONT.store(icons.is_some(), Ordering::Relaxed);
    let proportional = fonts.families.entry(FontFamily::Proportional).or_default();
    let mut chain = proportional_first.clone();
    chain.extend(proportional.iter().cloned());
    *proportional = chain;
    let base_prop = proportional.clone();
    let mono = fonts.families.entry(FontFamily::Monospace).or_default();
    let mut chain = mono_first;
    chain.extend(mono.iter().cloned());
    *mono = chain;
    let mut semi = semibold_first;
    semi.extend(base_prop.iter().cloned());
    fonts.families.insert(FontFamily::Name(SEMIBOLD.into()), semi);
    if let Some(name) = icons {
        for family in fonts.families.values_mut() {
            if !family.contains(&name) {
                family.push(name.clone());
            }
        }
    }
    ctx.set_fonts(fonts);
}

/// Fonts and both palettes; the dark one is active.
pub fn prepare(ctx: &egui::Context) {
    install_fonts(ctx);
    apply(ctx, false);
    apply(ctx, true);
}

/// Text sizes and spacing shared by both themes.
fn apply_layout(style: &mut egui::Style) {
    style.text_styles = [
        (TextStyle::Small, FontId::new(11.5, FontFamily::Proportional)),
        (TextStyle::Body, FontId::new(14.0, FontFamily::Proportional)),
        (TextStyle::Button, FontId::new(14.0, FontFamily::Proportional)),
        (TextStyle::Heading, FontId::new(18.0, FontFamily::Name(SEMIBOLD.into()))),
        (TextStyle::Monospace, FontId::new(13.0, FontFamily::Monospace)),
        (TextStyle::Name("title".into()), FontId::new(24.0, FontFamily::Name(SEMIBOLD.into()))),
        (TextStyle::Name("subheading".into()), FontId::new(15.0, FontFamily::Name(SEMIBOLD.into()))),
        (TextStyle::Name("icon".into()), FontId::new(15.0, FontFamily::Proportional)),
    ]
    .into();
    style.spacing.item_spacing = Vec2::new(8.0, 6.0);
    style.spacing.button_padding = Vec2::new(10.0, 5.0);
    style.spacing.interact_size = Vec2::new(40.0, 24.0);
    style.spacing.window_margin = Margin::same(12);
    style.spacing.menu_margin = Margin::same(8);
    style.spacing.indent = 16.0;
    style.spacing.icon_width = 16.0;
    style.spacing.icon_width_inner = 10.0;
    style.spacing.icon_spacing = 6.0;
    style.spacing.combo_width = 120.0;
    style.spacing.combo_height = 340.0;
    style.spacing.text_edit_width = 240.0;
    style.spacing.tooltip_width = 380.0;
    style.spacing.slider_width = 140.0;
    style.spacing.scroll.floating = true;
    style.spacing.scroll.bar_width = 8.0;
    style.spacing.scroll.floating_width = 6.0;
    // the bar never lies over a number at the right edge
    style.spacing.scroll.floating_allocated_width = 9.0;
    style.spacing.menu_spacing = 2.0;
    style.interaction.tooltip_delay = 0.5;
    style.interaction.show_tooltips_only_when_still = true;
    style.interaction.selectable_labels = false;
    style.visuals.button_frame = true;
    style.visuals.collapsing_header_frame = false;
    style.visuals.indent_has_left_vline = true;
    style.visuals.slider_trailing_fill = true;
    style.visuals.window_corner_radius = CornerRadius::same(8);
    style.visuals.menu_corner_radius = CornerRadius::same(6);
}

fn widget(bg: Color32, stroke: Color32, fg: Color32, radius: u8) -> egui::style::WidgetVisuals {
    egui::style::WidgetVisuals {
        bg_fill: bg,
        weak_bg_fill: bg,
        bg_stroke: Stroke::new(1.0, stroke),
        corner_radius: CornerRadius::same(radius),
        fg_stroke: Stroke::new(1.0, fg),
        expansion: 0.0,
    }
}

/// Applies the palette to the egui style of one theme.
pub fn apply(ctx: &egui::Context, dark: bool) {
    let p = palette(dark);
    let theme = if dark { egui::Theme::Dark } else { egui::Theme::Light };
    let mut style = (*ctx.style_of(theme)).clone();
    apply_layout(&mut style);
    let v = &mut style.visuals;
    v.dark_mode = dark;
    v.override_text_color = None;
    v.weak_text_color = Some(p.text_weak);
    v.widgets.noninteractive = widget(p.bg_pane, p.border, p.text, 4);
    v.widgets.inactive = widget(p.bg_pane_alt, p.border, p.text, 5);
    v.widgets.hovered = widget(p.accent_soft, p.accent, p.text, 5);
    // strong text takes the colour of the active state: it has to be readable on the plain ground
    v.widgets.active = if dark { widget(p.accent, p.accent, Color32::WHITE, 5) } else { widget(p.selection, p.accent, p.text, 5) };
    v.widgets.open = widget(p.bg_pane_alt, p.accent, p.text, 5);
    v.widgets.hovered.expansion = 0.5;
    v.widgets.active.expansion = 0.0;
    v.selection.bg_fill = p.selection;
    v.selection.stroke = Stroke::new(1.0, p.accent);
    v.hyperlink_color = p.accent;
    v.faint_bg_color = p.bg_pane_alt;
    v.extreme_bg_color = p.bg_input;
    v.text_edit_bg_color = Some(p.bg_input);
    v.code.bg_color = p.bg_input;
    v.warn_fg_color = p.warning;
    v.error_fg_color = p.danger;
    v.window_fill = p.bg_panel;
    v.window_stroke = Stroke::new(1.0, p.border_strong);
    v.window_shadow = egui::epaint::Shadow { offset: [0, 6], blur: 18, spread: 0, color: Color32::from_black_alpha(if dark { 140 } else { 60 }) };
    v.popup_shadow = egui::epaint::Shadow { offset: [0, 4], blur: 12, spread: 0, color: Color32::from_black_alpha(if dark { 120 } else { 50 }) };
    v.panel_fill = p.bg_panel;
    v.text_cursor.stroke = Stroke::new(2.0, p.accent);
    v.handle_shape = egui::style::HandleShape::Rect { aspect_ratio: 0.5 };
    ctx.set_style_of(theme, style);
    ctx.set_theme(theme);
}

/// Text in the semibold face.
pub fn semibold(text: impl Into<String>, size: f32) -> RichText {
    RichText::new(text.into()).family(FontFamily::Name(SEMIBOLD.into())).size(size)
}

/// Whether the Segoe MDL2 icon font is installed (otherwise icons are text symbols).
pub fn has_icon_font() -> bool {
    ICON_FONT.load(Ordering::Relaxed)
}

/// Icons of the interface: a Segoe MDL2 glyph on Windows, a text symbol elsewhere.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Icon {
    Open,
    FolderOpen,
    Save,
    SaveAs,
    Play,
    Stop,
    Undo,
    Redo,
    Refresh,
    Settings,
    Help,
    Search,
    Library,
    Report,
    Code,
    Batch,
    Waveform,
    Shield,
    Sliders,
    Link,
    Filter,
    Diagnostic,
    Home,
    Import,
    Console,
    Table,
    Edit,
    Picture,
    Image,
    List,
    Nodes,
    Warning,
    Info,
    Check,
    Cancel,
    Sun,
    Moon,
    Layout,
    Window,
    Fit,
    Add,
    Remove,
    Delete,
    Bars,
    CircleDot,
    Bubbles,
    Histogram,
    Clock,
    Document,
    New,
    Copy,
    Clear,
    Learn,
    Forward,
    Back,
    Keyboard,
}

impl Icon {
    /// The glyph in the MDL2 font (private-use code points).
    fn glyph(self) -> &'static str {
        match self {
            Icon::Open => "\u{E8E5}",
            Icon::FolderOpen => "\u{E838}",
            Icon::Save => "\u{E74E}",
            Icon::SaveAs => "\u{E792}",
            Icon::Play => "\u{E768}",
            Icon::Stop => "\u{E71A}",
            Icon::Undo => "\u{E7A7}",
            Icon::Redo => "\u{E7A6}",
            Icon::Refresh => "\u{E72C}",
            Icon::Settings => "\u{E713}",
            Icon::Help => "\u{E897}",
            Icon::Search => "\u{E721}",
            Icon::Library => "\u{E8F1}",
            Icon::Report => "\u{E9F9}",
            Icon::Code => "\u{E943}",
            Icon::Batch => "\u{E8FD}",
            Icon::Waveform => "\u{E9D2}",
            Icon::Shield => "\u{EA18}",
            Icon::Sliders => "\u{E9E9}",
            Icon::Link => "\u{E71B}",
            Icon::Filter => "\u{E71C}",
            Icon::Diagnostic => "\u{E9D9}",
            Icon::Home => "\u{E80F}",
            Icon::Import => "\u{E8B5}",
            Icon::Console => "\u{E756}",
            Icon::Table => "\u{E8A1}",
            Icon::Edit => "\u{E70F}",
            Icon::Picture => "\u{E91B}",
            Icon::Image => "\u{EB9F}",
            Icon::List => "\u{EA37}",
            Icon::Nodes => "\u{EBD2}",
            Icon::Warning => "\u{E7BA}",
            Icon::Info => "\u{E946}",
            Icon::Check => "\u{E73E}",
            Icon::Cancel => "\u{E711}",
            Icon::Sun => "\u{E706}",
            Icon::Moon => "\u{E708}",
            Icon::Layout => "\u{F0E2}",
            Icon::Window => "\u{E7C4}",
            Icon::Fit => "\u{E9A6}",
            Icon::Add => "\u{E710}",
            Icon::Remove => "\u{E738}",
            Icon::Delete => "\u{E74D}",
            Icon::Bars => "\u{EC3B}",
            Icon::CircleDot => "\u{EC43}",
            Icon::Bubbles => "\u{EC26}",
            Icon::Histogram => "\u{EC3A}",
            Icon::Clock => "\u{E823}",
            Icon::Document => "\u{E8A5}",
            Icon::New => "\u{E7C3}",
            Icon::Copy => "\u{E8C8}",
            Icon::Clear => "\u{E894}",
            Icon::Learn => "\u{E7BE}",
            Icon::Forward => "\u{E76C}",
            Icon::Back => "\u{E76B}",
            Icon::Keyboard => "\u{E765}",
        }
    }

    /// A text symbol from egui's bundled fonts, for machines without the icon font.
    fn fallback(self) -> &'static str {
        match self {
            Icon::Open | Icon::FolderOpen | Icon::Import => "📂",
            Icon::Save | Icon::SaveAs => "💾",
            Icon::Play => "▶",
            Icon::Stop => "⏹",
            Icon::Undo => "↶",
            Icon::Redo => "↷",
            Icon::Refresh => "⟳",
            Icon::Settings | Icon::Sliders => "⚙",
            Icon::Help | Icon::Info => "?",
            Icon::Search => "🔍",
            Icon::Library | Icon::List | Icon::Batch => "☰",
            Icon::Report | Icon::Document | Icon::New => "📄",
            Icon::Code | Icon::Console | Icon::Edit => ">_",
            Icon::Waveform | Icon::Diagnostic | Icon::Bars | Icon::Histogram => "📈",
            Icon::Shield => "🛡",
            Icon::Link => "🔗",
            Icon::Filter => "▽",
            Icon::Home => "⌂",
            Icon::Table => "▦",
            Icon::Picture | Icon::Image => "🖼",
            Icon::Nodes => "⬡",
            Icon::Warning => "⚠",
            Icon::Check => "✔",
            Icon::Cancel | Icon::Remove | Icon::Delete | Icon::Clear => "✖",
            Icon::Sun => "☀",
            Icon::Moon => "☾",
            Icon::Layout | Icon::Window | Icon::Fit => "▣",
            Icon::Add => "+",
            Icon::CircleDot => "◎",
            Icon::Bubbles => "∘",
            Icon::Clock => "⏱",
            Icon::Copy => "⎘",
            Icon::Learn => "?",
            Icon::Forward => "▶",
            Icon::Back => "◀",
            Icon::Keyboard => "⌨",
        }
    }

    pub fn text(self) -> &'static str {
        if has_icon_font() { self.glyph() } else { self.fallback() }
    }

    /// `icon  label` for a button or a tab title.
    pub fn with(self, label: &str) -> String {
        format!("{}  {}", self.text(), label)
    }
}

/// Whether toolbars should show icons only (narrow windows).
pub fn compact(ui: &egui::Ui) -> bool {
    ui.ctx().content_rect().width() < 1290.0
}

/// A toolbar button: icon and label, flat until hovered. In compact mode only the icon is
/// shown; screen readers and tutorials always get the label.
pub fn tool_button(ui: &mut egui::Ui, icon: Icon, label: &str, enabled: bool) -> egui::Response {
    let labelled = !compact(ui);
    bar_button(ui, icon, label, enabled, labelled)
}

/// The same where the caller knows whether there is room for the label.
pub fn bar_button(ui: &mut egui::Ui, icon: Icon, label: &str, enabled: bool, labelled: bool) -> egui::Response {
    if !labelled {
        return icon_button(ui, icon, label, enabled);
    }
    let text = RichText::new(icon.with(label)).size(13.0);
    let r = ui.add_enabled(enabled, egui::Button::new(text).frame_when_inactive(false).min_size(Vec2::new(0.0, 26.0)));
    r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, enabled, label));
    r
}

/// A flat button with an icon only; the label is its accessible name.
pub fn icon_button(ui: &mut egui::Ui, icon: Icon, label: &str, enabled: bool) -> egui::Response {
    let text = RichText::new(icon.text()).size(15.0);
    let r = ui.add_enabled(enabled, egui::Button::new(text).frame_when_inactive(false).min_size(Vec2::new(28.0, 26.0)));
    r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, enabled, label));
    r
}

/// A primary (accented) toolbar button.
pub fn primary_button(ui: &mut egui::Ui, icon: Icon, label: &str, enabled: bool, dark: bool) -> egui::Response {
    let p = palette(dark);
    let text = RichText::new(icon.with(label)).size(13.5).color(Color32::WHITE).family(FontFamily::Name(SEMIBOLD.into()));
    ui.add_enabled(enabled, egui::Button::new(text).fill(p.accent).stroke(Stroke::new(1.0, p.accent)).min_size(Vec2::new(0.0, 26.0)))
}

/// The button that ends a job, in the place and the size of the primary button.
pub fn stop_button(ui: &mut egui::Ui, label: &str, dark: bool) -> egui::Response {
    let p = palette(dark);
    let text = RichText::new(Icon::Stop.with(label)).size(13.5).color(Color32::WHITE).family(FontFamily::Name(SEMIBOLD.into()));
    let fill = if dark { p.danger.gamma_multiply(0.75) } else { p.danger };
    ui.add(egui::Button::new(text).fill(fill).stroke(Stroke::new(1.0, p.danger)).min_size(Vec2::new(0.0, 26.0)))
}

/// A toolbar button that stays on or off.
pub fn toggle_button(ui: &mut egui::Ui, icon: Icon, label: &str, on: bool, labelled: bool, dark: bool) -> egui::Response {
    let p = palette(dark);
    let text = RichText::new(if labelled { icon.with(label) } else { icon.text().to_string() }).size(13.0).color(if on { p.accent } else { p.text });
    let button = egui::Button::new(text).min_size(Vec2::new(28.0, 26.0));
    let button = if on { button.fill(p.accent_soft).stroke(Stroke::new(1.0, p.accent)) } else { button.frame_when_inactive(false) };
    let r = ui.add(button);
    r.widget_info(|| egui::WidgetInfo::selected(egui::Role::CheckBox, true, on, label));
    r
}

/// A row of a fixed height in which everything stands on one middle line, whatever its size.
pub fn row<R>(ui: &mut egui::Ui, height: f32, add: impl FnOnce(&mut egui::Ui) -> R) -> R {
    ui.allocate_ui_with_layout(Vec2::new(ui.available_width(), height), egui::Layout::left_to_right(egui::Align::Center), add).inner
}

/// Lays out `add` at the right edge of a left-to-right row: the group's width from the
/// previous frame decides the gap, so the items keep their natural order.
pub fn right_aligned<R>(ui: &mut egui::Ui, id: &str, add: impl FnOnce(&mut egui::Ui) -> R) -> R {
    let key = egui::Id::unique(("right_aligned", id));
    let prev_w: f32 = ui.ctx().data(|d| d.get_temp(key)).unwrap_or(0.0);
    let gap = (ui.available_width() - prev_w - 4.0).max(0.0);
    ui.add_space(gap);
    let inner = ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| add(ui));
    ui.ctx().data_mut(|d| d.insert_temp(key, inner.response.rect.width()));
    inner.inner
}

/// A segmented control; returns the index that was clicked. Without room for all labels only the
/// chosen segment has one. `help` attaches the hover help of each segment.
pub fn segmented(
    ui: &mut egui::Ui,
    items: &[(Icon, &str)],
    selected: usize,
    labelled: bool,
    dark: bool,
    mut help: impl FnMut(usize, egui::Response) -> egui::Response,
) -> Option<usize> {
    let p = palette(dark);
    let mut clicked = None;
    egui::Frame::new().fill(p.bg_input).stroke(Stroke::new(1.0, p.border)).corner_radius(CornerRadius::same(6)).inner_margin(Margin::same(2)).show(
        ui,
        |ui| {
            ui.spacing_mut().item_spacing.x = 2.0;
            ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                for (i, (icon, label)) in items.iter().enumerate() {
                    let on = i == selected;
                    let text = if on || labelled { icon.with(label) } else { format!(" {} ", icon.text()) };
                    let text = RichText::new(text).size(13.0).color(if on { Color32::WHITE } else { p.text_weak });
                    let text = if on { text.family(FontFamily::Name(SEMIBOLD.into())) } else { text };
                    let b = egui::Button::new(text)
                        .fill(if on { p.accent } else { Color32::TRANSPARENT })
                        .stroke(Stroke::NONE)
                        .corner_radius(CornerRadius::same(5))
                        .min_size(Vec2::new(0.0, 22.0));
                    let r = ui.add(b);
                    r.widget_info(|| egui::WidgetInfo::selected(egui::Role::RadioButton, true, on, *label));
                    let r = help(i, r).on_hover_cursor(egui::CursorIcon::PointingHand);
                    if r.clicked() {
                        clicked = Some(i);
                    }
                }
            });
        },
    );
    clicked
}

/// A small coloured pill with text (status bar, badges).
pub fn pill(ui: &mut egui::Ui, text: &str, fill: Color32, fg: Color32) -> egui::Response {
    egui::Frame::new()
        .fill(fill)
        .corner_radius(CornerRadius::same(10))
        .inner_margin(Margin::symmetric(9, 2))
        .show(ui, |ui| ui.label(RichText::new(text).size(12.5).color(fg).family(FontFamily::Name(SEMIBOLD.into()))))
        .response
}

/// A larger pill that keeps the height of its text wherever it stands (the verdict of the trust card).
pub fn big_pill(ui: &mut egui::Ui, text: &str, fill: Color32) -> egui::Response {
    let galley = ui.painter().layout_no_wrap(text.to_string(), FontId::new(14.0, FontFamily::Name(SEMIBOLD.into())), Color32::WHITE);
    let (rect, r) = ui.allocate_exact_size(galley.size() + Vec2::new(32.0, 12.0), egui::Sense::hover());
    r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Label, true, text));
    ui.painter().rect_filled(rect, CornerRadius::same((rect.height() / 2.0) as u8), fill);
    ui.painter().galley(rect.center() - galley.size() / 2.0, galley, Color32::WHITE);
    r
}

/// A section header inside a pane: semibold label with a thin rule under it.
pub fn section(ui: &mut egui::Ui, title: &str, dark: bool) {
    let p = palette(dark);
    ui.add_space(4.0);
    ui.label(RichText::new(title.to_uppercase()).size(11.0).color(p.text_muted).family(FontFamily::Name(SEMIBOLD.into())));
    let r = ui.available_rect_before_wrap();
    let y = r.min.y;
    ui.painter().line_segment([egui::pos2(r.min.x, y), egui::pos2(r.max.x, y)], Stroke::new(1.0, p.border));
    ui.add_space(4.0);
}

/// A card frame (start screen, library rows).
pub fn card(dark: bool) -> egui::Frame {
    let p = palette(dark);
    egui::Frame::new().fill(p.bg_pane_alt).stroke(Stroke::new(1.0, p.border)).corner_radius(CornerRadius::same(8)).inner_margin(Margin::same(12))
}

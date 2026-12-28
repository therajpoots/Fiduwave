//! Docked workspace (egui_tiles): every editor is a pane that can be tabbed, split, dragged
//! and resized; splits are proportional, so the layout adjusts itself when the window changes
//! size. The floating-window workspace remains available as an alternative mode.

use crate::help_ui::{HelpFocus, attach_plain};
use crate::theme::{self, Icon};
use egui_tiles::{Behavior, SimplificationOptions, TabState, TileId, Tiles, Tree, UiResponse};
use fiduwave_help::HelpLevel;

/// Every editor window of the application.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Pane {
    Signals,
    Timeline,
    Nodes,
    Library,
    Inspector,
    Findings,
    Trust,
    Report,
    Spectrum,
    Sync,
    Help,
    HeatMap,
    PoleZero,
    FreqResponse,
    Poincare,
    Histogram,
    Curve,
    Values,
    Figures,
    Console,
    Workspace,
    Editor,
}

impl Pane {
    pub const ALL: [Pane; 22] = [
        Pane::Signals,
        Pane::Timeline,
        Pane::Nodes,
        Pane::Library,
        Pane::Inspector,
        Pane::Findings,
        Pane::Trust,
        Pane::Report,
        Pane::Spectrum,
        Pane::Sync,
        Pane::Help,
        Pane::HeatMap,
        Pane::PoleZero,
        Pane::FreqResponse,
        Pane::Poincare,
        Pane::Histogram,
        Pane::Curve,
        Pane::Values,
        Pane::Figures,
        Pane::Console,
        Pane::Workspace,
        Pane::Editor,
    ];

    /// The icon shown in the pane's tab title.
    pub fn icon(&self) -> Icon {
        match self {
            Pane::Signals => Icon::List,
            Pane::Timeline => Icon::Waveform,
            Pane::Nodes => Icon::Nodes,
            Pane::Library => Icon::Library,
            Pane::Inspector => Icon::Settings,
            Pane::Findings => Icon::Warning,
            Pane::Trust => Icon::Shield,
            Pane::Report => Icon::Report,
            Pane::Spectrum => Icon::Diagnostic,
            Pane::Sync => Icon::Link,
            Pane::Help => Icon::Help,
            Pane::HeatMap => Icon::Image,
            Pane::PoleZero => Icon::CircleDot,
            Pane::FreqResponse => Icon::Bars,
            Pane::Poincare => Icon::Bubbles,
            Pane::Histogram => Icon::Histogram,
            Pane::Curve => Icon::Waveform,
            Pane::Values => Icon::List,
            Pane::Figures => Icon::Picture,
            Pane::Console => Icon::Console,
            Pane::Workspace => Icon::Table,
            Pane::Editor => Icon::Edit,
        }
    }

    pub fn title(&self) -> &'static str {
        match self {
            Pane::Signals => "Signals",
            Pane::Timeline => "Timeline",
            Pane::Nodes => "Node editor",
            Pane::Library => "Node library",
            Pane::Inspector => "Inspector",
            Pane::Findings => "Findings",
            Pane::Trust => "Trust card",
            Pane::Report => "Report",
            Pane::Spectrum => "Spectrum",
            Pane::Sync => "Sync",
            Pane::Help => "Help",
            Pane::HeatMap => "Heat map",
            Pane::PoleZero => "Pole-zero",
            Pane::FreqResponse => "Response",
            Pane::Poincare => "Poincaré",
            Pane::Histogram => "Histogram",
            Pane::Curve => "Curve",
            Pane::Values => "Values",
            Pane::Figures => "Figures",
            Pane::Console => "Commands",
            Pane::Workspace => "Variables",
            Pane::Editor => "Script editor",
        }
    }

    pub fn key(&self) -> &'static str {
        match self {
            Pane::Signals => "signals",
            Pane::Timeline => "timeline",
            Pane::Nodes => "nodes",
            Pane::Library => "library",
            Pane::Inspector => "inspector",
            Pane::Findings => "findings",
            Pane::Trust => "trust",
            Pane::Report => "report",
            Pane::Spectrum => "spectrum",
            Pane::Sync => "sync",
            Pane::Help => "help",
            Pane::HeatMap => "heatmap",
            Pane::PoleZero => "polezero",
            Pane::FreqResponse => "freqresp",
            Pane::Poincare => "poincare",
            Pane::Histogram => "histogram",
            Pane::Curve => "curve",
            Pane::Values => "values",
            Pane::Figures => "figures",
            Pane::Console => "console",
            Pane::Workspace => "workspace",
            Pane::Editor => "editor",
        }
    }

    pub fn help_id(&self) -> &'static str {
        match self {
            Pane::Signals => "control.channel_select",
            Pane::Timeline => "control.timeline",
            Pane::Nodes => "control.block_graph",
            Pane::Library => "control.node_library",
            Pane::Inspector => "control.inspector",
            Pane::Findings => "control.findings",
            Pane::Trust => "control.trust_bar",
            Pane::Report => "control.export_report",
            Pane::Spectrum => "control.spectrum_view",
            Pane::Sync => "control.sync_panel",
            Pane::Help => "control.learn_more",
            Pane::HeatMap => "control.heatmap_view",
            Pane::PoleZero => "control.polezero_view",
            Pane::FreqResponse => "control.freqresp_view",
            Pane::Poincare => "control.poincare_view",
            Pane::Histogram => "control.histogram_view",
            Pane::Curve => "control.curve_view",
            Pane::Values => "control.values_view",
            Pane::Figures => "control.figures_view",
            Pane::Console => "control.console_input",
            Pane::Workspace => "control.workspace_view",
            Pane::Editor => "control.editor_view",
        }
    }
}

/// A layout description: columns of rows of tab groups, with relative column widths.
pub struct Layout {
    /// Columns; each column is a list of rows; each row is a tab group.
    pub columns: Vec<(f32, Vec<(f32, Vec<Pane>)>)>,
}

impl Layout {
    pub fn build(&self, id: &str) -> Tree<Pane> {
        let mut tiles: Tiles<Pane> = Tiles::default();
        let mut col_ids = Vec::new();
        let mut col_shares = Vec::new();
        for (w, rows) in &self.columns {
            let mut row_ids = Vec::new();
            let mut row_shares = Vec::new();
            for (h, panes) in rows {
                let children: Vec<TileId> = panes.iter().map(|p| tiles.insert_pane(*p)).collect();
                row_ids.push(tiles.insert_tab_tile(children));
                row_shares.push(*h);
            }
            let col = if row_ids.len() == 1 {
                row_ids[0]
            } else {
                let c = tiles.insert_vertical_tile(row_ids.clone());
                if let Some(egui_tiles::Tile::Container(egui_tiles::Container::Linear(lin))) = tiles.get_mut(c) {
                    for (rid, share) in row_ids.iter().zip(&row_shares) {
                        lin.shares.set_share(*rid, *share);
                    }
                }
                c
            };
            col_ids.push(col);
            col_shares.push(*w);
        }
        let root = if col_ids.len() == 1 {
            col_ids[0]
        } else {
            let r = tiles.insert_horizontal_tile(col_ids.clone());
            if let Some(egui_tiles::Tile::Container(egui_tiles::Container::Linear(lin))) = tiles.get_mut(r) {
                for (cid, share) in col_ids.iter().zip(&col_shares) {
                    lin.shares.set_share(*cid, *share);
                }
            }
            r
        };
        Tree::new(egui::Id::unique(id), root, tiles)
    }
}

/// Preset layouts per workspace: two rows at most, so that every pane has room.
pub fn preset(tab: &str) -> Layout {
    use Pane::*;
    let col = |w: f32, rows: Vec<(f32, Vec<Pane>)>| (w, rows);
    // results in the middle, settings on the right: choosing a step shows both at once
    let results = || vec![Timeline, Values, Figures, HeatMap, Spectrum, Curve, Poincare, Histogram, FreqResponse, PoleZero];
    match tab {
        "Import" => Layout {
            columns: vec![
                col(1.1, vec![(1.0, vec![Signals])]),
                col(3.0, vec![(1.6, vec![Timeline, Figures, HeatMap]), (1.0, vec![Spectrum, Histogram, Values])]),
                col(1.1, vec![(1.0, vec![Help])]),
            ],
        },
        "Sync" => Layout {
            columns: vec![
                col(1.1, vec![(1.0, vec![Signals])]),
                col(3.0, vec![(0.75, vec![Timeline]), (1.35, vec![Sync, Curve])]),
                col(1.1, vec![(1.0, vec![Help])]),
            ],
        },
        "Trust" => Layout {
            columns: vec![
                col(2.2, vec![(1.0, vec![Trust, Report])]),
                col(2.0, vec![(1.0, vec![Findings, Timeline, Values, Nodes])]),
                col(1.1, vec![(1.0, vec![Inspector]), (1.0, vec![Help])]),
            ],
        },
        "Report" => Layout { columns: vec![col(3.0, vec![(1.0, vec![Report, Figures, Trust])]), col(1.1, vec![(1.0, vec![Values, Help])])] },
        "Script" => Layout {
            columns: vec![
                col(1.6, vec![(1.25, vec![Editor, Nodes]), (1.0, vec![Console])]),
                col(1.5, vec![(1.35, vec![Figures, Timeline]), (1.0, vec![Workspace, Signals, Help])]),
            ],
        },
        "Project" => Layout {
            columns: vec![
                col(1.1, vec![(1.0, vec![Signals, Library])]),
                col(3.0, vec![(1.0, results()), (1.1, vec![Nodes, Findings])]),
                col(1.15, vec![(1.5, vec![Inspector]), (1.0, vec![Help])]),
            ],
        },
        _ => Layout {
            columns: vec![
                col(1.1, vec![(1.0, vec![Library, Signals])]),
                col(3.0, vec![(1.0, results()), (1.1, vec![Nodes, Findings, Console, Editor])]),
                col(1.15, vec![(1.5, vec![Inspector, Workspace]), (1.0, vec![Help])]),
            ],
        },
    }
}

/// Add a pane to the tree (into the root tabs or the first tab group found), or make it active.
pub fn show_pane(tree: &mut Tree<Pane>, pane: Pane) {
    if let Some(id) = tree.tiles.find_pane(&pane) {
        tree.tiles.set_visible(id, true);
        tree.make_active(|tid, _| tid == id);
        return;
    }
    let new = tree.tiles.insert_pane(pane);
    // first Tabs container in the tree
    let tabs: Option<TileId> =
        tree.tiles.tile_ids().find(|t| matches!(tree.tiles.get(*t), Some(egui_tiles::Tile::Container(egui_tiles::Container::Tabs(_)))));
    match tabs {
        Some(t) => {
            if let Some(egui_tiles::Tile::Container(egui_tiles::Container::Tabs(tabs))) = tree.tiles.get_mut(t) {
                tabs.add_child(new);
                tabs.set_active(new);
            }
        }
        None => {
            if let Some(root) = tree.root() {
                let t = tree.tiles.insert_tab_tile(vec![root, new]);
                *tree = Tree::new(tree.id(), t, std::mem::take(&mut tree.tiles));
            } else {
                *tree = Tree::new_tabs(tree.id(), vec![pane]);
            }
        }
    }
}

/// Remove a pane from the tree.
pub fn hide_pane(tree: &mut Tree<Pane>, pane: Pane) {
    if let Some(id) = tree.tiles.find_pane(&pane) {
        tree.remove_recursively(id);
    }
}

pub fn has_pane(tree: &Tree<Pane>, pane: Pane) -> bool {
    tree.tiles.find_pane(&pane).is_some()
}

/// Height of a row of tabs, and the gap between two groups of panes.
const TABS: f32 = 28.0;
const GAP: f32 = 4.0;

/// Bridges the tiles behaviour to the application's window functions.
pub struct DockBehavior<'a> {
    pub draw: &'a mut dyn FnMut(&mut egui::Ui, Pane),
    pub dark: bool,
    pub level: HelpLevel,
    /// Help of the tab under the pointer.
    pub focus: HelpFocus,
    /// What the menu or a double click on a tab asked for.
    pub request: Option<TabRequest>,
    /// Free space beside a tab title.
    pub tab_space: f32,
    /// The view of the chosen step, for tutorials.
    pub result: Option<Pane>,
}

/// Tabs move closer together in a smaller window, so that all result views stay in reach.
pub fn tab_space(window_width: f32) -> f32 {
    (0.0285 * window_width - 33.7).clamp(4.0, 10.0)
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum TabRequest {
    Close(Pane),
    Maximise(Pane),
}

impl Behavior<Pane> for DockBehavior<'_> {
    fn pane_ui(&mut self, ui: &mut egui::Ui, _tile_id: TileId, pane: &mut Pane) -> UiResponse {
        let p = theme::palette(self.dark);
        let whole = ui.max_rect();
        crate::tour::mark(ui.ctx(), || format!("pane:{}", pane.key()), whole);
        // the gap over the tabs, where a pane is made taller or shorter
        crate::tour::mark(
            ui.ctx(),
            || format!("above:{}", pane.key()),
            egui::Rect::from_min_size(whole.min - egui::vec2(0.0, TABS + GAP), egui::vec2(whole.width(), GAP)),
        );
        if self.result == Some(*pane) {
            crate::tour::mark(ui.ctx(), || "pane:result".into(), whole);
        }
        egui::Frame::new().fill(p.bg_pane).inner_margin(8.0).show(ui, |ui| {
            let scroll = !matches!(
                pane,
                Pane::Timeline
                    | Pane::Nodes
                    | Pane::HeatMap
                    | Pane::Spectrum
                    | Pane::FreqResponse
                    | Pane::PoleZero
                    | Pane::Poincare
                    | Pane::Curve
                    | Pane::Histogram
                    | Pane::Figures
                    | Pane::Console
                    | Pane::Editor
                    | Pane::Workspace
                    | Pane::Report
            );
            if scroll {
                egui::ScrollArea::vertical().id_salt(("pane", pane.key())).auto_shrink([false, false]).show(ui, |ui| {
                    (self.draw)(ui, *pane);
                });
            } else {
                ui.set_min_size(ui.available_size());
                (self.draw)(ui, *pane);
            }
        });
        UiResponse::None
    }

    /// Panes side by side can share one tab: it carries the names of the first two.
    fn tab_title_for_tile(&mut self, tiles: &Tiles<Pane>, tile_id: TileId) -> egui::WidgetText {
        let mut inside: Vec<Pane> = Vec::new();
        let mut open = vec![tile_id];
        while let Some(id) = open.pop() {
            match tiles.get(id) {
                Some(egui_tiles::Tile::Pane(pane)) => inside.push(*pane),
                Some(egui_tiles::Tile::Container(container)) => open.extend(container.children().copied().collect::<Vec<_>>().into_iter().rev()),
                None => {}
            }
        }
        match inside.as_slice() {
            [one] => self.tab_title_for_pane(one),
            panes => egui::RichText::new(panes.iter().take(2).map(|p| p.title()).collect::<Vec<_>>().join(", ")).size(12.5).into(),
        }
    }

    fn tab_title_for_pane(&mut self, pane: &Pane) -> egui::WidgetText {
        egui::RichText::new(pane.icon().with(pane.title())).size(12.5).into()
    }

    fn is_tab_closable(&self, _tiles: &Tiles<Pane>, _tile_id: TileId) -> bool {
        // tabs stay short; closing and maximising are in the tab's menu and on the middle button
        false
    }

    fn on_tab_button(&mut self, tiles: &mut Tiles<Pane>, tile_id: TileId, r: egui::Response) -> egui::Response {
        let Some(egui_tiles::Tile::Pane(pane)) = tiles.get(tile_id) else { return r };
        let pane = *pane;
        crate::tour::mark(&r.ctx, || format!("tab:{}", pane.key()), r.rect);
        if r.middle_clicked() {
            self.request = Some(TabRequest::Close(pane));
        }
        if r.double_clicked() {
            self.request = Some(TabRequest::Maximise(pane));
        }
        let (level, focus, request) = (self.level, &mut self.focus, &mut self.request);
        r.context_menu(|ui| {
            for (label, help, what) in [
                ("Maximise this pane", "control.pane_maximise", TabRequest::Maximise(pane)),
                ("Close this pane", "control.pane_close", TabRequest::Close(pane)),
            ] {
                if attach_plain(ui.button(label), help, level, focus).clicked() {
                    *request = Some(what);
                    ui.close();
                }
            }
        });
        attach_plain(r, pane.help_id(), self.level, &mut self.focus)
    }

    fn simplification_options(&self) -> SimplificationOptions {
        SimplificationOptions { all_panes_must_have_tabs: true, ..Default::default() }
    }

    fn min_size(&self) -> f32 {
        60.0
    }

    fn tab_bar_height(&self, _style: &egui::Style) -> f32 {
        TABS
    }

    fn gap_width(&self, _style: &egui::Style) -> f32 {
        GAP
    }

    fn tab_title_spacing(&self, _visuals: &egui::Visuals) -> f32 {
        self.tab_space
    }

    fn tab_bar_color(&self, _visuals: &egui::Visuals) -> egui::Color32 {
        theme::palette(self.dark).tab_bar
    }

    fn tab_bg_color(&self, _visuals: &egui::Visuals, _tiles: &Tiles<Pane>, _tile_id: TileId, state: &TabState) -> egui::Color32 {
        let p = theme::palette(self.dark);
        if state.active { p.bg_pane } else { egui::Color32::TRANSPARENT }
    }

    fn tab_outline_stroke(&self, _visuals: &egui::Visuals, _tiles: &Tiles<Pane>, _tile_id: TileId, _state: &TabState) -> egui::Stroke {
        egui::Stroke::NONE
    }

    fn tab_bar_hline_stroke(&self, _visuals: &egui::Visuals) -> egui::Stroke {
        egui::Stroke::new(1.0, theme::palette(self.dark).border)
    }

    fn tab_text_color(&self, _visuals: &egui::Visuals, _tiles: &Tiles<Pane>, _tile_id: TileId, state: &TabState) -> egui::Color32 {
        let p = theme::palette(self.dark);
        if state.active { p.text } else { p.text_weak }
    }

    fn resize_stroke(&self, _ui: &egui::Ui, _resize_id: egui::Id, resize_state: egui::HighlightState) -> egui::Stroke {
        let p = theme::palette(self.dark);
        match resize_state {
            egui::HighlightState::Idle => egui::Stroke::new(1.0, p.bg_app),
            _ => egui::Stroke::new(2.0, p.accent),
        }
    }
}

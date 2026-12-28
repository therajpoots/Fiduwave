//! Minimal eframe window used to check that the graphics stack presents frames on this machine.
use eframe::egui;

struct Hello;

impl eframe::App for Hello {
    fn ui(&mut self, root: &mut egui::Ui, _frame: &mut eframe::Frame) {
        egui::CentralPanel::default().show(root, |ui| {
            ui.heading("Fiduwave graphics check");
            ui.label("If you can read this, frames are presented.");
        });
    }
}

fn main() -> eframe::Result {
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default().with_inner_size([640.0, 400.0]).with_title("hello"),
        ..Default::default()
    };
    eframe::run_native(
        "hello",
        options,
        Box::new(|cc| {
            cc.egui_ctx.set_theme(egui::Theme::Dark);
            Ok(Box::new(Hello))
        }),
    )
}

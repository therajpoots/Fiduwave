//! Starts the Fiduwave desktop program. Everything lives in the library so that the same
//! interface can run in a window, in the tests and in the tutorial recorder.
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

fn main() -> eframe::Result {
    fiduwave_app::run_desktop()
}

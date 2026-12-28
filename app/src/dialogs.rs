//! Native file dialogs in one place. While a tutorial or a test plays, a dialog never opens: each
//! request takes the next prepared answer, so nothing waits for a click outside the program.

use std::cell::RefCell;
use std::collections::VecDeque;
use std::path::PathBuf;

thread_local! {
    static ANSWERS: RefCell<Option<VecDeque<PathBuf>>> = const { RefCell::new(None) };
}

/// Switch scripted answers on or off for the current thread.
pub fn set_scripted(on: bool) {
    ANSWERS.with(|a| *a.borrow_mut() = on.then(VecDeque::new));
}

pub fn is_scripted() -> bool {
    ANSWERS.with(|a| a.borrow().is_some())
}

/// Prepare the answer for the next dialog.
pub fn answer(path: PathBuf) {
    ANSWERS.with(|a| {
        if let Some(q) = a.borrow_mut().as_mut() {
            q.push_back(path);
        }
    });
}

/// `Some(answer)` while scripted; the inner `None` means "cancelled".
fn scripted() -> Option<Option<PathBuf>> {
    ANSWERS.with(|a| a.borrow_mut().as_mut().map(|q| q.pop_front()))
}

pub fn pick_file(filter: Option<(&str, &[&str])>) -> Option<PathBuf> {
    if let Some(a) = scripted() {
        return a;
    }
    let mut d = rfd::FileDialog::new();
    if let Some((name, extensions)) = filter {
        d = d.add_filter(name, extensions);
    }
    d.pick_file()
}

pub fn save_file(filter: (&str, &[&str]), name: &str) -> Option<PathBuf> {
    if let Some(a) = scripted() {
        return a;
    }
    rfd::FileDialog::new().add_filter(filter.0, filter.1).set_file_name(name).save_file()
}

pub fn pick_folder(title: &str) -> Option<PathBuf> {
    if let Some(a) = scripted() {
        return a;
    }
    rfd::FileDialog::new().set_title(title).pick_folder()
}

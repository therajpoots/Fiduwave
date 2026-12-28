//! Collects every `tutorials/*.tour` file into a list that is compiled into the program.

use std::fmt::Write as _;
use std::path::Path;

fn main() {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join("..").join("tutorials");
    println!("cargo:rerun-if-changed={}", folder.display());
    let mut files: Vec<_> = std::fs::read_dir(&folder)
        .map(|entries| entries.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "tour")).collect())
        .unwrap_or_default();
    files.sort();
    let mut list = String::from("pub static SOURCES: &[(&str, &str)] = &[\n");
    for file in &files {
        println!("cargo:rerun-if-changed={}", file.display());
        let id = file.file_stem().unwrap().to_string_lossy();
        let path = file.canonicalize().unwrap().display().to_string().replace("\\\\?\\", "");
        writeln!(list, "    ({id:?}, include_str!({path:?})),").unwrap();
    }
    list.push_str("];\n");
    let out = Path::new(&std::env::var("OUT_DIR").unwrap()).join("sources.rs");
    std::fs::write(out, list).unwrap();
}

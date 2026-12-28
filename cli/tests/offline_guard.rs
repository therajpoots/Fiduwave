//! Fixed decision 1: fully offline. The build fails if any networking crate enters the dependency
//! tree that is compiled for this machine (the lock file also lists other platforms' crates, so the
//! resolved tree from `cargo tree` is what is checked).

use std::path::PathBuf;
use std::process::Command;

const DENY: &[&str] = &[
    "reqwest",
    "hyper",
    "ureq",
    "curl",
    "isahc",
    "surf",
    "attohttpc",
    "tokio-tungstenite",
    "tungstenite",
    "websocket",
    "openssl",
    "native-tls",
    "rustls",
    "mio",
    "tokio",
    "async-std",
    "quinn",
    "h2",
    "http-body",
    "socket2",
    "trust-dns",
    "hickory",
    "lsl",
    "zmq",
    "mqtt",
    "libssh",
    "ssh2",
    "ftp",
    "smtp",
    "lettre",
    "sentry",
    "opentelemetry",
    "zbus",
    "ashpd",
];

#[test]
fn no_networking_crates_in_the_compiled_dependency_tree() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..");
    let cargo = std::env::var("CARGO").unwrap_or_else(|_| "cargo".into());
    let out = Command::new(cargo).args(["tree", "-e", "normal", "--prefix", "none", "--workspace"]).current_dir(&root).output();
    let out = match out {
        Ok(o) if o.status.success() => String::from_utf8_lossy(&o.stdout).to_string(),
        Ok(o) => panic!("cargo tree failed: {}", String::from_utf8_lossy(&o.stderr)),
        Err(e) => panic!("cannot run cargo tree: {e}"),
    };
    let mut names: Vec<String> = out.lines().filter_map(|l| l.split_whitespace().next().map(|s| s.to_string())).collect();
    names.sort();
    names.dedup();
    let offenders: Vec<&String> = names.iter().filter(|n| DENY.iter().any(|d| n.as_str() == *d || n.starts_with(&format!("{d}-")))).collect();
    assert!(offenders.is_empty(), "networking crates found in the compiled dependency tree: {offenders:?}");
    assert!(names.len() > 20, "unexpectedly short dependency list: {}", names.len());
}

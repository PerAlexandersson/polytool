//! Build script.
//!
//! - Embeds the abbreviated Git commit of the last change to the Polytool
//!   directory (two levels above this crate), or `POLYTOOL_GIT_COMMIT`, as the
//!   `POLYTOOL_GIT_COMMIT` environment variable for `--version` output.
//!
//! Only this small crate reruns its build script after a commit; the CLI and
//! the MCP server depend on it, the library crates do not.

use std::env;
use std::path::Path;
use std::process::Command;

const ABBREVIATED_COMMIT_LENGTH: usize = 12;

fn normalized_commit(value: &str) -> Option<String> {
    let value = value.trim();
    if value.len() < ABBREVIATED_COMMIT_LENGTH
        || !value.bytes().all(|byte| byte.is_ascii_hexdigit())
    {
        return None;
    }
    Some(value[..ABBREVIATED_COMMIT_LENGTH].to_ascii_lowercase())
}

fn git_output(directory: &Path, args: &[&str]) -> Option<String> {
    let output = Command::new("git")
        .arg("-C")
        .arg(directory)
        .args(args)
        .output()
        .ok()?;
    if !output.status.success() {
        return None;
    }
    String::from_utf8(output.stdout).ok()
}

fn git_commit(polytool_directory: &Path) -> Option<String> {
    git_output(
        polytool_directory,
        &["ls-files", "--error-unmatch", "Cargo.toml"],
    )?;
    normalized_commit(&git_output(
        polytool_directory,
        &["log", "-1", "--format=%H", "--", "."],
    )?)
}

fn track_git_ref(polytool_directory: &Path) {
    let Some(head_path) = git_output(polytool_directory, &["rev-parse", "--git-path", "HEAD"])
    else {
        return;
    };
    println!("cargo:rerun-if-changed={}", head_path.trim());

    if let Some(reference) = git_output(polytool_directory, &["symbolic-ref", "-q", "HEAD"])
        .and_then(|reference| {
            git_output(
                polytool_directory,
                &["rev-parse", "--git-path", reference.trim()],
            )
        })
    {
        println!("cargo:rerun-if-changed={}", reference.trim());
    }

    if let Some(packed_refs) = git_output(
        polytool_directory,
        &["rev-parse", "--git-path", "packed-refs"],
    ) {
        println!("cargo:rerun-if-changed={}", packed_refs.trim());
    }
}

/// Rust string literal for `value` (`Debug` escaping is valid literal syntax).
fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=POLYTOOL_GIT_COMMIT");
    let manifest_dir = env::var_os("CARGO_MANIFEST_DIR")
        .map(std::path::PathBuf::from)
        .expect("Cargo sets CARGO_MANIFEST_DIR for build scripts");
    // This crate is `crates/polytool-version` of the Polytool directory.
    let polytool_directory = manifest_dir
        .ancestors()
        .nth(2)
        .expect("the crate lives two levels below the Polytool directory");
    let commit = match env::var("POLYTOOL_GIT_COMMIT") {
        Ok(value) => normalized_commit(&value),
        Err(_) => {
            track_git_ref(polytool_directory);
            git_commit(polytool_directory)
        }
    };
    println!(
        "cargo:rustc-env=POLYTOOL_GIT_COMMIT={}",
        commit.as_deref().unwrap_or("")
    );
}

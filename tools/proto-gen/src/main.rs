//! Generates the protobuf code checked in under `crates/*/src/proto`.
//!
//! The code is checked in so that building the crates does not need `protoc`.
//! After changing a `.proto` file, install `protoc` and run
//! `cargo run -p proto-gen`. With `--check`, no file is written, and the
//! command fails if the checked-in code is out of date.

use std::error::Error;
use std::path::Path;
use std::{env, fs};

/// Directory, relative to the workspace root, and names of its `.proto` files.
const PROTOS: [(&str, &[&str]); 2] = [
    ("crates/fhe-math/src/proto", &["rq"]),
    ("crates/fhe/src/proto", &["bfv", "mbfv"]),
];

fn main() -> Result<(), Box<dyn Error>> {
    let check = match env::args().skip(1).collect::<Vec<_>>().as_slice() {
        [] => false,
        [arg] if arg == "--check" => true,
        _ => return Err("usage: proto-gen [--check]".into()),
    };
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");

    // Generate elsewhere first, so that `--check` leaves the sources alone.
    let out_dir = env::temp_dir().join(format!("proto-gen-{}", std::process::id()));
    fs::create_dir_all(&out_dir)?;

    let mut outdated = Vec::new();
    for (dir_name, names) in PROTOS {
        let dir = root.join(dir_name);
        for name in names {
            let generated = generate(&dir, name, &out_dir)?;
            let path = dir.join(format!("{name}.rs"));
            if !check {
                fs::write(&path, generated)?;
            } else if fs::read_to_string(&path)? != generated {
                outdated.push(format!("{dir_name}/{name}.rs"));
            }
        }
    }

    fs::remove_dir_all(&out_dir)?;

    if outdated.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "run `cargo run -p proto-gen` to update {}",
            outdated.join(", ")
        )
        .into())
    }
}

/// Returns the Rust code for `{name}.proto`, whose package is `fhers.{name}`.
fn generate(dir: &Path, name: &str, out_dir: &Path) -> Result<String, Box<dyn Error>> {
    prost_build::Config::new()
        .out_dir(out_dir)
        .compile_protos(&[dir.join(format!("{name}.proto"))], &[dir])?;
    Ok(fs::read_to_string(
        out_dir.join(format!("fhers.{name}.rs")),
    )?)
}

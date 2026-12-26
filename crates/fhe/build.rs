#![allow(missing_docs)]

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let proto_paths = ["src/proto/bfv.proto", "src/proto/mbfv.proto"];
    let proto_dir = "src/proto";

    for proto_path in proto_paths {
        println!("cargo:rerun-if-changed={proto_path}");
    }

    let mut config = prost_build::Config::new();
    config.compile_protos(&proto_paths, &[proto_dir])?;
    Ok(())
}

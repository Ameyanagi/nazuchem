// SPDX-License-Identifier: MIT OR Apache-2.0
// Origin: original
// Source: Nazuchem | crates/nazuchem-s2n/build.rs | compressed-tables feature

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    #[cfg(feature = "compressed-tables")]
    {
        let source = "src/data/retained_fused_graph_templates.json";
        println!("cargo:rerun-if-changed={source}");
        let json = std::fs::read(source).expect("read the retained graph templates");
        let out = std::path::PathBuf::from(std::env::var_os("OUT_DIR").expect("OUT_DIR"));
        std::fs::write(
            out.join("retained-graphs.deflate"),
            miniz_oxide::deflate::compress_to_vec(&json, 10),
        )
        .expect("write compressed retained graph templates");
    }
}

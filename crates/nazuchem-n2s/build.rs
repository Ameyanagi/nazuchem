// SPDX-License-Identifier: MIT
// Origin: original
// Source: Nazuchem | crates/nazuchem-n2s/build.rs | compressed-tables feature

//! With the `compressed-tables` feature, deflates the automaton tables for
//! `automaton.rs` to embed and inflate on first use.
fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    #[cfg(feature = "compressed-tables")]
    {
        let source = "resources/automata.bin";
        println!("cargo:rerun-if-changed={source}");
        let tables = std::fs::read(source).expect("read the automaton tables");
        println!("cargo:rustc-env=NAZUCHEM_AUTOMATA_BYTES={}", tables.len());
        let packed = std::path::Path::new(&std::env::var_os("OUT_DIR").expect("OUT_DIR"))
            .join("automata.bin.deflate");
        std::fs::write(packed, miniz_oxide::deflate::compress_to_vec(&tables, 9))
            .expect("write the deflated automaton tables");
    }
}

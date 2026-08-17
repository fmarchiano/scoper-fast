fn main() {
    if let Ok(conda_prefix) = std::env::var("CONDA_PREFIX") {
        println!("cargo:rustc-link-search=native={}/lib", conda_prefix);
    }
}

fn main() {
    let argv: Vec<String> = std::env::args().collect();
    std::process::exit(kmc_rs::kmc_tools::main(&argv));
}

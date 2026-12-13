fn main() {
    let argv: Vec<String> = std::env::args().collect();
    std::process::exit(kmc_rs::kmc_dump::main(&argv));
}

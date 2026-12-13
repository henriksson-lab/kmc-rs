fn main() {
    let argv: Vec<String> = std::env::args().collect();
    std::process::exit(kmc_rs::kmc_dump_sample::main(&argv));
}

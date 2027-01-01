mod common;

fn main() {
    std::process::exit(common::run(kmc_rs::kmc_dump::main));
}

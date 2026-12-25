# Verification

## Testing and translation audit

```sh
cargo test --locked --features cli
```

To audit against the pinned source, clone KMC into `KMC/` and run the [CCC inventory script](scripts/ccc_inventory.py). It inventories headers and writes the source-file map, dependency order, and translation coverage. Historical reports and the explicit mapping live in [analysis/ccc](analysis/ccc).

```sh
git clone --no-checkout https://github.com/refresh-bio/KMC.git KMC
git -C KMC checkout --detach 00f126469e43762632edd33b9235be1777c8b1d2

reports=$(mktemp -d)
python3 scripts/ccc_inventory.py --ccc /path/to/ccc-rs --out "$reports"
```

To verify semantic compatibility, compare databases from the same input and options.

```sh
target/release/kmc_tools -t8 -hp compare cpp-counts rust-counts
```

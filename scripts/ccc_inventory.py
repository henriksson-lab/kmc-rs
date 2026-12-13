#!/usr/bin/env python3
"""Inventory KMC's C++ files and generate CCC translation reports."""

import argparse
from collections import defaultdict
import csv
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[1]
COMPONENTS = {
    "kmc_api": ("KMC/kmc_api", "src/kmc_api.rs"),
    "kmc_cli": ("KMC/kmc_CLI", "src/kmc_cli.rs"),
    "kmc_core": ("KMC/kmc_core", "src/kmc_core.rs"),
    "kmc_dump": ("KMC/kmc_dump", "src/kmc_dump.rs"),
    "kmc_dump_sample": ("KMC/kmc_dump_sample", "src/kmc_dump_sample.rs"),
    "kmc_tools": ("KMC/kmc_tools", "src/kmc_tools.rs"),
    "nthash": ("KMC/kmc_core/libs/ntHash", "src/nthash.rs"),
    "py_kmc_api": ("KMC/py_kmc_api", "src/py_kmc_api.rs"),
}
CPP_EXTENSIONS = {".cpp", ".cc", ".cxx", ".h", ".hh", ".hpp", ".hxx", ".inl", ".tpp"}
ORIGINAL_DOC = re.compile(r'^#\[doc = "Original function: (.+) \((KMC/[^:]+):(\d+)\)"\]$')


def doc_link_entries(rust_functions, cpp_functions):
    cpp_by_file_and_name = defaultdict(list)
    for function in cpp_functions:
        location = function["location"]
        bare_name = function["name"].rsplit("::", 1)[-1]
        cpp_by_file_and_name[location["file"], bare_name].append(function)

    rust_sources = {}
    for function in rust_functions:
        location = function["location"]
        path = location["file"]
        if path not in rust_sources:
            rust_sources[path] = (ROOT / path).read_text(encoding="utf-8").splitlines()
        lines = rust_sources[path]
        for index in range(location["line_start"] - 2, -1, -1):
            line = lines[index].strip()
            doc = ORIGINAL_DOC.fullmatch(line)
            if doc:
                original_name, source, line_number = doc.groups()
                bare_name = original_name.rsplit("::", 1)[-1]
                candidates = cpp_by_file_and_name[source, bare_name]
                exact = [f for f in candidates if f["location"]["line_start"] == int(line_number)]
                matches = exact or candidates
                if len(matches) == 1:
                    original = matches[0]
                    yield {
                        "rust": function["name"],
                        "rust_path": path,
                        "rust_line": location["line_start"],
                        "other": original["name"],
                        "other_path": source,
                        "other_line": original["location"]["line_start"],
                    }
                break
            if not line.startswith(("#[", "///", "//!", "//", "]", ")]")):
                break


def inventory(ccc, components, output_dir):
    def run(*args, stdout=None):
        subprocess.run([ccc, *args], cwd=ROOT, check=True, stdout=stdout, text=True)

    def report(*args):
        return json.loads(subprocess.check_output([ccc, *args], cwd=ROOT, text=True))

    functions = []
    structs = []
    source_files = []
    schema_version = None
    for component in components:
        cpp_dir, rust_module = COMPONENTS[component]
        source_dir = ROOT / cpp_dir
        if not source_dir.is_dir():
            raise SystemExit(f"Missing upstream component directory {source_dir}")
        for path in sorted(source_dir.rglob("*")):
            if "libs" in path.relative_to(source_dir).parts:
                continue
            if not path.is_file() or path.suffix.lower() not in CPP_EXTENSIONS:
                continue
            source = path.relative_to(ROOT).as_posix()
            current = report("analyze", source, "-l", "cpp")
            if schema_version is None:
                schema_version = current["schema_version"]
            source_files.append(
                (component, source, rust_module, len(current["functions"]))
            )
            functions.extend(current["functions"])
            structs.extend(current.get("structs", []))

    if not source_files:
        raise SystemExit("No C++ sources were found")

    output_dir.mkdir(parents=True, exist_ok=True)
    cpp = output_dir / "cpp.json"
    rust = output_dir / "rust.json"
    mapping = output_dir / "mapping.toml"
    order = output_dir / "order.csv"
    annotated = output_dir / "order.annotated.csv"

    with (output_dir / "sources.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(("component", "cpp_path", "rust_path", "cpp_functions"))
        writer.writerows(source_files)
    with cpp.open("w", encoding="utf-8") as file:
        json.dump(
            {
                "schema_version": schema_version,
                "language": "cpp",
                "source_file": "KMC",
                "source_hash": "",
                "functions": functions,
                "structs": structs,
            },
            file,
        )
        file.write("\n")

    # The Rust CLI binary adapters do not own any translated functions.
    run("analyze", "src", "-l", "rust", "-o", rust)
    rust_functions = json.loads(rust.read_text(encoding="utf-8"))["functions"]
    with mapping.open("w", encoding="utf-8") as file:
        file.write((ROOT / "analysis" / "ccc" / "ccc_mapping.toml").read_text(encoding="utf-8"))
        file.write("\n# Additional pairs derived from Rust source doc links.\n")
        for entry in doc_link_entries(rust_functions, functions):
            file.write("\n[[entries]]\n")
            for key, value in entry.items():
                file.write(f"{key} = {json.dumps(value)}\n")

    run("order", cpp, "-o", order)
    run(
        "order-annotate",
        order,
        "--source",
        cpp,
        "--rust",
        rust,
        "--mapping",
        mapping,
        "-o",
        annotated,
    )
    with (output_dir / "missing.json").open("w", encoding="utf-8") as file:
        run(
            "missing",
            rust,
            cpp,
            "--mapping",
            mapping,
            "--format",
            "json",
            stdout=file,
        )

    print(f"Inventoried {len(source_files)} C++ files and {len(functions)} functions")
    print(f"Reports written to {output_dir}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="directory for generated reports")
    parser.add_argument(
        "--ccc",
        default=os.getenv("CCC") or "ccc-rs",
        help="CCC executable, defaulting to CCC or ccc-rs on PATH",
    )
    parser.add_argument(
        "components",
        nargs="*",
        metavar="COMPONENT",
        help=f"include only these components ({', '.join(COMPONENTS)})",
    )
    args = parser.parse_args()
    unknown = set(args.components) - COMPONENTS.keys()
    if unknown:
        parser.error(f"unknown component: {', '.join(sorted(unknown))}")

    ccc = shutil.which(args.ccc)
    if ccc is None:
        parser.error(f"CCC executable not found: {args.ccc}")
    components = tuple(dict.fromkeys(args.components)) or COMPONENTS
    inventory(str(Path(ccc).resolve()), components, args.out.resolve())


if __name__ == "__main__":
    main()

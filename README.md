# oxbow <a href="https://github.com/wjixiang/oxbow"><img align="right" src="./docs/_static/logo.svg" height="38"></img></a>

[![crates.io](https://img.shields.io/crates/v/oxbow.svg)](https://crates.io/crates/oxbow)
[![docs.rs](https://docs.rs/oxbow/badge.svg)](https://docs.rs/oxbow/)
[![CI](https://github.com/wjixiang/oxbow/actions/workflows/ci.yml/badge.svg)](https://github.com/wjixiang/oxbow/actions/workflows/ci.yml)

> **Note:** This is an independent fork of [abdenlab/oxbow](https://github.com/abdenlab/oxbow), focused exclusively on the Rust library. Python (`py-oxbow`) and R (`r-oxbow`) bindings have been removed.

Oxbow is a genomic data I/O library that models and translates next-generation sequencing (NGS) file formats into Apache [Arrow](https://arrow.apache.org/) representations, opening up genomic data to a richer ecosystem of computational tools.

Oxbow makes extensive use of the [`noodles`](https://github.com/zaeleus/noodles) and [`bigtools`](https://github.com/jackh726/bigtools) crates to parse genomic file formats.

## Differences from Upstream

This fork strips the multi-language monorepo structure of the upstream project and focuses on the Rust core:

- Removed `py-oxbow` (Python bindings via PyO3/maturin)
- Removed `r-oxbow` (R bindings via rextendr)
- Added async scanner support (`AsyncScanner` trait with tokio/futures) for FASTA, FASTQ, GFF, SAM, BAM, BCF, and VCF
- Added coordinate system abstractions (`CoordSystem`, `Region`)
- Removed Read the Docs config; documentation lives on [docs.rs](https://docs.rs/oxbow/)

## Installation

Add oxbow to your `Cargo.toml`:

```toml
[dependencies]
oxbow = "0.8"
```

Or install from source:

```bash
git clone https://github.com/wjixiang/oxbow.git
cd oxbow
cargo build --release
```

## Documentation

- [docs.rs/oxbow](https://docs.rs/oxbow/) — API documentation
- [docs/](./docs/) — Project documentation (coordinate systems, examples, etc.)

## Supported Formats

| Format | Read | Index |
| ------ | ---- | ----- |
| BAM    | ✓    | ✓     |
| SAM    | ✓    | —     |
| CRAM   | ✓    | ✓     |
| VCF    | ✓    | ✓     |
| BCF    | ✓    | ✓     |
| BED    | ✓    | ✓     |
| GFF    | ✓    | —     |
| GTF    | ✓    | —     |
| FASTA  | ✓    | —     |
| FASTQ  | ✓    | —     |
| BigWig | ✓    | ✓     |
| BigBed | ✓    | ✓     |

## Contributing

Want to contribute? See the [contributing guide](docs/contributing-guide/).

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or [MIT license](LICENSE-MIT) at your option.
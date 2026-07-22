# oxbow <a href="https://github.com/wjixiang/oxbow"><img align="right" src="./docs/_static/logo.svg" height="38"></img></a>
[![DOI](https://zenodo.org/badge/641466193.svg)](https://zenodo.org/doi/10.5281/zenodo.10573864)
[![crates.io](https://img.shields.io/crates/v/oxbow.svg)](https://crates.io/crates/oxbow)
[![docs.rs](https://docs.rs/oxbow/badge.svg)](https://docs.rs/oxbow/)

Oxbow is a genomic data I/O library that models and translates next-generation sequencing (NGS) file formats into Apache [Arrow](https://arrow.apache.org/) representations, opening up genomic data to a richer ecosystem of computational tools.

Oxbow makes extensive use of the [`noodles`](https://github.com/zaeleus/noodles) and [`bigtools`](https://github.com/jackh726/bigtools) crates to parse genomic file formats.

## Installation

Add oxbow to your `Cargo.toml`:

```toml
[dependencies]
oxbow = "0.8"
```

Or install the CLI:

```sh
cargo install oxbow
```

## Documentation

- [docs.rs/oxbow](https://docs.rs/oxbow/) — API documentation

## Supported Formats

| Format | Read | Index |
|--------|------|-------|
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
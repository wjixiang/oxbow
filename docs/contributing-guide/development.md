# Development

Oxbow is a Rust library that makes extensive use of the [`noodles`](https://github.com/zaeleus/noodles) and [`bigtools`](https://github.com/jackh726/bigtools) crates to parse genomic file formats.

## Prerequisites

Ensure you have Rust installed on your system. You can install Rust using [`rustup`](https://rustup.rs/):

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

## Building

Navigate to the `oxbow` directory and build using `cargo`:

```bash
cd oxbow
cargo build  # --release (for non-debug build)
```

## Linting and Formatting

[Clippy](https://doc.rust-lang.org/stable/clippy/index.html) is a Rust linter:

```bash
cargo clippy
```

Format source files using `rustfmt`:

```bash
cargo fmt
```

## Running Tests

Tests require fixture data files. Download them first:

```bash
cd fixtures && wget -i list.txt
```

Then run tests:

```bash
cargo test
```
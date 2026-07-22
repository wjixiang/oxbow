# Installation

Oxbow is a Rust library for genomic data I/O, translating NGS file formats into Apache Arrow representations.

::::{tab-set}

:::{tab-item} Crates.io
To use oxbow in your Rust project, add oxbow to your `Cargo.toml` or run:

```sh
cargo add oxbow
```
:::

:::{tab-item} From Source
To build and install the library from source, you will first need a working [Rust toolchain](https://rustup.rs/).

Clone the repository from GitHub:

```bash
git clone https://github.com/wjixiang/oxbow.git
```

The Rust library is located in the `oxbow` directory. Navigate to it and build the library using `cargo`:

```bash
cd oxbow
cargo build --release
```

To install the library system-wide, run:

```bash
cargo install --path .
```

:::

::::
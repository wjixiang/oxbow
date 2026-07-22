# Documentation

Documentation is managed with the [Sphinx](https://www.sphinx-doc.org/) documentation system and uses [MyST Markdown](https://mystmd.org/) and the [Sphinx Book theme](https://sphinx-book-theme.readthedocs.io/).

> **Note:** The original documentation build relied on the Python (`py-oxbow`) environment. For this fork, the documentation build setup needs to be reconfigured. Contributions to set up a Rust-only doc build are welcome.

To build the docs once:
```sh
sphinx-build docs docs/_build/html
```

To run a live-reload server:
```sh
sphinx-autobuild docs docs/_build/html
```
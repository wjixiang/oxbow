# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

from __future__ import annotations

import os
from datetime import datetime

import toml

# -- Project information -----------------------------------------------------

project = "oxbow"
copyright = f"2023-{datetime.now().year}, Oxbow Developers"
author = "Oxbow Developers"

cargo_toml_path = os.path.join(os.path.dirname(__file__), "..", "oxbow", "Cargo.toml")
with open(cargo_toml_path, "r") as f:
    cargo_toml = toml.load(f)
crate_version = cargo_toml.get("package", {}).get("version", "unknown")

# -- General configuration ---------------------------------------------------

extensions = [
    "myst_nb",
    "sphinx.ext.mathjax",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx_copybutton",
    "sphinx_design",
]

# Add any paths that contain templates here, relative to this directory.
templates_path = ["_templates"]

# Include both markdown and rst files
source_suffix = [".rst", ".md"]

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = [
    "_build",
    "jupyter_execute",
    "**/data/README.md",
    "**.ipynb_checkpoints",
    "Thumbs.db",
    ".DS_Store",
    ".env",
]


# -- Options for HTML output -------------------------------------------------

html_context = {"version": f"Rust: v{crate_version}"}
html_theme = "sphinx_book_theme"
html_theme_options = {
    "logo": {
        "image_light": "_static/oxbow-logo-wide-black.svg",
        "image_dark": "_static/oxbow-logo-wide-white.svg",
    },
    "repository_url": "https://github.com/wjixiang/oxbow",
    "use_repository_button": True,
    "home_page_in_toc": True,
    "primary_sidebar_end": ["version"],
}
html_favicon = "_static/favicon.ico"

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory.  They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path: list[str] = ["_static"]
html_css_files: list[str] = ["style.css"]


# -- Extension configuration -------------------------------------------------
myst_enable_extensions = [
    "colon_fence",
    "deflist",
]

nb_execution_mode = "off"
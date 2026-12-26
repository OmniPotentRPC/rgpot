#!/usr/bin/env python3

import os
import sys

# -- Path setup --------------------------------------------------------------
sys.path.insert(0, os.path.abspath("../../subprojects/doxyrest/sphinx"))

# -- Project information -----------------------------------------------------
project = "rgpot"
copyright = "2025--present, rgpot developers"
author = "Rohit Goswami"
# [[[cog import rgpot_version as v; cog.outl(f'version = "{v.VERSION}"'); cog.outl(f'release = "{v.VERSION}"')]]]
version = "3.10.0"
release = "3.10.0"
# [[[end]]]
# Navbar falls back to html_logo when light_logo/dark_logo are unset.
html_logo = "_static/logo-light.svg"
html_favicon = "_static/favicons/favicon.svg"

# -- General configuration ---------------------------------------------------
extensions = [
    "doxyrest",
    "cpplexer",
    "sphinxcontrib_rust",
    "sphinx_rustdoc_postprocess",
    "meerkat.sphinx_site",
]

templates_path = ["_templates"]
exclude_patterns = []

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("https://numpy.org/doc/stable", None),
    "eon": ("https://eondocs.org", None),
}

# -- sphinxcontrib-rust configuration ----------------------------------------
rust_crates = {
    "rgpot_core": os.path.abspath("../../rgpot-core/"),
    "rgpot_pair": os.path.abspath("../../rgpot-pair/"),
}
rust_doc_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "crates")
rust_rustdoc_fmt = "rst"
rust_generate_mode = "always"

# -- sphinx-rustdoc-postprocess configuration --------------------------------
rustdoc_postprocess_toctree_target = "api/index.rst"
rustdoc_postprocess_toctree_rst = """
Rust API (``rgpot-core`` and ``rgpot-pair``)
---------------------------------------------

.. toctree::
   :maxdepth: 2

   ../crates/rgpot_core/lib
   ../crates/rgpot_pair/lib
"""

# -- Options for HTML output -------------------------------------------------
html_theme_options = {
    "show_ai_links": False,
    "github_url": "https://github.com/OmniPotentRPC/rgpot",
    "accent_color": "teal",
    "dark_code": True,
    "globaltoc_expand_depth": 1,
    # Shibuya toggles .light-logo / .dark-logo with color mode (paths via pathto).
    "light_logo": "_static/logo-light.svg",
    "dark_logo": "_static/logo-dark.svg",
}

html_baseurl = "https://rgpot.rgoswami.me/"
sitemap_url_scheme = "{link}"

html_extra_path = [
    "../../llms.txt",
    "../../llms-full.txt",
]

html_css_files = [
    "custom.css",
]


def _doxyrest_unrendered(app, env, node, contnode):
    """Render a Doxygen link to a page doxyrest does not write as plain text.

    Doxyrest writes no page for source listings, Fortran derived types or
    undocumented private members, but still links to them.
    """
    if node.get("refdomain") == "std" and node.get("reftarget", "").startswith("doxid-"):
        return contnode
    return None


def setup(app):
    from pygments.lexers.special import TextLexer

    # Pygments has no LAMMPS input lexer.
    app.add_lexer("lammps", TextLexer)
    app.connect("missing-reference", _doxyrest_unrendered)

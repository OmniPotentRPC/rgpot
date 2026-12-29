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
version = "3.9.0"
release = "3.9.0"
# [[[end]]]
# Navbar falls back to html_logo when light_logo/dark_logo are unset.
html_logo = "_static/logo-light.svg"
html_favicon = "_static/favicons/favicon.svg"

# -- General configuration ---------------------------------------------------
extensions = [
    "doxyrest",
    "cpplexer",
    "myst_parser",
    "sphinx.ext.intersphinx",
    "sphinx_sitemap",
    "sphinxcontrib_rust",
    "sphinx_rustdoc_postprocess",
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
html_theme = "shibuya"
html_static_path = ["_static"]

html_theme_options = {
    "github_url": "https://github.com/OmniPotentRPC/rgpot",
    "accent_color": "teal",
    "dark_code": True,
    "globaltoc_expand_depth": 1,
    # Shibuya toggles .light-logo / .dark-logo with color mode (paths via pathto).
    "light_logo": "_static/logo-light.svg",
    "dark_logo": "_static/logo-dark.svg",
    # Shared Ecosystem list. Same order, titles, URLs, and summaries on every
    # site. A site drops its own row. This copy keeps rgpot so the list is whole.
    "nav_links": [
        {
            "title": "Ecosystem",
            "children": [
                {
                    "title": "eOn",
                    "url": "https://eondocs.org",
                    "summary": "Saddle point finding on potential energy surfaces",
                },
                {
                    "title": "rgpot",
                    "url": "https://rgpot.rgoswami.me",
                    "summary": "Potential-energy library and Cap'n Proto RPC server",
                },
                {
                    "title": "rgmin",
                    "url": "https://rgmin.rgoswami.me/",
                    "summary": "Local minimization over eindir objectives",
                },
                {
                    "title": "rgsaddle",
                    "url": "https://rgsaddle.rgoswami.me/",
                    "summary": "Band and minimum-mode saddle mechanics over rgmin",
                },
                {
                    "title": "cpmdc",
                    "url": "https://cpmdc.rgoswami.me",
                    "summary": "C ABI layer for embedding OpenCPMD",
                },
                {
                    "title": "rgpycrumbs",
                    "url": "https://rgpycrumbs.rgoswami.me",
                    "summary": "Pure-Python computational library and CLI for chemical physics",
                },
                {
                    "title": "minimage",
                    "url": "https://lode-org.github.io/minimage",
                    "summary": "Minimum-image convention on a general parallelepiped",
                },
                {
                    "title": "linkcell",
                    "url": "https://linkcell.dseams.info/",
                    "summary": "Periodic linked-cell k-nearest neighbour search",
                },
                {
                    "title": "readcon",
                    "url": "https://lode-org.github.io/readcon-core",
                    "summary": "Reference implementation of versioned CON checkpoints",
                },
                {
                    "title": "readcon-db",
                    "url": "https://lode-org.github.io/readcon-db",
                    "summary": "Mmap-backed CON campaign corpus store",
                },
                {
                    "title": "readcon-ops",
                    "url": "https://readcon-ops-docs.pages.dev/",
                    "summary": "Comparisons and rigid alignment of coordinate frames",
                },
            ],
        },
    ],
}

html_context = {
    "source_type": "github",
    "source_user": "OmniPotentRPC",
    "source_repo": "rgpot",
    "source_version": "main",
    "source_docs_path": "/docs/orgmode/",
}

html_sidebars = {
    "**": [
        "sidebars/localtoc.html",
        "sidebars/repo-stats.html",
        "sidebars/edit-this-page.html",
    ],
}

html_baseurl = "https://rgpot.rgoswami.me/"
# Sphinx sets language to "en". The default sitemap scheme is
# {lang}{version}{link}, so every page would be published under /en/.
sitemap_url_scheme = "{link}"

html_extra_path = [
    "robots.txt",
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


def _manual_preview(app, pagename, templatename, context, doctree):
    """Give generated reference pages and the manual a shared preview."""
    import html
    import re

    from docutils import nodes

    meta = dict(context.get("meta") or {})
    if not meta.get("cover") and not meta.get("image"):
        meta["cover"] = html_baseurl + "_static/preview.png"
    if pagename == "index":
        meta["description"] = "Compute energies and forces through a common interface to molecular potentials. Call an in-process calculator or connect to a remote one."
    elif not meta.get("description"):
        title = context.get("title") or pagename.rsplit("/", 1)[-1]
        title = html.unescape(re.sub("<[^>]*>", "", title))
        meta["description"] = f"{title} in the {project} manual."
        if doctree is not None:
            for para in doctree.findall(nodes.paragraph):
                text = " ".join(para.astext().split())
                if len(text) >= 45:
                    if len(text) > 160:
                        text = text[:157].rsplit(" ", 1)[0] + "..."
                    meta["description"] = text
                    break
    context["meta"] = meta


def _link_org_chapter(app, pagename, templatename, context, doctree):
    """Point the edit link at the chapter, omitting generated reference pages."""
    from pathlib import Path

    chapter = Path(app.srcdir).parent / "orgmode" / f"{pagename}.org"
    if context.get("page_source_suffix"):
        context["page_source_suffix"] = ".org" if chapter.is_file() else None


def setup(app):
    app.connect("html-page-context", _link_org_chapter)
    app.connect("html-page-context", _manual_preview, priority=620)
    from pygments.lexers.special import TextLexer

    # Pygments has no LAMMPS input lexer.
    app.add_lexer("lammps", TextLexer)
    app.connect("missing-reference", _doxyrest_unrendered)

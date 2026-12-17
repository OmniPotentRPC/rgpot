#!/usr/bin/env python3

import json
import os
import sys

# -- Path setup --------------------------------------------------------------
sys.path.insert(0, os.path.abspath("../../subprojects/doxyrest/sphinx"))

# -- Project information -----------------------------------------------------
project = "rgpot"
copyright = "2025--present, rgpot developers"
author = "Rohit Goswami"
# [[[cog import rgpot_version as v; cog.outl(f'version = "{v.VERSION}"'); cog.outl(f'release = "{v.VERSION}"')]]]
version = "3.7.1"
release = "3.7.1"
# [[[end]]]
# Navbar falls back to html_logo when light_logo/dark_logo are unset.
html_logo = "_static/logo-light.svg"
html_favicon = "_static/favicons/favicon.svg"

# -- General configuration ---------------------------------------------------
extensions = [
    "doxyrest",
    "cpplexer",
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
}
rust_doc_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "crates")
rust_rustdoc_fmt = "rst"
rust_generate_mode = "always"

# -- sphinx-rustdoc-postprocess configuration --------------------------------
rustdoc_postprocess_toctree_target = "api/index.rst"
rustdoc_postprocess_toctree_rst = """
Rust API (``rgpot-core``)
-------------------------

.. toctree::
   :maxdepth: 2

   ../crates/rgpot_core/lib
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
    "nav_links": [
        {
            "title": "Ecosystem",
            "children": [
                {
                    "title": "Research Portal",
                    "url": "https://research.rgoswami.me/software/",
                    "summary": "Software portfolio, adoption stats, and papers",
                    "external": True,
                },
                {
                    "title": "SciMap",
                    "url": "https://scimap.rgoswami.me/",
                    "summary": "Interactive research & software map",
                    "external": True,
                },
                {
                    "title": "eOn",
                    "url": "https://eondocs.org/",
                    "summary": "Long-timescale atomistic kinetics and saddle searches",
                    "external": True,
                },
                {
                    "title": "GPRidge",
                    "url": "https://gpridge.rgoswami.me/",
                    "summary": "Gaussian-process surrogate saddle-point acceleration",
                    "external": True,
                },
                {
                    "title": "rgsafemath",
                    "url": "https://rgsafemath.rgoswami.me/",
                    "summary": "Certified IEEE-754 kernels & Q16.112 Ozaki-II GEMM",
                    "external": True,
                },
                {
                    "title": "d-SEAMS",
                    "url": "https://docs.dseams.info/",
                    "summary": "Deferred structural elucidation for molecular trajectories",
                    "external": True,
                },
                {
                    "title": "rgpycrumbs",
                    "url": "https://rgpycrumbs.rgoswami.me/",
                    "summary": "Reproducible scientific Python CLI & plotting helpers",
                    "external": True,
                },
                {
                    "title": "chemparseplot",
                    "url": "https://chemparseplot.rgoswami.me/",
                    "summary": "Publication plots for NEB, surfaces, and trajectories",
                    "external": True,
                },
                {
                    "title": "anneal",
                    "url": "https://anneal.rgoswami.me/",
                    "summary": "Bound-constrained global optimization and simulated annealing in Rust",
                    "external": True,
                },
                {
                    "title": "rsx-rs",
                    "url": "https://rsx.rgoswami.me/",
                    "summary": "Exact Gram and certified statistical genetics kernels",
                    "external": True,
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
    "source_docs_path": "/docs/source/",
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
sitemap_excludes = ["search.html", "genindex.html", "404.html"]
html_extra_path = ["robots.txt", "llms.txt", "llms-full.txt"]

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


_SITE_DESCRIPTION = (
    "Potential-energy library and Cap'n Proto RPC server for atomistic simulation codes."
)
_OG_IMAGE = "https://rgpot.rgoswami.me/_static/og-card.png"
_AUTHOR = {
    "@type": "Person",
    "@id": "https://research.rgoswami.me/#person",
    "name": "Rohit Goswami",
    "url": "https://research.rgoswami.me/",
    "email": "rgoswami@ieee.org",
    "identifier": "https://orcid.org/0000-0002-2393-8056",
    "sameAs": [
        "https://rgoswami.me/",
        "https://research.rgoswami.me/",
        "https://orcid.org/0000-0002-2393-8056",
        "https://github.com/HaoZeke",
        "https://scholar.google.com/citations?user=36gIdJMAAAAJ",
        "https://bsky.app/profile/rgoswami.me",
    ],
}


def _section_value(text, section, key):
    current = None
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            current = stripped
            continue
        if current == section and (
            stripped.startswith(key + " ") or stripped.startswith(key + "=")
        ):
            return stripped.split("=", 1)[1].strip().strip('"').strip("'")
    return ""


def _package_facts():
    cached = getattr(_package_facts, "cached", None)
    if cached is not None:
        return cached
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    cargo = open(os.path.join(root, "Cargo.toml"), encoding="utf-8").read()
    pyproject = open(os.path.join(root, "pyproject.toml"), encoding="utf-8").read()
    facts = {
        "version": _section_value(cargo, "[workspace.package]", "version") or release,
        "license": _section_value(cargo, "[workspace.package]", "license") or "MIT",
        "repository": _section_value(cargo, "[workspace.package]", "repository"),
        "description": _section_value(pyproject, "[project]", "description")
        or _SITE_DESCRIPTION,
    }
    _package_facts.cached = facts
    return facts


def _clip(text, limit=180):
    text = " ".join(text.split())
    if len(text) <= limit:
        return text
    cut = text[: limit - 3].rsplit(" ", 1)[0]
    return (cut or text[: limit - 3]) + "..."


def _page_description(doctree):
    if doctree is None:
        return _SITE_DESCRIPTION
    from docutils import nodes

    for node in doctree.findall(nodes.meta):
        if node.get("name") == "description" and node.get("content"):
            return _clip(str(node["content"]))
    for node in doctree.findall(nodes.paragraph):
        parent = node.parent
        if parent is not None and parent.tagname in ("entry", "footnote"):
            continue
        text = node.astext()
        if text.strip():
            return _clip(text)
    return _SITE_DESCRIPTION


def _canonical_url(base, pagename):
    root = base if base.endswith("/") else base + "/"
    if pagename in ("", "index"):
        return root
    return root + pagename + ".html"


def _jsonld():
    facts = _package_facts()
    return {
        "@context": "https://schema.org",
        "@graph": [
            _AUTHOR,
            {
                "@type": "SoftwareSourceCode",
                "name": project,
                "description": facts["description"],
                "version": facts["version"],
                "url": "https://rgpot.rgoswami.me/",
                "codeRepository": facts["repository"] or "https://github.com/OmniPotentRPC/rgpot",
                "license": "https://spdx.org/licenses/" + facts["license"],
                "programmingLanguage": ["Rust", "C++", "Python"],
                "author": {"@id": "https://research.rgoswami.me/#person"},
            },
        ],
    }


def _add_seo_context(app, pagename, templatename, context, doctree):
    title = context.get("title") or project
    context["seo_title"] = project if pagename == "index" else f"{title} | {project}"
    context["seo_description"] = _page_description(doctree)
    context["seo_url"] = _canonical_url(app.config.html_baseurl, pagename)
    context["seo_image"] = _OG_IMAGE
    payload = json.dumps(_jsonld(), ensure_ascii=True, separators=(",", ":"))
    context["seo_jsonld"] = payload.replace("<", "\\u003c")


def setup(app):
    from pygments.lexers.special import TextLexer

    # Pygments has no LAMMPS input lexer.
    app.add_lexer("lammps", TextLexer)
    app.connect("missing-reference", _doxyrest_unrendered)
    app.connect("html-page-context", _add_seo_context)

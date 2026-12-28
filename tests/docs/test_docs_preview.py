"""Exercise the page context used by both the manual and generated pages."""

from __future__ import annotations

import runpy
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

from docutils import nodes

SOURCE = Path(__file__).resolve().parents[2] / "docs" / "source"
with patch.object(sys, "path", sys.path.copy()):
    preview = runpy.run_path(str(SOURCE / "conf.py"))["_manual_preview"]


class ManualPreviewTest(unittest.TestCase):
    def test_home_uses_the_manual_cover(self):
        context = {}
        preview(None, "index", "page.html", context, None)
        meta = context["meta"]
        self.assertEqual(meta["cover"], "https://rgpot.rgoswami.me/_static/preview.png")
        self.assertTrue((SOURCE / "_static" / "preview.png").is_file())
        self.assertIn("energies and forces", meta["description"])

    def test_generated_page_without_a_doctree(self):
        context = {"title": "<code>Energy</code> &amp; forces"}
        preview(None, "api/calculator", "page.html", context, None)
        self.assertEqual(
            context["meta"]["description"], "Energy & forces in the rgpot manual."
        )

    def test_reference_text_skips_short_labels_and_wraps_at_a_word(self):
        text = "Calculators return the energy and the forces for a set of atomic positions."
        tree = nodes.container()
        tree += nodes.paragraph(text="Public methods")
        tree += nodes.paragraph(text="\n".join([text] * 4))
        context = {"title": "Calculator"}
        preview(None, "api/calculator", "page.html", context, tree)
        description = context["meta"]["description"]
        self.assertEqual(description, f"{text} {text}...")
        self.assertLessEqual(len(description), 160)

    def test_an_explicit_image_and_description_stay_together(self):
        meta = {"image": "calculator.png", "description": "Local and remote calculators."}
        original = meta.copy()
        context = {"meta": meta}
        preview(None, "api/calculator", "page.html", context, nodes.container())
        self.assertEqual(context["meta"], original)
        self.assertEqual(meta, original)

    def test_page_metadata_is_private_to_each_render(self):
        shared = {"cover": "custom.png"}
        for name in ("energy", "virial"):
            context = {"meta": shared}
            preview(None, "api/" + name, "page.html", context, None)
            self.assertEqual(context["meta"]["cover"], "custom.png")
            self.assertEqual(
                context["meta"]["description"], f"{name} in the rgpot manual."
            )
        self.assertEqual(shared, {"cover": "custom.png"})

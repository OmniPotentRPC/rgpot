# MIT License
# Copyright 2023--present rgpot developers

"""Open the generated EMT reference in Chromium and follow declaration links.

Run with uv run --no-project --with playwright python tests/docs/check_declaration_links.py
after building docs/build. Pass a different HTML root as the first argument.
"""

import shutil
import sys
from pathlib import Path

from playwright.sync_api import sync_playwright


def check_declarations(root: Path) -> None:
    url = (root / "api/class_EMT.html").resolve(strict=True).as_uri()
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(executable_path=shutil.which("chromium"))
        page = browser.new_page(viewport={"width": 360, "height": 780})
        # Keep the check offline, including the analytics endpoint.
        page.route("https://**", lambda route: route.abort())
        page.route("http://**", lambda route: route.abort())
        page.set_default_timeout(5000)
        page.goto(url)
        code = page.locator("pre .doxyrest-code-target").first
        fragment = code.get_attribute("id")
        assert fragment, "no declaration anchor in the class overview"

        def expect_target(anchor: str, selector: str) -> None:
            page.wait_for_function(
                """([anchor, selector]) => {
                    const marked = document.querySelectorAll(".doxyrest-target-highlight");
                    const target = document.querySelector(":target");
                    if (!target || target.id !== anchor || marked.length !== 1) return false;
                    if (marked[0] !== document.querySelector(selector)) return false;
                    const style = getComputedStyle(marked[0]);
                    return style.outlineStyle === "solid" && parseFloat(style.outlineWidth) > 0;
                }""",
                arg=[anchor, selector],
            )
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")

        # Force an initial navigation. A hash change alone misses the loading race.
        page.goto("about:blank")
        page.goto(f"{url}#{fragment}")
        expect_target(fragment, f"pre:has(#{fragment})")
        page.evaluate("location.hash = 'index-1'")
        expect_target("index-1", "#index-1 + pre")
        heading = "details-class-e-m-t"
        page.evaluate("id => { location.hash = id; }", heading)
        expect_target(heading, f"#{heading} + h2")
        page.go_back()
        expect_target("index-1", "#index-1 + pre")
        page.go_forward()
        expect_target(heading, f"#{heading} + h2")
        page.evaluate("location.hash = 'no-such-declaration'")
        page.wait_for_function("!document.querySelector('.doxyrest-target-highlight')")
        browser.close()


if __name__ == "__main__":
    check_declarations(Path(sys.argv[1]) if len(sys.argv) > 1 else Path("docs/build"))

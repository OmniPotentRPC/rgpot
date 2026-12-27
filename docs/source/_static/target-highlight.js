// MIT License
// Copyright 2023--present rgpot developers

// Doxyrest places an anchor before a declaration or inside its code block.
// Move the highlight with the URL fragment, including browser history changes.
(() => {
  const selector = "pre, table, a, h2, h3, h4, h5, h6";
  let current;

  function declaration(target) {
    if (target?.matches("div")) target = target.firstElementChild;
    if (target?.matches(selector)) return target;
    if (!target?.matches("span")) return null;
    const code = target.closest("pre");
    if (code) return code;
    while (target.parentElement?.matches("span")) target = target.parentElement;
    let next = target.nextElementSibling;
    while (next?.matches("span")) next = next.nextElementSibling;
    return next?.matches(selector) ? next : null;
  }

  function highlight() {
    current?.classList.remove("doxyrest-target-highlight");
    current = declaration(document.querySelector(":target"));
    current?.classList.add("doxyrest-target-highlight");
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", highlight, { once: true });
  } else {
    highlight();
  }
  // The browser can resolve the initial fragment after DOMContentLoaded.
  window.addEventListener("pageshow", highlight);
  window.addEventListener("hashchange", highlight);
})();

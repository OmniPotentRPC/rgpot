The Python helper in `tools/aoti` loads compiled models on systems that refuse an executable stack. It prepares a temporary copy for the loader and leaves the original archive and weights intact.

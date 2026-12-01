The Context7 docs workflow publishes Markdown for Context7, which reads
Markdown and RST but not Org. It runs on a push to develop. A run whose
ref is not develop fails, so a manual run from another branch does not
publish. It installs the linux-64 Emacs package recorded in pixi.lock
(Emacs 30.2 with Org 9.7.11). `scripts/org_to_md.sh` exports a tracked
Org file when its Markdown path is not already tracked. The Org
Markdown exporter drops `#+begin_export rst` blocks. An export with no
non-whitespace text is left out. On this Org,
`docs/orgmode/code_of_conduct.org` sets `toc:nil` and its body is only an
rst include, so the export is one newline and that page is left out.
`CODE_OF_CONDUCT.md` is still copied. A tracked file at the export path is
kept, so the export does not replace `README.md` or `rgpot-core/README.md`.
Other tracked Markdown and RST are copied, except `docs/newsfragments`
(every towncrier fragment, including issue-numbered names, and the fragment
guide), `ci/release-notes.md`, `third_party` and `subprojects`.
`context7.json` is read from the develop checkout. The published file sets
`branch` to `context7-docs` and keeps the other source keys. Context7 uses
that branch; an omitted branch selects the repository default. A changed
tree is force-pushed as one parentless commit, and an unchanged tree
leaves the branch as it is.

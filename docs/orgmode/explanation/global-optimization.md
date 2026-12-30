# Local and global minimization

## Local and global minimization

This page says when to reach for a local or a global minimizer, and why the plots of the minimization tutorial need their own environment. The tutorial is [Find the Ground State of an EON Structure](../tutorials/molecular-global-optimization.md). How an rgpot potential becomes an `anneal` objective is in [rgpot potentials as eindir objectives](../howto/eindir-anneal.md).

### Which minimizer for which job

- Local L-BFGS / FIRE / conjugate gradient (ASE or eOn): refine a structure

inside the basin you want – an eOn saddle endpoint, a perturbed crystal, an MD snapshot.

- `AnnealRunner`: search for the minimum when the basin is unknown – cluster ground

states, conformer search, potential-parameter fitting.

Chain them: an `anneal` search to locate the basin, then a local polish.

Saddle searches on this stack are the enhanced climbing-image method of Goswami, Gunde and Jónsson, Front. Chem. 14, 1807063 (2026), <doi:10.3389/fchem.2026.1807063>. How those searches are scored is Goswami, AIP Adv. 15, 085210 (2025), <doi:10.1063/5.0283639>. eOn, which runs the bands, is the record <doi:10.5281/zenodo.18529495>.

### The eonviz environment

The \`\`eonviz\`\` environment is separate from the C++ build env: the libtorch that \`\`eon\`\` needs pins \`\`fmt\>=12\`\` (clashing with rgpot's C++ \`\`fmt\<12\`\`), so it carries no default feature and pulls \`\`eon\`\`, \`\`ira\`\`, \`\`jax\`\`, and the released \`\`chemparseplot\`\` and \`\`rgpycrumbs\`\` (both pinned to 1.11.0, which carry the embedded-metadata trajectory parser and \`\`plt-min\`\`). \`\`eon\`\` is 3.7.1 or newer, because its client has to read the \`\`.con\`\` version that the pinned \`\`readcon\`\` writes. \`\`pixi run check-eonviz-pins\`\` fails when \`\`chemparseplot\`\` or \`\`rgpycrumbs\`\` is not an exact \`\`==\`\` pin, when a git dependency does not name a full commit, or when an \`\`eonviz\`\` dependency has a path or url source or no version specifier.

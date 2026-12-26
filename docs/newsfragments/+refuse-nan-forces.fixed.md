The GROMACS drop-in, `pair_style rgpot`, the PLUMED action, the i-PI and MDI drivers, `rgpot-eval`, the Python potentials and the nblib `.tpr` session stop when a force is not finite.
A potential or an engine can return a finite energy with NaN forces and report success, and the run went on with them.

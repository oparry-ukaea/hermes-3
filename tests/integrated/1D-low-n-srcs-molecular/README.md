# 1D molecular low-density stress test

The test starts D and D⁺ at their thresholds and D₂ at 10% of its threshold.
The molecular threshold is five times the atomic threshold. The domain starts
uniform, with no-flow boundaries and pseudo-reactions as the only reactions.

The test checks that densities are positive at all outputs, to within roundoff, and checks that the association and external injection sources are exactly zero outside their
activation conditions. It also checks that the molecular density rises, the ion
density stays above the 80% reserve, and recombination stays within the local
injection and drawdown budget.

After running the test, run `python plot_test_results.py` from the build's test
directory to write `low-n_sources_molecular_animation.gif`. The script shows
the spatial density and source profiles along with the minimum density over time.
Use `--data` and `--output` to choose other paths.

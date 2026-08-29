# Code coverage and limitations

This manuscript-aligned repository was selected from the authors' independent analysis archive. It excludes historical GUI support, legacy matching, pilot analyses, explicitly exploratory hypotheses, undocumented model variants, logs, figures, complete outputs, and large intermediate objects. These exclusions are deliberate and prevent unreported branches from being mistaken for manuscript analyses.

The following manuscript components do not have complete executable source code in the archive and therefore cannot be supplied merely by repackaging:

1. GSE16515 external bulk validation.
2. Explicit CPTAC/PDC proteomic processing and STRING network construction.
3. Primary RCTD deconvolution.
4. CondSCVI/DestVI training.
5. Primary Shared34 scoring, composition adjustment, and global Moran's-I permutation workflow.

Downstream result tables or scripts referencing intermediates exist for several of these components, but they are not substitutes for the missing primary scripts. The public repository should not be described as complete end-to-end reproduction code until these gaps are filled.

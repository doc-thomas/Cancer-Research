# HER2 MRI analysis code

This public package documents the analysis structure used in the HER2-positive breast cancer study. All numeric literals, including mathematical constants, array indices, random seeds, model settings and plotting values, have been replaced by `Value` at the authors' request. Boolean literals are also placeholders. Local paths and file references have been removed or replaced; numeric text in comments and string literals has been redacted. Function names, variable names and algorithm structure are retained where possible. Digits within identifiers such as `Ki67` or `l1_ratio` are parts of names, not numeric literals.

**These scripts are not executable as supplied and cannot reproduce the reported results.** `Value` does not represent a common shared numerical value. Each occurrence must be replaced with its appropriate setting or index before running the script. No patient data, expression matrix, fitted models or original parameter map is included.

The complete parameterized code is provided to the journal separately as Supplementary Software. That submission archive is distinct from this public template. Data access conditions are described in the manuscript.

## Files

- clinical.R: clinical summaries and reference models.
- models.py: penalized regression and group-removal models.
- evaluate.R and plots.R: performance, calibration and exploratory decision curves.
- new_probability_modules.R: predicted-probability and module associations.
- analyze_A05_new.R and verify_A05_new.R: conditional pathway analyses.
- analyze_A06.R: association stability.
- make_A11_figures.R, make_patient_figures.R and draw_A12_workflow.py: original figure-generation structure.
- draw_A14_figures.py: optimized workflow, patient heatmap and pathway figure structure.

The repository is a source-code template, not a packaged executable. Required software includes Python and R with the libraries imported in each script. Source files can be inspected without access to participant data.

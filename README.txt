
Final diagenesis MATLAB model with microbial isotope coupling (template).
Files:
- main.m: run model (produces isotope profiles)
- parameters.m: parameters with unit conversions (wt% -> mol m^-3 etc.)
- porosity_profile.m, cell_density.m
- reaction_rates_noniso.m: base reaction rates
- reaction_rates_iso.m: isotope splitting using effective_micro_fractionation
- effective_micro_fractionation.m: empirical mapping csSRR -> eps -> alpha
- mass_balance_rhs.m: main RHS uses reaction_rates_iso and reaction_source_term_iso
Notes: This is an implementation template based on Supplementary Materials. Some process parametrizations are approximated and marked as placeholders; for full replication, further tuning with the exact Table S1 values is recommended.


Update: effective_micro_fractionation.m replaced with a mechanistic metabolic-isotopic model

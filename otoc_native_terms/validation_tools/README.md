# Validation-only tools

`ed_term_reference.py` constructs native `D_a P_a` matrices independently and
produces ED CSV files. `compare_and_plot.py` consumes the
separate PMRQMC and ED CSVs.  None of these files is included by the PMR-QMC
production translation unit.

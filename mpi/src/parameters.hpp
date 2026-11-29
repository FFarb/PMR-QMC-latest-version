//
// File role:
//   Central compile-time configuration knobs for the PMR-QMC run.
//   This header is included by mainQMC.hpp and therefore affects all executables.
//
// Key concepts:
//   - Tsteps/steps/stepsPerMeasurement define thermalization and sampling schedule.
//   - beta sets inverse temperature in all weights and estimators.
//   - Measurement macros toggle which standard observables are accumulated.
//   - Implementation macros control algorithmic variants and reproducibility.
//
// This program is introduced in the paper:
// Lev Barash, Arman Babakhani, Itay Hen, A quantum Monte Carlo algorithm for arbitrary spin-1/2 Hamiltonians, Physical Review Research 6, 013281 (2024).
//
// This program is licensed under a Creative Commons Attribution 4.0 International License:
// http://creativecommons.org/licenses/by/4.0/
//

//
// Below are the parameter values:
//

#define Tsteps 500000
#define steps  1000000
#define stepsPerMeasurement 18
#define beta_default   40
#define PARTICLE_NUMBER_TARGET -1
#define EVEN_SUBLATTICE_TARGET -1
#define ODD_SUBLATTICE_TARGET -1

//
// Below is the list of standard observables:
//

#define MEASURE_H                    // <H>             is measured when this line is not commented
#define MEASURE_H2                   // <H^2>           is measured when this line is not commented
#define MEASURE_HDIAG                // <H_{diag}>      is measured when this line is not commented
#define MEASURE_HDIAG2               // <H_{diag}^2>    is measured when this line is not commented
#define MEASURE_HOFFDIAG             // <H_{offdiag}>   is measured when this line is not commented
#define MEASURE_HOFFDIAG2            // <H_{offdiag}^2> is measured when this line is not commented
// #define MEASURE_Z_MAGNETIZATION      // Z-magnetization is measured when this line is not commented
// #define MEASURE_Z_MAGNETIZATION2     // Z-magnetization^2 is measured when this line is not commented

//
// Below are the implementation parameters:
//

#define qmax     1000                // upper bound for the maximal length of the sequence of permutation operators
#define Nbins    250                 // number of bins for the error estimation via binning analysis
#define EXHAUSTIVE_CYCLE_SEARCH      // comment this line for a more restrictive cycle search
#define GAPS_GEOMETRIC_PARAMETER 0.8 // parameter of geometric distribution for the length of gaps in the cycle completion update
#define COMPOSITE_UPDATE_BREAK_PROBABILITY  0.9   // exit composite update at each step with this probability
// #define WORM_UPDATE                  // uncomment this line to employ worm update rather than composite update
#define ENABLE_LOOP_REVERSAL 1
#define ENABLE_LOOP_EXCHANGE 1
#define ENABLE_SEGMENT_EXCHANGE 1
#define ENABLE_TRUE_LOOP_UPDATES (ENABLE_LOOP_REVERSAL || ENABLE_LOOP_EXCHANGE)
#define ENABLE_TRUE_LOOP_EXCHANGE ENABLE_LOOP_EXCHANGE
#define ENABLE_MULTISET_CUT_GLUE 0 // retired multi-step compatibility switch; depth-one segment move has its own switch
#ifndef ENABLE_TARGETED_LOOPS
#define ENABLE_TARGETED_LOOPS 1
#endif
#define ENABLE_CYCLE_COMPLETION 1
#define ENABLE_BLOCK_SWAP 1
#define MULTISET_CUT_GLUE_DEPTH_MAX 1   // keep legacy cut-glue capped at depth 1 if re-enabled for diagnostics

// #define ABS_WEIGHTS                  // uncomment this line to employ absolute values of weights rather than real parts of weights
#define EXACTLY_REPRODUCIBLE
#define LOG_UPDATE_STATS 0 // set to 1 to write per-rank attempted/accepted update counts
#if LOG_UPDATE_STATS
#define LOG_UPDATES
#endif
// #define LOG_H_SERIES                 // uncomment to log instantaneous H estimator per measurement
// #define LOG_WEIGHT_TRACE             // uncomment to save weight_trace*.txt diagnostics
#define EXPORT_GREEDY_STATS 0           // 1: write aggregated (x0,q,sq,weight) CSV shards for post-processing diagnostics

//
// Uncomment or comment the macros below to enable or disable the ability to checkpoint and restart
//

// #define SAVE_COMPLETED_CALCULATION   // save detailed data to "qmc_data_*.dat" when calculaiton is completed
// #define SAVE_UNFINISHED_CALCULATION  // save calculation state to the files "qmc_data_*.dat" prior to exiting when SIGTERM signal is detected
// #define RESUME_CALCULATION           // attempt to read data from "qmc_data_*.dat" to resume the previous calculation
// #define HURRY_ON_SIGTERM             // break composite update on SIGTERM signal to speed up saving data; this is usually not necessary












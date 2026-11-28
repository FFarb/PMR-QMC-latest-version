#pragma once
#ifndef ENABLE_CENTRAL_STATE_FILTER
// Opt in with -DENABLE_CENTRAL_STATE_FILTER=1; default builds remain unchanged.
#define ENABLE_CENTRAL_STATE_FILTER 0
#endif
#define EXPERIMENT_MODE_NAME "qdiag_L4_Nf2"
#define EXPERIMENT_T_PARAMS "[1,1,1,1]"
#define EXPERIMENT_V_PARAMS "[1,1,1,1]"
#define EXPERIMENT_TRACE_FILENAME "experiment_samples.csv"
#define EXPERIMENT_TARGET_PARTICLES 2
#define EXPERIMENT_MAX_Q_SAMPLES 1000000ULL

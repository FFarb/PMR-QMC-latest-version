//
// This program implements Permutation Matrix Representation Quantum Monte Carlo for arbitrary spin-1/2 Hamiltonians.
//
// This program is introduced in the paper:
// Lev Barash, Arman Babakhani, Itay Hen, A quantum Monte Carlo algorithm for arbitrary spin-1/2 Hamiltonians, Physical Review Research 6, 013281 (2024).
//
// This program is licensed under a Creative Commons Attribution 4.0 International License:
// http://creativecommons.org/licenses/by/4.0/
//
// ExExFloat datatype and calculation of divided differences are described in the paper:
// L. Gupta, L. Barash, I. Hen, Calculating the divided differences of the exponential function by addition and removal of inputs, Computer Physics Communications 254, 107385 (2020)
//

#include"mainQMC.hpp"
#include<mpi.h>
#include<cfenv>
#include<filesystem>
#include<fstream>
#ifdef _MSC_VER
#include<float.h>
#endif

double elapsed_time;
double mean_derived_O[N_derived_observables], stdev_derived_O[N_derived_observables], jackknife_O[N_derived_observables], jackknife_sum[N_derived_observables], sgn_meanJ, sgn_varianceJ;
double sgn_mean, sgn_variance, sgn_stdev;
std::ofstream progress_log;
unsigned long long progress_interval = 0;
unsigned long long next_progress_mark = 0;
void signalHandler(int signum){	if(save_data_flag==0) save_data_flag = 1; }

void reset_floating_point_environment(){
	std::fesetenv(FE_DFL_ENV);
#ifdef _MSC_VER
	unsigned int control_word = 0;
	_controlfp_s(&control_word, _CW_DEFAULT, MCW_EM | MCW_IC | MCW_RC | MCW_PC);
#endif
}

void init_progress_logging(const std::filesystem::path& progress_path){
	if(mpi_rank != 0) return;
	progress_log.open(progress_path, std::ios::app);
	if(!progress_log){
		std::cerr << "Error: failed to open progress log " << progress_path << std::endl;
		MPI_Abort(MPI_COMM_WORLD,5);
	}
	progress_interval = (measurements + 19ULL) / 20ULL; // 5% chunks
	if(progress_interval == 0) progress_interval = 1;
	unsigned long long completed = measurement_step;
	next_progress_mark = ((completed / progress_interval) + 1ULL) * progress_interval;
	if(next_progress_mark > measurements) next_progress_mark = measurements;
	progress_log << "progress_start measurements=" << measurements
	             << " interval=" << progress_interval
	             << " resumed_at=" << completed << std::endl;
	progress_log.flush();
}

void log_progress_if_needed(){
	if(mpi_rank != 0 || !progress_log.is_open()) return;
	unsigned long long completed = measurement_step + 1ULL;
	while(next_progress_mark <= measurements && completed >= next_progress_mark){
		double pct = 100.0 * double(next_progress_mark) / double(measurements);
		progress_log << std::fixed << std::setprecision(1)
		             << pct << "% measurements=" << next_progress_mark
		             << "/" << measurements << std::endl;
		progress_log.flush();
		if(next_progress_mark == measurements) break;
		next_progress_mark += progress_interval;
		if(next_progress_mark > measurements) next_progress_mark = measurements;
	}
}

void compute(){
	if(!resume_calc) std::cout << "Starting calculation for MPI process No. " << mpi_rank << ", RNG seed = " << rng_seed << std::endl; fflush(stdout);
	if(TstepsFinished){
		if(step>0 && step<stepsPerMeasurement && measurement_step<measurements){
			for(;step<stepsPerMeasurement;step++) update(); measure(); log_progress_if_needed(); measurement_step++;
		}
	} else{
		for(;step<Tsteps;step++) update(); TstepsFinished = 1;
	}
	for(;measurement_step<measurements;measurement_step++){
		for(step=0;step<stepsPerMeasurement;step++) update(); measure(); log_progress_if_needed();
	}
#ifdef SAVE_COMPLETED_CALCULATION
	save_QMC_data(0);
#endif
	meanq /= measurements;
	elapsed_time = MPI_Wtime()-start_time;
	std::cout << "Calculation completed for MPI process No. " << mpi_rank
	          << ", elapsed time = " << elapsed_time << " seconds" << std::endl; fflush(stdout);
}

void process_single_run(){
	double Rsum[N_all_observables] = {0}; sgn_mean = 0; int i,j,k,o;
	double over_bins_sum[N_all_observables] = {0}; sgn_variance = 0;
	double over_bins_sum_cov[N_all_observables] = {0};
	for(i=0;i<Nbins;i++) sgn_mean += bin_mean_sgn[i]; sgn_mean /= Nbins;
	for(i=0;i<Nbins;i++) sgn_variance += (bin_mean_sgn[i] - sgn_mean)*(bin_mean_sgn[i] - sgn_mean); sgn_variance /= (Nbins*(Nbins-1));
	for(k=0;k<N_all_observables;k++) if(valid_observable[k]){
		for(i=0;i<Nbins;i++) Rsum[k] += bin_mean[k][i]; Rsum[k] /= Nbins;
		for(i=0;i<Nbins;i++) over_bins_sum[k] += (bin_mean[k][i] - Rsum[k])*(bin_mean[k][i] - Rsum[k]); over_bins_sum[k] /= (Nbins*(Nbins-1));
		for(i=0;i<Nbins;i++) over_bins_sum_cov[k] += (bin_mean[k][i] - Rsum[k])*(bin_mean_sgn[i] - sgn_mean); over_bins_sum_cov[k] /= (Nbins*(Nbins-1));
		mean_O_backup[k] = mean_O[k] = Rsum[k]/sgn_mean*(1 + sgn_variance/sgn_mean/sgn_mean) - over_bins_sum_cov[k]/sgn_mean/sgn_mean;
		stdev_O[k] = fabs(Rsum[k]/sgn_mean)*sqrt(over_bins_sum[k]/Rsum[k]/Rsum[k] + sgn_variance/sgn_mean/sgn_mean - 2*over_bins_sum_cov[k]/Rsum[k]/sgn_mean);
	}
	for(o=0;o<N_derived_observables;o++) if(valid_derived_observable(o)){
		mean_derived_O[o] = compute_derived_observable(o); jackknife_sum[o] = 0;
	}
	for(j=0;j<Nbins;j++){
		sgn_meanJ = sgn_varianceJ = 0;
		for(i=0;i<Nbins;i++) if(i!=j) sgn_meanJ += bin_mean_sgn[i]; sgn_meanJ /= (Nbins-1);
		for(i=0;i<Nbins;i++) if(i!=j) sgn_varianceJ += (bin_mean_sgn[i] - sgn_meanJ)*(bin_mean_sgn[i] - sgn_meanJ); sgn_varianceJ /= ((Nbins-1)*(Nbins-2));
		for(k=0;k<N_all_observables;k++) if(valid_observable[k]){
			Rsum[k] = over_bins_sum_cov[k] = 0;
			for(i=0;i<Nbins;i++) if(i!=j) Rsum[k] += bin_mean[k][i]; Rsum[k] /= (Nbins-1);
			for(i=0;i<Nbins;i++) if(i!=j) over_bins_sum_cov[k] += (bin_mean[k][i] - Rsum[k])*(bin_mean_sgn[i] - sgn_meanJ); over_bins_sum_cov[k] /= ((Nbins-1)*(Nbins-2));
			mean_O[k] = Rsum[k]/sgn_meanJ*(1 + sgn_varianceJ/sgn_meanJ/sgn_meanJ) - over_bins_sum_cov[k]/sgn_meanJ/sgn_meanJ;
		}
		for(o=0;o<N_derived_observables;o++) if(valid_derived_observable(o)){
			jackknife_O[o] = compute_derived_observable(o);
			jackknife_sum[o] += (jackknife_O[o] - mean_derived_O[o])*(jackknife_O[o] - mean_derived_O[o]);
		}
	}
	for(o=0;o<N_derived_observables;o++) if(valid_derived_observable(o)) stdev_derived_O[o] = sqrt(jackknife_sum[o]*(Nbins-1)/Nbins);
	for(k=0;k<N_all_observables;k++) if(valid_observable[k]) mean_O[k] = mean_O_backup[k];
}

void printout_single_run(){
	std::cout << std::setprecision(9); int i,k,o=0;
	std::cout << "mean(sgn(W)) = " << sgn_mean << std::endl;
	std::cout << "std.dev.(sgn(W)) = " << sqrt(sgn_variance) << std::endl;
	if(qmax_achieved) std::cout << std::endl << "Warning: qmax = " << qmax << " was achieved. The results may be incorrect. The qmax parameter should be increased." << std::endl;
#if ENABLE_CYCLE_COMPLETION
	for(i=0;i<Ncycles;i++) if(!cycles_used[i]) std::cout << "Warning: cycle No. " << i << " of length " << cycle_len[i] << " was not used" << std::endl;
#endif
	std::cout << "mean(q) = " << meanq << std::endl;
	std::cout << "max(q) = "<< maxq << std::endl;
	for(k=0;k<N_all_observables;k++) if(valid_observable[k]){
		std::cout << "Observable #" << ++o << ": "<< name_of_observable(k) << std::endl;
		std::cout << "mean(O) = " << mean_O[k] << std::endl;
		std::cout << "std.dev.(O) = " << stdev_O[k] << std::endl;
	}
	for(o=0;o<N_derived_observables;o++) if(valid_derived_observable(o)){
		std::cout << "Derived observable: " << name_of_derived_observable(o) << std::endl;
		std::cout << "mean(O) = " << mean_derived_O[o] << std::endl;
		std::cout << "std.dev.(O) = " << stdev_derived_O[o] << std::endl;
	}
	std::cout << "Elapsed cpu time = " << elapsed_time << " seconds" << std::endl;
}

int    gathered_qmax_achieved;
double gathered_elapsed_time;
double gathered_meanq;
double gathered_maxq;
double gathered_bin_mean_sgn[Nbins];
double gathered_bin_mean[N_all_observables][Nbins];

int main(int argc, char* argv[]){
#ifdef SAVE_UNFINISHED_CALCULATION
	signal(SIGTERM,signalHandler);
#endif
	int i, j, k, o=0;
	MPI_Init(&argc,&argv);
	reset_floating_point_environment();
	MPI_Comm_rank(MPI_COMM_WORLD,&mpi_rank);
	MPI_Comm_size(MPI_COMM_WORLD,&mpi_size);
	divdiff_init();
	std::string hamiltonian_arg = (argc > 1) ? argv[1] : "hamiltonians/H2.txt";
	std::string results_root_arg = (argc > 2) ? argv[2] : "results";
	if(argc > 3) rng_seed_override = std::stoi(argv[3]);
	std::filesystem::path ham_path(hamiltonian_arg);
	std::filesystem::path results_root(results_root_arg);
	std::string ham_name = ham_path.stem().string();
	std::filesystem::path run_dir = results_root / ham_name;
	std::filesystem::path run_log_path = run_dir / "run.log";
	std::filesystem::path progress_log_path = run_dir / "progress.txt";
	std::filesystem::path summary_path = run_dir / "summary.txt";
	std::ofstream run_log;
	std::ofstream summary_log;
	if(mpi_rank == 0){
		std::error_code ec;
		std::filesystem::create_directories(run_dir, ec);
		if(ec){
			std::cerr << "Error: failed to create results directory " << run_dir
			          << " : " << ec.message() << std::endl;
			MPI_Abort(MPI_COMM_WORLD,3);
		}
		run_log.open(run_log_path, std::ios::app);
		if(!run_log){
			std::cerr << "Error: failed to open results log " << run_log_path << std::endl;
			MPI_Abort(MPI_COMM_WORLD,4);
		}
		summary_log.open(summary_path, std::ios::app);
		if(!summary_log){
			std::cerr << "Error: failed to open summary log " << summary_path << std::endl;
			MPI_Abort(MPI_COMM_WORLD,6);
		}
		run_log << "=== PMR MPI Run ===" << std::endl;
		run_log << "hamiltonian=" << ham_path.string() << std::endl;
		run_log << "results_dir=" << run_dir.string() << std::endl;
		summary_log << "=== PMR MPI Summary ===" << std::endl;
		summary_log << "hamiltonian=" << ham_path.string() << std::endl;
		summary_log << "results_dir=" << run_dir.string() << std::endl;
		summary_log << "beta=" << beta << std::endl;
		summary_log << "Tsteps=" << Tsteps << std::endl;
		summary_log << "steps=" << steps << std::endl;
		summary_log << "stepsPerMeasurement=" << stepsPerMeasurement << std::endl;
		summary_log << "measurements=" << measurements << std::endl;
		summary_log << "mpi_size=" << mpi_size << std::endl;
		summary_log << "build_timestamp=" << __DATE__ << " " << __TIME__ << std::endl;
		summary_log << "ENABLE_LOOP_REVERSAL=" << ENABLE_LOOP_REVERSAL << std::endl;
		summary_log << "ENABLE_LOOP_EXCHANGE=" << ENABLE_LOOP_EXCHANGE << std::endl;
		summary_log << "ENABLE_SEGMENT_EXCHANGE=" << ENABLE_SEGMENT_EXCHANGE << std::endl;
		summary_log << "ENABLE_TARGETED_LOOPS=" << ENABLE_TARGETED_LOOPS << std::endl;
		summary_log << "LOG_UPDATE_STATS=" << LOG_UPDATE_STATS << std::endl;
		summary_log << "ENABLE_CYCLE_COMPLETION=" << ENABLE_CYCLE_COMPLETION << std::endl;
		summary_log << "ENABLE_BLOCK_SWAP=" << ENABLE_BLOCK_SWAP << std::endl;
		summary_log.flush();
		init_progress_logging(progress_log_path);
	}
	output_dir = run_dir.string();
	if(steps < Nbins*stepsPerMeasurement){
		std::cout << "Error: steps cannot be smaller than Nbins*stepsPerMeasurement." << std::endl;
		MPI_Finalize(); exit(1);
	}
	if(N == 0){
		std::cout << "Error: no particles found. At least one particle must be described by the Hamiltonian." << std::endl;
		MPI_Finalize(); exit(1);
	}
	if(mpi_rank == 0) resume_calc = check_QMC_data();
	MPI_Barrier(MPI_COMM_WORLD);
	MPI_Bcast(&resume_calc,1,MPI_INT,0,MPI_COMM_WORLD); init_rng();
	divdiff dd(q+4,500); divdiff ddfs(q+4,500); divdiff dd1(q+4,500); divdiff dd2(q+4,500); 
	d=&dd; dfs=&ddfs; ds1=&dd1; ds2=&dd2;
	start_time = MPI_Wtime();
	if(resume_calc){ load_QMC_data(); init_basic(); } else init();
	MPI_Barrier(MPI_COMM_WORLD);
	compute(); process_single_run();
	MPI_Barrier(MPI_COMM_WORLD);
	if(mpi_rank == 0){
		std::cout << std::endl;
		std::cout << "Parameters: beta = " << beta << ", Tsteps = " << Tsteps << ", steps = " << steps << std::endl << std::endl;
		std::cout << "Number of MPI processes: " << mpi_size << std::endl;
		std::cout << std::endl << "Output of the MPI process No. 0:" << std::endl << std::endl;
		printout_single_run();
		std::cout << std::endl;
	}
	if(mpi_size>4){
		if(mpi_rank == 0) std::cout << "Testing thermalization" << std::endl << std::endl;
		MPI_Barrier(MPI_COMM_WORLD);
		double* gathered_mean = new double[mpi_size]; double gathered_stdev, mean_mean, std_mean; sgn_stdev = sqrt(sgn_variance);
		MPI_Gather(&sgn_mean,1,MPI_DOUBLE,gathered_mean,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
		MPI_Reduce(&sgn_stdev,&gathered_stdev,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
		if(mpi_rank == 0){
			mean_mean = std_mean = 0; gathered_stdev /= mpi_size;
			for(i=0;i<mpi_size;i++) mean_mean += gathered_mean[i]; mean_mean /= mpi_size;
			for(i=0;i<mpi_size;i++) std_mean += (gathered_mean[i] - mean_mean)*(gathered_mean[i] - mean_mean);
			std_mean /= (mpi_size - 1); std_mean = sqrt(std_mean);
			// std::cout << "mean of std.dev.(sgn(W)) = " << gathered_stdev << ", std.dev. of mean(sgn(W)) = " << std_mean;
			// if(gathered_stdev >= 0.7 * std_mean) std::cout << ": test passed" << std::endl; else std::cout << ": test failed" << std::endl;
		}
		for(k=0;k<N_all_observables;k++) if(valid_observable[k]){
			MPI_Gather(&mean_O[k],1,MPI_DOUBLE,gathered_mean,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
			MPI_Reduce(&stdev_O[k],&gathered_stdev,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
			if(mpi_rank == 0){
				std::cout << "Observable #" << ++o << ": "<< name_of_observable(k);
				mean_mean = std_mean = 0; gathered_stdev /= mpi_size;
				for(i=0;i<mpi_size;i++) mean_mean += gathered_mean[i]; mean_mean /= mpi_size;
				for(i=0;i<mpi_size;i++) std_mean += (gathered_mean[i] - mean_mean)*(gathered_mean[i] - mean_mean);
				std_mean /= (mpi_size - 1); std_mean = sqrt(std_mean);
				std::cout << ", mean of std.dev.(O) = " << gathered_stdev << ", std.dev. of mean(O) = " << std_mean;
				if(gathered_stdev >= 0.7 * std_mean) std::cout << ": test passed" << std::endl; else std::cout << ": test failed" << std::endl;
			}
		}
		for(k=0;k<N_derived_observables;k++) if(valid_derived_observable(k)){
			MPI_Gather(&mean_derived_O[k],1,MPI_DOUBLE,gathered_mean,1,MPI_DOUBLE,0,MPI_COMM_WORLD);
			MPI_Reduce(&stdev_derived_O[k],&gathered_stdev,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
			if(mpi_rank == 0){
				std::cout << "Derived observable: "<< name_of_derived_observable(k);
				mean_mean = std_mean = 0; gathered_stdev /= mpi_size;
				for(i=0;i<mpi_size;i++) mean_mean += gathered_mean[i]; mean_mean /= mpi_size;
				for(i=0;i<mpi_size;i++) std_mean += (gathered_mean[i] - mean_mean)*(gathered_mean[i] - mean_mean);
				std_mean /= (mpi_size - 1); std_mean = sqrt(std_mean);
				std::cout << ", mean of std.dev.(O) = " << gathered_stdev << ", std.dev. of mean(O) = " << std_mean;
				if(gathered_stdev >= 0.7 * std_mean) std::cout << ": test passed" << std::endl; else std::cout << ": test failed" << std::endl;
			}
		}
		delete[] gathered_mean; if(mpi_rank == 0) std::cout << std::endl;
	}
	if(mpi_rank == 0) std::cout << "Collecting statistics and finalizing the calculation" << std::endl << std::endl;
	double Rsum[N_all_observables] = {0}; sgn_mean = 0; o = 0;
	double over_bins_sum[N_all_observables] = {0}; sgn_variance = 0;
	double over_bins_sum_cov[N_all_observables] = {0};
	MPI_Barrier(MPI_COMM_WORLD);
	if(mpi_rank == 0) std::cout << "Total number of MC updates = " << steps*(unsigned long long)mpi_size << std::endl;
	MPI_Reduce(&elapsed_time,&gathered_elapsed_time,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
	MPI_Reduce(&meanq,&gathered_meanq,1,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD); gathered_meanq /= mpi_size;
	if(mpi_rank == 0) std::cout << "Total mean(q) = " << gathered_meanq << std::endl;
	MPI_Reduce(&maxq,&gathered_maxq,1,MPI_DOUBLE,MPI_MAX,0,MPI_COMM_WORLD);
	if(mpi_rank == 0) std::cout << "Total max(q) = " << gathered_maxq << std::endl;
	MPI_Reduce(&qmax_achieved,&gathered_qmax_achieved,1,MPI_INT,MPI_MAX,0,MPI_COMM_WORLD);
	if(mpi_rank == 0 && gathered_qmax_achieved) std::cout << "Warning: qmax = " << qmax << " was achieved by at least one of the MPI processes. The results may be incorrect. The qmax parameter should be increased." << std::endl;
	MPI_Reduce(bin_mean_sgn,gathered_bin_mean_sgn,Nbins,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
	if(mpi_rank == 0){
		for(i=0;i<Nbins;i++) gathered_bin_mean_sgn[i] /= mpi_size;
		for(i=0;i<Nbins;i++) sgn_mean += gathered_bin_mean_sgn[i]; sgn_mean /= Nbins;
		for(i=0;i<Nbins;i++) sgn_variance += (gathered_bin_mean_sgn[i] - sgn_mean)*(gathered_bin_mean_sgn[i] - sgn_mean); sgn_variance /= (Nbins*(Nbins-1));
		std::cout << std::setprecision(9);
		std::cout << "Total mean(sgn(W)) = " << sgn_mean << std::endl;
		std::cout << "Total std.dev.(sgn(W)) = " << sqrt(sgn_variance) << std::endl;
		run_log << std::setprecision(9);
		run_log << "Total mean(sgn(W)) = " << sgn_mean << std::endl;
		run_log << "Total std.dev.(sgn(W)) = " << sqrt(sgn_variance) << std::endl;
		summary_log << std::setprecision(9);
		summary_log << "Total mean(sgn(W)) = " << sgn_mean << std::endl;
		summary_log << "Total std.dev.(sgn(W)) = " << sqrt(sgn_variance) << std::endl;
	}
	for(k=0;k<N_all_observables;k++) if(valid_observable[k]){
		MPI_Reduce(bin_mean[k],gathered_bin_mean[k],Nbins,MPI_DOUBLE,MPI_SUM,0,MPI_COMM_WORLD);
		if(mpi_rank == 0){
			std::cout << "Total of observable #" << ++o << ": "<< name_of_observable(k) << std::endl;
			for(i=0;i<Nbins;i++) gathered_bin_mean[k][i] /= mpi_size;
			for(i=0;i<Nbins;i++) Rsum[k] += gathered_bin_mean[k][i]; Rsum[k] /= Nbins;
			for(i=0;i<Nbins;i++) over_bins_sum[k] += (gathered_bin_mean[k][i] - Rsum[k])*(gathered_bin_mean[k][i] - Rsum[k]); over_bins_sum[k] /= (Nbins*(Nbins-1));
			for(i=0;i<Nbins;i++) over_bins_sum_cov[k] += (gathered_bin_mean[k][i] - Rsum[k])*(gathered_bin_mean_sgn[i] - sgn_mean); over_bins_sum_cov[k] /= (Nbins*(Nbins-1));
			mean_O[k] = Rsum[k]/sgn_mean*(1 + sgn_variance/sgn_mean/sgn_mean) - over_bins_sum_cov[k]/sgn_mean/sgn_mean;
			stdev_O[k] = fabs(Rsum[k]/sgn_mean)*sqrt(over_bins_sum[k]/Rsum[k]/Rsum[k] + sgn_variance/sgn_mean/sgn_mean - 2*over_bins_sum_cov[k]/Rsum[k]/sgn_mean);
			std::cout << "Total mean(O) = " << mean_O[k] << std::endl;
			std::cout << "Total std.dev.(O) = " << stdev_O[k] << std::endl;
			run_log << "Total of observable #" << o << ": "<< name_of_observable(k) << std::endl;
			run_log << "Total mean(O) = " << mean_O[k] << std::endl;
			run_log << "Total std.dev.(O) = " << stdev_O[k] << std::endl;
			summary_log << "Total of observable #" << o << ": "<< name_of_observable(k) << std::endl;
			summary_log << "Total mean(O) = " << mean_O[k] << std::endl;
			summary_log << "Total std.dev.(O) = " << stdev_O[k] << std::endl;
		}
	}
	for(o=0;o<N_derived_observables;o++) if(valid_derived_observable(o) && mpi_rank == 0){
		mean_derived_O[o] = compute_derived_observable(o); jackknife_sum[o] = 0;
	}
	if(mpi_rank == 0) for(j=0;j<Nbins;j++){
		sgn_meanJ = sgn_varianceJ = 0;
		for(i=0;i<Nbins;i++) if(i!=j) sgn_meanJ += gathered_bin_mean_sgn[i]; sgn_meanJ /= (Nbins-1);
		for(i=0;i<Nbins;i++) if(i!=j) sgn_varianceJ += (gathered_bin_mean_sgn[i] - sgn_meanJ)*(gathered_bin_mean_sgn[i] - sgn_meanJ); sgn_varianceJ /= ((Nbins-1)*(Nbins-2));
		for(k=0;k<N_all_observables;k++) if(valid_observable[k]){
			Rsum[k] = over_bins_sum_cov[k] = 0;
			for(i=0;i<Nbins;i++) if(i!=j) Rsum[k] += gathered_bin_mean[k][i]; Rsum[k] /= (Nbins-1);
			for(i=0;i<Nbins;i++) if(i!=j) over_bins_sum_cov[k] += (gathered_bin_mean[k][i] - Rsum[k])*(gathered_bin_mean_sgn[i] - sgn_meanJ); over_bins_sum_cov[k] /= ((Nbins-1)*(Nbins-2));
			mean_O[k] = Rsum[k]/sgn_meanJ*(1 + sgn_varianceJ/sgn_meanJ/sgn_meanJ) - over_bins_sum_cov[k]/sgn_meanJ/sgn_meanJ;
		}
		for(o=0;o<N_derived_observables;o++) if(valid_derived_observable(o)){
			jackknife_O[o] = compute_derived_observable(o);
			jackknife_sum[o] += (jackknife_O[o] - mean_derived_O[o])*(jackknife_O[o] - mean_derived_O[o]);
		}
	}
	for(o=0;o<N_derived_observables;o++) if(valid_derived_observable(o) && mpi_rank == 0){
		stdev_derived_O[o] = sqrt(jackknife_sum[o]*(Nbins-1)/Nbins);
		std::cout << "Total of derived observable: " << name_of_derived_observable(o) << std::endl;
		std::cout << "Total mean(O) = " << mean_derived_O[o] << std::endl;
		std::cout << "Total std.dev.(O) = " << stdev_derived_O[o] << std::endl;
		run_log << "Total of derived observable: " << name_of_derived_observable(o) << std::endl;
		run_log << "Total mean(O) = " << mean_derived_O[o] << std::endl;
		run_log << "Total std.dev.(O) = " << stdev_derived_O[o] << std::endl;
		summary_log << "Total of derived observable: " << name_of_derived_observable(o) << std::endl;
		summary_log << "Total mean(O) = " << mean_derived_O[o] << std::endl;
		summary_log << "Total std.dev.(O) = " << stdev_derived_O[o] << std::endl;
	}
	if(mpi_rank == 0){
		std::cout << "Total elapsed cpu time = " << gathered_elapsed_time << " seconds" << std::endl;
		elapsed_time = MPI_Wtime()-start_time;
		std::cout << std::endl << "Wall-clock time = " << elapsed_time << " seconds" << std::endl;
		run_log << "Total elapsed cpu time = " << gathered_elapsed_time << " seconds" << std::endl;
		run_log << "Wall-clock time = " << elapsed_time << " seconds" << std::endl;
		run_log << "=== End Run ===" << std::endl << std::endl;
		run_log.close();
		summary_log << "Total mean(q) = " << gathered_meanq << std::endl;
		summary_log << "Total max(q) = " << gathered_maxq << std::endl;
		summary_log << "Total elapsed cpu time = " << gathered_elapsed_time << " seconds" << std::endl;
		summary_log << "Wall-clock time = " << elapsed_time << " seconds" << std::endl;
		summary_log << "=== End Summary ===" << std::endl << std::endl;
		summary_log.close();
		if(progress_log.is_open()){
			progress_log << "progress_end measurements=" << measurements << "/" << measurements << std::endl;
			progress_log.close();
		}
	}
#if EXPORT_GREEDY_STATS
	write_greedy_stats_rank_csv();
	MPI_Barrier(MPI_COMM_WORLD);
	if(mpi_rank == 0){
		std::cout << "Greedy post-processing stats shards written under " << run_dir.string() << std::endl;
		summary_log.open(summary_path, std::ios::app);
		if(summary_log){
			summary_log << "greedy_stats_shards=greedy_path_counts_rank_*.csv" << std::endl;
			summary_log.close();
		}
	}
#endif
#ifdef LOG_UPDATES
	write_update_log();
#endif
	MPI_Finalize();
	divdiff_clear_up();
	return 0;
}

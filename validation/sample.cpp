#include "mainQMC.hpp"
#include <iomanip>

int main(int argc, char** argv){
	if(argc != 6 && argc != 7) return 2;
	beta = std::stod(argv[1]);
	const int samples = std::stoi(argv[2]);
	const int warmup = std::stoi(argv[3]);
	const int spacing = std::stoi(argv[4]);
	const unsigned seed = std::stoul(argv[5]);
	const bool record_word = argc == 7 && std::string(argv[6]) == "words";
	if(beta <= 0 || samples <= 0 || warmup < 0 || spacing <= 0) return 2;
	divdiff_init();
	{
		divdiff dd(qmax+4,500), dd_fs(qmax+4,500), dd1(qmax+4,500), dd2(qmax+4,500);
		d = &dd; dfs = &dd_fs; ds1 = &dd1; ds2 = &dd2;
		rng.seed(seed);
		init();
		for(int j=0;j<warmup;j++) update();
		std::cout << std::setprecision(17) << "sample,sign,H,Hoff,q";
		if(record_word) std::cout << ",root,word";
		std::cout << '\n';
		for(int j=0;j<samples;j++){
			for(int k=0;k<spacing;k++) update();
			auto incremental = currWeight;
			currWeight = GetWeight();
			const double ratio = currWeight.sgn() ? (incremental/currWeight).get_double() : 0;
			if(lattice != z || !std::isfinite(ratio) || std::abs(ratio-1) > 1e-8){
				std::cerr << "Inconsistent sampled configuration at " << j << '\n';
				return 1;
			}
			std::cout << j << ',' << currWeight.sgn() << ',' << measure_H()
				<< ',' << measure_Hoffdiag() << ',' << q;
			if(record_word){
				std::cout << ',' << lattice.to_ullong() << ",w";
				for(int k=0;k<q;k++) std::cout << Sq[k];
			}
			std::cout << '\n';
		}
#ifdef LOG_UPDATES
		write_update_log();
#endif
	}
	divdiff_clear_up();
}

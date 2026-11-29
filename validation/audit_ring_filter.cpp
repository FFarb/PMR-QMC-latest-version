#include "mainQMC.hpp"
#include <map>

// With uniform unit hopping, grouping the removed words by energy multiset
// proves their exact signed cancellation at every beta through the order cap.
struct FilterAudit {
	int limit;
	std::bitset<N> root;
	std::vector<int> word;
	std::vector<double> energies;
	std::map<std::vector<double>, long long> removed;
	unsigned long long kept_negative = 0, total = 0, rejected = 0;

	void visit(const std::bitset<N>& state, int sign){
		if(state == root){
			++total;
			if(central_filter_rejects(root, int(word.size()), word.data())){
				++rejected;
				auto key = energies;
				std::sort(key.begin(), key.end());
				removed[key] += sign;
			}else if(sign < 0) ++kept_negative;
		}
		if(int(word.size()) == limit) return;
		for(int k=0;k<Nop;k++){
			lattice = state ^ P_matrix[k];
			if(lattice.count() != root.count()) continue;
			const auto amplitude = calc_d(k);
			if(amplitude == std::complex<double>{}) continue;
			if(amplitude.imag() != 0 || std::abs(amplitude.real()) != 1)
				throw std::runtime_error("Audit requires real unit hopping");
			const auto next = lattice;
			word.push_back(k);
			energies.push_back(CalcEnergy());
			visit(next, amplitude.real() < 0 ? sign : -sign);
			energies.pop_back();
			word.pop_back();
		}
	}
};

int main(int argc,char** argv){
	if(argc != 2) return 2;
	const int max_order = std::stoi(argv[1]);
	if(N >= 63 || max_order < 0) return 2;
	FilterAudit audit{max_order};
	unsigned long long noncancelled = 0;
	for(unsigned long long mask=0;mask<(1ULL<<N);mask++){
		audit.root = lattice = std::bitset<N>(mask);
		if(int(lattice.count()) != experiment_target_particles) continue;
		audit.energies = {CalcEnergy()};
		audit.visit(audit.root, 1);
		for(const auto& group:audit.removed) if(group.second != 0) ++noncancelled;
		audit.removed.clear();
	}
	std::cout << "L=" << N << " occupancy=" << experiment_target_particles
		<< " max_order=" << max_order << " closed=" << audit.total
		<< " removed=" << audit.rejected << " kept_negative=" << audit.kept_negative
		<< " noncancelled_energy_groups=" << noncancelled << '\n';
	return audit.kept_negative || noncancelled ? 1 : 0;
}

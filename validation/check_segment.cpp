#include "mainQMC.hpp"
#include <map>

using Word = std::vector<int>;

std::map<Word, int> transitions(const Word& word){
	std::vector<std::bitset<N>> states;
	build_state_trace(lattice, int(word.size()), word.data(), states);
	std::map<Word, int> counts;
	const int size = int(states.size());
	for(int a=0;a<size;a++)
		for(int b=a+1;b<size;b++)
			for(int c=b+1;c<size;c++)
				for(int e=c+1;e<size;e++){
					auto result = word;
					if(apply_segment_exchange(result.data(), states, {a,b,c,e})) ++counts[result];
				}
	return counts;
}

int main(){
	if(Nop != 3) return 2;
	lattice.reset();
	int checked = 0;
	int combinations = 1;
	for(int length=1;length<=8;length++){
		combinations *= Nop;
		if(length < 3) continue;
		for(int code=0;code<combinations;code++){
			int value = code;
			Word word(length);
			std::bitset<N> mask;
			for(auto& op:word){ op=value%Nop; value/=Nop; mask ^= P_matrix[op]; }
			if(mask.any()) continue;
			for(const auto& [result, forward]:transitions(word)){
				if(transitions(result)[word] != forward) return 1;
				checked++;
			}
		}
	}
	std::cout << checked << " directed nonidentity transitions have matching reverse multiplicities\n";
	return checked ? 0 : 1;
}

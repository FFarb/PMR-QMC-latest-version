#include "eq44_bruteforce_reference.hpp"
#include <iostream>
#include <random>
int main(){
    std::mt19937 gen(9917); std::uniform_int_distribution<int> bit(0,Nop-1);
    double max_diff = 0.0;
    for(int sample=0; sample<3000; ++sample){
        const int q=4+2*(sample%2); auto w=std::vector<int>(std::size_t(q));
        // Each generator occurs twice, hence the PMR permutation closes.
        for(int i=0;i<q/2;++i) w[std::size_t(i)]=i%Nop;
        for(int i=q/2;i<q;++i) w[std::size_t(i)]=w[std::size_t(i-q/2)];
        std::shuffle(w.begin(),w.end(),gen);
        auto tr=build_pmr_term_trace(std::uint64_t(sample%64),w.data(),q);
        if(!tr.closed) continue;
        for(int a=0;a<Nop;++a) for(int b=0;b<Nop;++b) for(double t: {0.0,.3,1.5,2.1}){
            const auto x=pmr_term_eq44_bruteforce_rooted(tr,a,b,1.0,t);
            const auto y=pmr_term_eq44_linear_rooted(tr,a,b,1.0,t);
            max_diff = std::max(max_diff, std::abs(x-y));
            if(std::abs(x-y)>1e-10){ std::cerr<<"mismatch sample="<<sample<<" a="<<a<<" b="<<b<<" t="<<t<<" diff="<<std::abs(x-y)<<"\n"; return 1; }
        }
    }
    std::cout<<"linear_vs_bruteforce PASS max_diff="<<max_diff<<"\n"; return 0;
}

#include "eq44_bruteforce_reference.hpp"
#include <cmath>
#include <iostream>
int main(){
    int w[] = {1,0,1,0,2,3,4,4,3,2};
    auto tr = build_pmr_term_trace(0,w,10);
    if(!tr.closed) return 2;
    for(double t : {0.0,0.15,1.5,2.1}) {
        auto x=pmr_term_eq44_bruteforce_rooted(tr,0,1,1.0,t);
        auto y=pmr_term_eq44_linear_rooted(tr,0,1,1.0,t);
        std::cout<<t<<" "<<x<<" "<<y<<" "<<std::abs(x-y)<<"\n";
        if(std::abs(x-y)>1e-12) return 3;
    }
    return 0;
}

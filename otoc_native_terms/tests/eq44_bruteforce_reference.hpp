#pragma once
#include "../src/otoc_term/pmr_term_otoc.hpp"

inline std::complex<double> pmr_term_eq44_bruteforce_rooted(
    const PMRTermTrace& tr, int a, int b, double beta, double t) {
    if (!tr.closed) return {0.0,0.0};
    const int qn=int(tr.word.size());
    if (qn<4 || tr.word[0]!=b) return {0.0,0.0};
    const auto G=pmr_term_exp_divdiff(tr.energies.data(),qn+1,{-beta,0.0});
    if (std::abs(G)==0.0) return {0.0,0.0};
    const std::complex<double> tau1(0,-t),tau2(0,t),tau3(0,-t),tau4(-beta,t);
    std::complex<double> total(0,0);
    for(int k1=1;k1<=qn-3;++k1) if(tr.word[k1]==a)
      for(int k2=k1+1;k2<=qn-2;++k2) if(tr.word[k2]==b)
        for(int k3=k2+1;k3<=qn-1;++k3) if(tr.word[k3]==a)
          total += pmr_term_segment(tr,1,k1,tau1)
                  *pmr_term_segment(tr,k1+1,k2,tau2)
                  *pmr_term_segment(tr,k2+1,k3,tau3)
                  *pmr_term_segment(tr,k3+1,qn,tau4);
    return total/G;
}

#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
static constexpr int Q=8;
static std::vector<int> word;
static unsigned long long closed_count=0, nonzero_count=0;
static double min_abs=1e300, max_abs=0.0;
static long double sum_w=0.0L, sum_abs_w=0.0L, sum_w_f2=0.0L, sum_abs_w_f2=0.0L;
static void consume(std::uint64_t root){
    int dummy=0; const PMRTermTrace tr=build_pmr_term_trace(root,word.data(),Q); if(!tr.closed)return; ++closed_count;
    std::uint64_t state=root; double dprod=1.0; for(int g:word){state^=P_matrix[g].to_ullong();dprod*=pmr_term_d(g,state);}
    const auto G=pmr_term_exp_divdiff(tr.energies.data(),Q+1,{-1.0,0.0}); const double W=dprod*beta_pow_factorial[Q].get_double()*G.real();
    const auto f=pmr_term_eq44_linear_rooted(tr,0,0,1.0,2.10); const double af=std::abs(f); min_abs=std::min(min_abs,af);max_abs=std::max(max_abs,af); if(W!=0.0)++nonzero_count;
    sum_w+=W;sum_abs_w+=std::abs(W);sum_w_f2+=W*af*af;sum_abs_w_f2+=std::abs(W)*af*af;
}
static void rec(int depth,std::uint64_t root){if(depth==Q){consume(root);return;}for(int g=0;g<Nop;++g){word.push_back(g);rec(depth+1,root);word.pop_back();}}
int main(int argc,char**argv){if(argc!=2)return 2;beta=1.0;divdiff_init();divdiff dd(qmax+4,500),ddfs(qmax+4,500),dd1(qmax+4,500),dd2(qmax+4,500);d=&dd;dfs=&ddfs;ds1=&dd1;ds2=&dd2;rec(0,0);for(std::uint64_t r=1;r<(1ULL<<N);++r)rec(0,r);std::ofstream o(argv[1]);o<<std::setprecision(17)<<"q,closed_count,nonzero_weight,min_abs_Fhat,max_abs_Fhat,Z8,sum_abs_weight,weighted_second_moment,abs_weighted_second_moment\n"<<Q<<','<<closed_count<<','<<nonzero_count<<','<<min_abs<<','<<max_abs<<','<<double(sum_w)<<','<<double(sum_abs_w)<<','<<double(sum_w_f2)<<','<<double(sum_abs_w_f2)<<'\n';std::cout<<"closed="<<closed_count<<" min="<<min_abs<<" max="<<max_abs<<"\n";divdiff_clear_up();}

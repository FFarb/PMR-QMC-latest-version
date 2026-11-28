#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <tuple>
#include <vector>
static constexpr int Q=8; static constexpr double T=2.10;
using Key=std::tuple<int,int,int,int,int>;
static std::vector<int> word; static std::map<Key,std::complex<double>> sums; static std::map<Key,unsigned long long> counts;
static void consume(std::uint64_t root){int dummy=0;const PMRTermTrace tr=build_pmr_term_trace(root,word.data(),Q);if(!tr.closed)return;std::uint64_t st=root;double dprod=1.0;for(int g:word){st^=P_matrix[g].to_ullong();dprod*=pmr_term_d(g,st);}const auto G=pmr_term_exp_divdiff(tr.energies.data(),Q+1,{-1.0,0.0});if(std::abs(G)==0.0)return;const double pref=dprod*beta_pow_factorial[Q].get_double();for(int a=0;a<Nop;++a)for(int b=0;b<Nop;++b){if(word[0]!=b)continue;for(int k1=1;k1<=Q-3;++k1)if(word[k1]==a)for(int k2=k1+1;k2<=Q-2;++k2)if(word[k2]==b)for(int k3=k2+1;k3<=Q-1;++k3)if(word[k3]==a){const auto x=pmr_term_segment(tr,1,k1,{0,-T});const auto y=pmr_term_segment(tr,k1+1,k2,{0,T});const auto z=pmr_term_segment(tr,k2+1,k3,{0,-T});const auto u=pmr_term_segment(tr,k3+1,Q,{-1,T});const int m1=k1-1,m2=k2-k1-1,m3=k3-k2-1,m4=Q-k3-1;const Key key{a,b,m1,m2,m3};sums[key]+=pref*x*y*z*u;counts[key]++;}}}
static void rec(int depth,std::uint64_t root){if(depth==Q){consume(root);return;}for(int g=0;g<Nop;++g){word.push_back(g);rec(depth+1,root);word.pop_back();}}
int main(int argc,char**argv){if(argc!=2)return 2;beta=1.0;divdiff_init();divdiff dd(qmax+4,500),ddfs(qmax+4,500),dd1(qmax+4,500),dd2(qmax+4,500);d=&dd;dfs=&ddfs;ds1=&dd1;ds2=&dd2;for(std::uint64_t r=0;r<(1ULL<<N);++r)rec(0,r);std::ofstream o(argv[1]);o<<std::setprecision(17)<<"a,b,m1,m2,m3,m4,N_PMR_Re,N_PMR_Im,cut_count\n";for(int a=0;a<Nop;++a)for(int b=0;b<Nop;++b)for(int m1=0;m1<=4;++m1)for(int m2=0;m2<=4;++m2)for(int m3=0;m3<=4;++m3){int m4=4-m1-m2-m3;if(m4<0)continue;Key k{a,b,m1,m2,m3};auto s=sums[k];o<<a<<','<<b<<','<<m1<<','<<m2<<','<<m3<<','<<m4<<','<<s.real()<<','<<s.imag()<<','<<counts[k]<<'\n';}divdiff_clear_up();}

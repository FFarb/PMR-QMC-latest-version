#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <algorithm>
#include <complex>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

struct Row { unsigned long long m=0; std::vector<double> e; std::string cuts; double af=0.0; };
static std::vector<double> parse_d(const std::string& s){std::vector<double>v;std::stringstream x(s);std::string z;while(std::getline(x,z,';'))if(!z.empty())v.push_back(std::stod(z));return v;}
static std::vector<int> parse_cut(const std::string& s){std::vector<int>v;std::stringstream x(s);std::string z;while(std::getline(x,z,':'))v.push_back(std::stoi(z));return v;}
static std::string node_string(const std::vector<double>&e,int lo,int hi){std::ostringstream s;s<<std::setprecision(17);for(int i=lo;i<=hi;++i){if(i>lo)s<<';';s<<e[std::size_t(i)];}return s.str();}
int main(int argc,char**argv){if(argc!=3)return 2;std::ifstream in(argv[1]);std::string line;std::getline(in,line);std::vector<Row> rows;while(std::getline(in,line)){std::stringstream s(line);std::vector<std::string>f;std::string z;while(std::getline(s,z,','))f.push_back(z);if(f.size()<14)continue;Row r;r.m=std::stoull(f[0]);r.e=parse_d(f[6]);r.cuts=f[10];r.af=std::stod(f[13]);rows.push_back(std::move(r));}std::sort(rows.begin(),rows.end(),[](const Row&a,const Row&b){return a.af>b.af;});std::ofstream out(argv[2]);out<<"rank,measurement_index,cut,G_Re,G_Im,G_nodes,K1_nodes,K1_Re,K1_Im,K2_nodes,K2_Re,K2_Im,K3_nodes,K3_Re,K3_Im,K4_nodes,K4_Re,K4_Im\n"<<std::setprecision(17);const std::complex<double> t1(0,-2.10),t2(0,2.10),t3(0,-2.10),t4(-1,2.10);for(std::size_t ri=0;ri<std::min<std::size_t>(20,rows.size());++ri){const auto&r=rows[ri];const auto G=pmr_term_exp_divdiff(r.e.data(),int(r.e.size()),{-1,0});std::stringstream cs(r.cuts);std::string c;while(std::getline(cs,c,'|')){if(c.empty())continue;auto k=parse_cut(c);if(k.size()!=3)continue;auto K1=pmr_term_exp_divdiff(r.e.data()+1,k[0],t1);auto K2=pmr_term_exp_divdiff(r.e.data()+k[0]+1,k[1]-k[0],t2);auto K3=pmr_term_exp_divdiff(r.e.data()+k[1]+1,k[2]-k[1],t3);auto K4=pmr_term_exp_divdiff(r.e.data()+k[2]+1,int(r.e.size())-k[2]-1,t4);out<<ri+1<<','<<r.m<<','<<c<<','<<G.real()<<','<<G.imag()<<','<<node_string(r.e,0,int(r.e.size())-1)<<','<<node_string(r.e,1,k[0])<<','<<K1.real()<<','<<K1.imag()<<','<<node_string(r.e,k[0]+1,k[1])<<','<<K2.real()<<','<<K2.imag()<<','<<node_string(r.e,k[1]+1,k[2])<<','<<K3.real()<<','<<K3.imag()<<','<<node_string(r.e,k[2]+1,int(r.e.size())-1)<<','<<K4.real()<<','<<K4.imag()<<'\n';}}}

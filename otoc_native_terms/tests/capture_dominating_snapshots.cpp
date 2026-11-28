#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <algorithm>
#include <chrono>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

struct Snapshot {
    std::uint64_t measurement = 0;
    int q = 0;
    std::uint64_t root = 0;
    std::vector<int> word;
    std::vector<std::uint64_t> states;
    std::vector<double> energies;
    std::vector<double> dvals;
    std::string cuts;
    double weight = 0.0;
    double gprod = 0.0;
    std::complex<double> f{0.0,0.0};
};

static std::string ints(const std::vector<int>& v) {
    std::ostringstream s; for (std::size_t i=0;i<v.size();++i) { if(i) s<<';'; s<<v[i]; } return s.str();
}
static std::string uints(const std::vector<std::uint64_t>& v) {
    std::ostringstream s; for (std::size_t i=0;i<v.size();++i) { if(i) s<<';'; s<<v[i]; } return s.str();
}
static std::string doubles(const std::vector<double>& v) {
    std::ostringstream s; s<<std::setprecision(17); for (std::size_t i=0;i<v.size();++i) { if(i) s<<';'; s<<v[i]; } return s.str();
}
static Snapshot make_snapshot(std::uint64_t m, const PMRTermTrace& tr, double w, const std::complex<double>& f) {
    Snapshot s; s.measurement=m; s.q=int(tr.word.size()); s.root=tr.root; s.word=tr.word; s.states=tr.states; s.energies=tr.energies; s.weight=w; s.f=f;
    s.gprod=pmr_term_exp_divdiff(tr.energies.data(), int(tr.energies.size()), {-1.0,0.0}).real();
    std::uint64_t state=tr.root;
    for(int g:tr.word){ state ^= P_matrix[g].to_ullong(); s.dvals.push_back(pmr_term_d(g,state)); }
    std::ostringstream c;
    const int qn=int(tr.word.size());
    if (tr.closed && qn>=4 && tr.word[0]==0) {
        for(int k1=1;k1<=qn-3;++k1) if(tr.word[k1]==0)
            for(int k2=k1+1;k2<=qn-2;++k2) if(tr.word[k2]==0)
                for(int k3=k2+1;k3<=qn-1;++k3) if(tr.word[k3]==0){ if(c.tellp()>0)c<<'|'; c<<k1<<':'<<k2<<':'<<k3; }
    }
    s.cuts=c.str(); return s;
}
static void insert_top(std::vector<Snapshot>& v, Snapshot s, int kind) {
    v.push_back(std::move(s));
    auto cmp=[kind](const Snapshot& a,const Snapshot& b){
        const double xa=kind==0?std::abs(a.f):(kind==1?std::abs(a.f.real()):std::abs(a.f.imag()));
        const double xb=kind==0?std::abs(b.f):(kind==1?std::abs(b.f.real()):std::abs(b.f.imag())); return xa>xb;
    };
    std::sort(v.begin(),v.end(),cmp); if(v.size()>100) v.resize(100);
}
static void write_row(std::ofstream& o,const Snapshot& s,int ra,int rr,int ri,std::uint64_t samples){
    o<<s.measurement<<','<<s.root<<','<<s.q<<','<<s.word.size()<<','<<ints(s.word)<<','<<uints(s.states)<<','<<doubles(s.energies)<<','<<doubles(s.dvals)<<','<<s.weight<<','<<s.gprod<<','<<s.cuts<<','<<s.f.real()<<','<<s.f.imag()<<','<<std::abs(s.f)<<','<<s.f.real()/double(samples)<<','<<s.f.imag()/double(samples)<<','<<ra<<','<<rr<<','<<ri<<'\n';
}

int main(int argc,char**argv){
    if(argc!=4){std::cerr<<"usage: capture_dominating_snapshots samples seed output_prefix\n";return 2;}
    const std::uint64_t samples=std::stoull(argv[1]); const unsigned seed=unsigned(std::stoul(argv[2])); const std::string p=argv[3];
    beta=1.0; rng_seed_override=int(seed); mpi_rank=0; mpi_size=1; divdiff_init();
    divdiff dd(qmax+4,500),ddfs0(qmax+4,500),dd1(qmax+4,500),dd2(qmax+4,500); d=&dd;dfs=&ddfs0;ds1=&dd1;ds2=&dd2;init_rng();init();
    for(step=0;step<Tsteps;++step) update();
    std::vector<Snapshot> topA,topR,topI,all6,all8; std::vector<std::uint64_t> count_q(std::size_t(qmax+1),0); long double sumr=0.0L,sumi=0.0L; const auto started=std::chrono::steady_clock::now();
    for(std::uint64_t m=0;m<samples;++m){
        for(step=0;step<stepsPerMeasurement;++step) update();
        currWeight=GetWeight(); const double w=currWeight.get_double(); const PMRTermTrace tr=build_pmr_term_trace(z.to_ullong(),Sq,q);
        ++count_q[std::size_t(q)]; const auto f=pmr_term_eq44_linear_rooted(tr,0,0,1.0,2.10); sumr+=f.real();sumi+=f.imag(); Snapshot s=make_snapshot(m,tr,w,f);
        if(s.q==6) all6.push_back(s); if(s.q==8) all8.push_back(s);
        insert_top(topA,s,0); insert_top(topR,s,1); insert_top(topI,std::move(s),2);
    }
    std::map<std::uint64_t,Snapshot> uni; for(const auto& s:topA)uni.emplace(s.measurement,s); for(const auto& s:topR)uni.emplace(s.measurement,s); for(const auto& s:topI)uni.emplace(s.measurement,s);
    std::map<std::uint64_t,int> ra,rr,ri; for(std::size_t i=0;i<topA.size();++i)ra[topA[i].measurement]=int(i+1); for(std::size_t i=0;i<topR.size();++i)rr[topR[i].measurement]=int(i+1); for(std::size_t i=0;i<topI.size();++i)ri[topI[i].measurement]=int(i+1);
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    auto write_file=[&](const std::string& fn,const std::map<std::uint64_t,Snapshot>& data){std::ofstream o(fn);o<<"measurement_index,z0,q,word_length,word,states,energies,destination_D,GetWeight,G_C_prod,cuts,Fhat_Re,Fhat_Im,abs_Fhat,contribution_Re,contribution_Im,top_abs_rank,top_Re_rank,top_Im_rank\n"<<std::setprecision(17);for(const auto&kv:data)write_row(o,kv.second,ra[kv.first],rr[kv.first],ri[kv.first],samples);};
    std::sort(all6.begin(),all6.end(),[](const Snapshot&a,const Snapshot&b){return std::abs(a.f)>std::abs(b.f);});
    std::sort(all8.begin(),all8.end(),[](const Snapshot&a,const Snapshot&b){return std::abs(a.f)>std::abs(b.f);});
    write_file(p+"/dominating_snapshots.csv",uni);
    auto write_vec=[&](const std::string& fn,const std::vector<Snapshot>& vv){std::ofstream o(fn);o<<"measurement_index,z0,q,word_length,word,states,energies,destination_D,GetWeight,G_C_prod,cuts,Fhat_Re,Fhat_Im,abs_Fhat,contribution_Re,contribution_Im,top_abs_rank,top_Re_rank,top_Im_rank\n"<<std::setprecision(17);for(const auto&s:vv)write_row(o,s,ra[s.measurement],rr[s.measurement],ri[s.measurement],samples);};
    write_vec(p+"/q6_sorted_snapshots.csv",all6); write_vec(p+"/all_q8_snapshots.csv",all8);
    std::ofstream meta(p+"/capture.meta.txt");meta<<std::setprecision(17)<<"N="<<N<<" samples="<<samples<<" seed="<<seed<<" mean_Re="<<double(sumr/samples)<<" mean_Im="<<double(sumi/samples)<<" q6="<<all6.size()<<" q8="<<all8.size()<<" runtime="<<elapsed<<"\nq_counts=";for(int qi=0;qi<=qmax;++qi){if(qi)meta<<';';meta<<qi<<':'<<count_q[std::size_t(qi)];}meta<<"\n";
    std::cout<<std::setprecision(17)<<"N="<<N<<" samples="<<samples<<" mean=("<<double(sumr/samples)<<","<<double(sumi/samples)<<") q6="<<all6.size()<<" q8="<<all8.size()<<" seconds="<<elapsed<<"\n";
    divdiff_clear_up(); return 0;
}

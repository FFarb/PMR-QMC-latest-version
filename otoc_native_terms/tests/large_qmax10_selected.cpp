#include "../src/otoc_term/pmr_term_otoc.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <algorithm>
#include <vector>

#ifndef CHECKPOINT_INTERVAL
#define CHECKPOINT_INTERVAL 100000ULL
#endif

struct Point { int a, b; double t; };
static const std::vector<Point> POINTS = {
    {0,0,2.10}, {0,0,1.50}, {0,0,0.30}, {0,0,0.00},
    {1,1,2.10}, {1,1,1.50}
};
static const int QORDERS[] = {0,2,4,6,8};

struct Acc {
    std::complex<long double> sum{0.0L,0.0L};
    long double sum_re2=0.0L, sum_im2=0.0L;
};
static std::string out_dir;
static std::ofstream ck, qr, ev;
static std::vector<Acc> acc;
static long double q_sum[5] = {}, q_count[5] = {};
static long double q_sum_re[5][6] = {}, q_sum_im[5][6] = {};
static long double q8_sum_re2[6] = {}, q8_sum_im2[6] = {};
static unsigned long long total_q8=0;
static double q8_max_abs=0.0;
static unsigned long long tail_counts[5] = {};
struct Q8Event { std::uint64_t measurement, z0; std::vector<int> word; double re, im, abs; };
static std::vector<Q8Event> top_q8;

static int qi(int qn) { for (int i=0;i<5;i++) if (QORDERS[i]==qn) return i; return -1; }
static void write_checkpoint(std::uint64_t n) {
    const long double inv=1.0L/static_cast<long double>(n);
    ck << std::setprecision(17);
    for (std::size_t p=0;p<POINTS.size();++p) {
        const auto& x=acc[p];
        const long double mr=x.sum.real()*inv, mi=x.sum.imag()*inv;
        const long double vr=std::max(0.0L,x.sum_re2*inv-mr*mr);
        const long double vi=std::max(0.0L,x.sum_im2*inv-mi*mi);
        const long double sr=std::sqrt(vr/static_cast<long double>(std::max<std::uint64_t>(1,n-1)));
        const long double si=std::sqrt(vi/static_cast<long double>(std::max<std::uint64_t>(1,n-1)));
        const long double q8n=q_count[4];
        const long double q8mr=q8n>0 ? q_sum_re[4][p]/q8n : 0.0L;
        const long double q8mi=q8n>0 ? q_sum_im[4][p]/q8n : 0.0L;
        const long double q8sr=(q8n>1) ? std::sqrt(std::max(0.0L,q8_sum_re2[p]/q8n-q8mr*q8mr)/(q8n-1.0L)) : 0.0L;
        const long double q8si=(q8n>1) ? std::sqrt(std::max(0.0L,q8_sum_im2[p]/q8n-q8mi*q8mi)/(q8n-1.0L)) : 0.0L;
        ck << n << ',' << POINTS[p].a << ',' << POINTS[p].b << ',' << POINTS[p].t << ','
           << double(mr) << ',' << double(mi) << ',' << double(sr) << ',' << double(si);
        for(int j=0;j<5;j++) ck << ',' << static_cast<unsigned long long>(q_count[j]);
        for(int j=0;j<5;j++) ck << ',' << double(q_sum_re[j][p]*inv) << ',' << double(q_sum_im[j][p]*inv);
        ck << ',' << double(q8mr) << ',' << double(q8mi) << ',' << double(q8sr) << ',' << double(q8si);
        ck << '\n';
    }
    for(int j=0;j<5;j++) for(std::size_t p=0;p<POINTS.size();++p) {
        qr << n << ',' << QORDERS[j] << ',' << POINTS[p].a << ',' << POINTS[p].b << ',' << POINTS[p].t << ','
           << static_cast<unsigned long long>(q_count[j]) << ','
           << double(q_count[j]*inv) << ',' << double(q_sum_re[j][p]*inv) << ',' << double(q_sum_im[j][p]*inv);
        if(q_count[j]>0) qr << ',' << double(q_sum_re[j][p]/q_count[j]) << ',' << double(q_sum_im[j][p]/q_count[j]);
        else qr << ",,";
        qr << '\n';
    }
    ck.flush(); qr.flush(); ev.flush();
    std::cout << "checkpoint " << n << "/" << n << " q8=" << total_q8
              << " q8_max_abs=" << q8_max_abs << std::endl;
}

int main(int argc,char**argv){
    if(argc<4){std::cerr<<"usage: large_qmax10_selected samples seed output_dir\n";return 2;}
    const std::uint64_t samples=std::stoull(argv[1]); const unsigned seed=unsigned(std::stoul(argv[2])); out_dir=argv[3];
    std::filesystem::create_directories(out_dir);
    ck.open(out_dir+"/checkpoints.csv"); qr.open(out_dir+"/q_resolved_contributions.csv"); ev.open(out_dir+"/q8_events.csv");
    ck << "N_MC,a,b,t,mean_Re,mean_Im,stderr_Re,stderr_Im,q0_count,q2_count,q4_count,q6_count,q8_count";
    for(int j=0;j<5;j++) ck<<",q"<<QORDERS[j]<<"_contrib_Re,q"<<QORDERS[j]<<"_contrib_Im";
    ck << ",q8_conditional_Re,q8_conditional_Im,q8_conditional_stderr_Re,q8_conditional_stderr_Im\n";
    qr << "N_MC,q,a,b,t,count,frequency,contribution_Re,contribution_Im,conditional_Re,conditional_Im\n";
    ev << "measurement,z0,q,word,Fhat_Re,Fhat_Im,abs_Fhat\n";
    acc.assign(POINTS.size(),{});
    beta=1.0; rng_seed_override=int(seed); mpi_rank=0; mpi_size=1; divdiff_init();
    divdiff dd(qmax+4,500), ddfs(qmax+4,500), dd1(qmax+4,500), dd2(qmax+4,500); d=&dd; dfs=&ddfs; ds1=&dd1; ds2=&dd2;
    init_rng(); init();
    for(step=0;step<Tsteps;++step) update();
    const auto started=std::chrono::steady_clock::now();
    for(std::uint64_t sample=0;sample<samples;++sample){
        for(step=0;step<stepsPerMeasurement;++step) update();
        const PMRTermTrace tr=build_pmr_term_trace(z.to_ullong(),Sq,q);
        const int j=qi(q); if(j>=0){q_count[j]+=1.0L; q_sum[j]+=1.0L;}
        std::vector<std::complex<double>> vals(POINTS.size());
        for(std::size_t p=0;p<POINTS.size();++p){
            vals[p]=pmr_term_eq44_linear_rooted(tr,POINTS[p].a,POINTS[p].b,1.0,POINTS[p].t);
            const auto x=vals[p]; auto& aacc=acc[p]; aacc.sum += std::complex<long double>(x.real(),x.imag());
            aacc.sum_re2 += static_cast<long double>(x.real())*x.real(); aacc.sum_im2 += static_cast<long double>(x.imag())*x.imag();
            if(j>=0){q_sum_re[j][p]+=x.real(); q_sum_im[j][p]+=x.imag();}
        }
        if(q==8){
            ++total_q8; const double af=std::abs(vals[0]); if(af>q8_max_abs) q8_max_abs=af;
            const double thresholds[]={1e5,2e5,4e5,6e5,1e6}; for(int k=0;k<5;k++) if(af>thresholds[k]) ++tail_counts[k];
            q8_sum_re2[0] += static_cast<long double>(vals[0].real())*vals[0].real();
            q8_sum_im2[0] += static_cast<long double>(vals[0].imag())*vals[0].imag();
            for(std::size_t p=1;p<POINTS.size();++p){
                q8_sum_re2[p] += static_cast<long double>(vals[p].real())*vals[p].real();
                q8_sum_im2[p] += static_cast<long double>(vals[p].imag())*vals[p].imag();
            }
            Q8Event e{sample+1,z.to_ullong(),std::vector<int>(Sq,Sq+q),vals[0].real(),vals[0].imag(),af};
            top_q8.push_back(std::move(e));
            std::sort(top_q8.begin(),top_q8.end(),[](const Q8Event& x,const Q8Event& y){return x.abs>y.abs;});
            if(top_q8.size()>100) top_q8.resize(100);
        }
        if((sample+1)%CHECKPOINT_INTERVAL==0) write_checkpoint(sample+1);
    }
    std::sort(top_q8.begin(),top_q8.end(),[](const Q8Event& x,const Q8Event& y){return x.abs>y.abs;});
    for(const auto& e:top_q8){ ev << e.measurement << ',' << e.z0 << ',' << e.word.size() << ',';
        for(std::size_t k=0;k<e.word.size();++k){if(k)ev<<';';ev<<e.word[k];}
        ev << ',' << std::setprecision(17) << e.re << ',' << e.im << ',' << e.abs << '\n'; }
    std::ofstream sum(out_dir+"/final_summary.csv"); sum<<"samples,seed,q8_count,q8_max_abs,tail_gt_1e5,tail_gt_2e5,tail_gt_4e5,tail_gt_6e5,tail_gt_1e6,seconds,samples_per_sec\n";
    const double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    sum<<samples<<','<<seed<<','<<total_q8<<','<<q8_max_abs; for(int k=0;k<5;k++)sum<<','<<tail_counts[k]; sum<<','<<sec<<','<<double(samples)/sec<<'\n';
    sum.close(); ck.close(); qr.close(); ev.close(); divdiff_clear_up();
    std::cout<<"completed samples="<<samples<<" q8="<<total_q8<<" seconds="<<sec<<" samples_per_sec="<<double(samples)/sec<<std::endl;
}

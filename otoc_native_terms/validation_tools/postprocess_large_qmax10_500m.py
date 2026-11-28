import csv, math
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[2]
RUN = BASE / 'benchmark_run' / 'large_run_qmax10_500m'
QCSV = BASE / 'benchmark_run' / 'core_vs_literal_eq40_diag' / 'n4_core_sum.csv.q.csv'
EDCSV = BASE / 'benchmark_run' / 'pmr_term_otoc_final_validation_1m' / 'ed_n4.csv'
POINTS = [(0,0,0.0),(0,0,0.3),(0,0,1.5),(0,0,2.1),(1,1,1.5),(1,1,2.1)]
MAJOR = {10_000_000,20_000_000,50_000_000,100_000_000,150_000_000,200_000_000,300_000_000,400_000_000,500_000_000}

def rows(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def tk(x): return round(float(x), 10)
def cpl(r, re='N_q_Re', im='N_q_Im'): return complex(float(r[re]), float(r[im]))

def main():
    ck = rows(RUN/'checkpoints.csv'); qrows = rows(QCSV); edrows = rows(EDCSV)
    qz = {}; nq = {}; ed = {}
    for r in qrows:
        q = int(r['q']); qz[q] = float(r['Z_q'])
        nq[(q,int(r['a']),int(r['b']),tk(r['t']))] = cpl(r)
    for r in edrows: ed[(int(r['a']),int(r['b']),tk(r['t']))] = cpl(r,'ED_Re','ED_Im')
    qorders = [0,2,4,6,8]; z8 = sum(qz[q] for q in qorders)
    target = {p: sum((nq[(q,p[0],p[1],tk(p[2]))] for q in qorders), 0j)/z8 for p in POINTS}
    p8 = qz[8]/z8; expected_q8 = 500_000_000*p8
    norm = []
    for r in ck:
        p=(int(r['a']),int(r['b']),tk(r['t'])); n=int(r['N_MC']); c=int(r['q8_count']); freq=c/n
        norm.append({'N_MC':n,'a':p[0],'b':p[1],'t':float(r['t']),'MC_Re':float(r['mean_Re']),'MC_Im':float(r['mean_Im']),
          'stderr_Re':float(r['stderr_Re']),'stderr_Im':float(r['stderr_Im']),'target_Re':target[p].real,'target_Im':target[p].imag,
          'delta_Re':float(r['mean_Re'])-target[p].real,'delta_Im':float(r['mean_Im'])-target[p].imag,
          'q8_count':c,'q8_frequency':freq,'q8_conditional_Re':(float(r['q8_conditional_Re']) if r['q8_conditional_Re'] else float('nan')),
          'q8_conditional_Im':(float(r['q8_conditional_Im']) if r['q8_conditional_Im'] else float('nan')),
          'q8_conditional_stderr_Re':(float(r['q8_conditional_stderr_Re']) if r['q8_conditional_stderr_Re'] else float('nan')),
          'q8_conditional_stderr_Im':(float(r['q8_conditional_stderr_Im']) if r['q8_conditional_stderr_Im'] else float('nan')),
          'q8_contrib_Re':float(r['q8_contrib_Re']),'q8_contrib_Im':float(r['q8_contrib_Im'])})
    fields=list(norm[0]);
    with (RUN/'checkpoint_summary.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(norm)
    # Plot all requested points, linear and log-x.
    for mode in ('total','q8','z'):
        for logx in (False, True):
            fig, ax = plt.subplots(3,2,figsize=(14,12)); ax=ax.ravel()
            for a,p in zip(ax,POINTS):
                rr=[x for x in norm if x['a']==p[0] and x['b']==p[1] and abs(x['t']-p[2])<1e-8]; rr.sort(key=lambda x:x['N_MC'])
                x=np.array([r['N_MC'] for r in rr],float)
                if mode=='total':
                    a.plot(x,[r['MC_Re'] for r in rr],label='MC Re',color='C0'); a.plot(x,[r['MC_Im'] for r in rr],label='MC Im',color='C1'); a.axhline(target[p].real,color='C0',ls='--',label='exact q<=8 Re'); a.axhline(target[p].imag,color='C1',ls='--',label='exact q<=8 Im')
                elif mode=='q8':
                    a.plot(x,[r['q8_conditional_Re'] for r in rr],label='q8 Re',color='C0'); a.plot(x,[r['q8_conditional_Im'] for r in rr],label='q8 Im',color='C1'); a.axhline(-1572.209845021659,color='C0',ls='--',label='exact q8 Re'); a.axhline(-1296.366146343240,color='C1',ls='--',label='exact q8 Im')
                else:
                    a.plot(x,[((r['MC_Re']-target[p].real)/r['stderr_Re'] if r['stderr_Re'] else np.nan) for r in rr],label='z Re',color='C0'); a.plot(x,[((r['MC_Im']-target[p].imag)/r['stderr_Im'] if r['stderr_Im'] else np.nan) for r in rr],label='z Im',color='C1'); a.axhline(0,color='k',lw=.8)
                if logx: a.set_xscale('log')
                a.set_title(f'a={p[0]}, b={p[1]}, t={p[2]:g}'); a.grid(alpha=.3); a.legend(fontsize=7)
                a.set_xlabel('samples'); a.set_ylabel(mode)
            fig.tight_layout(); fig.savefig(RUN/f'convergence_{mode}_{"log" if logx else "linear"}.png',dpi=150); plt.close(fig)
    final = [r for r in norm if r['N_MC']==500_000_000]
    key = next(r for r in final if r['a']==0 and r['b']==0 and abs(r['t']-2.1)<1e-8)
    fs = rows(RUN/'final_summary.csv')[0]
    report=['# LARGE RUN q<=8 CONTROL (500M samples)','', 'No production, PMRQMC core, sampler, or Eq.44 estimator changes were made.', '', f"Run: n=4, beta=1, qmax=10 (observed q<=8), seed={fs['seed']}, samples={fs['samples']}.", f"Runtime: {fs['seconds']} s; samples/sec: {fs['samples_per_sec']}.", f"q8 observed={fs['q8_count']}; exact expected={expected_q8:.6f}; max |Fhat|={fs['q8_max_abs']}.", '', '## Exact targets', f"Key exact q<=8 target: {target[(0,0,2.1)].real:.17g} {target[(0,0,2.1)].imag:+.17g} i", f"q8 exact conditional mean: -1572.209845021659 -1296.366146343240 i", '', '## Major checkpoint trajectory (key point)']
    report += ['', '|N|MC Re|MC Im|delta Re|delta Im|z Re|z Im|q8 count|q8 cond Re|q8 cond Im|q8 cond stderr Re|q8 cond stderr Im|','|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in norm:
        if r['N_MC'] in MAJOR and r['a']==0 and r['b']==0 and abs(r['t']-2.1)<1e-8:
            report.append(f"|{r['N_MC']}|{r['MC_Re']:.12g}|{r['MC_Im']:.12g}|{r['delta_Re']:.12g}|{r['delta_Im']:.12g}|{r['delta_Re']/r['stderr_Re']:.5g}|{r['delta_Im']/r['stderr_Im']:.5g}|{r['q8_count']}|{r['q8_conditional_Re']:.12g}|{r['q8_conditional_Im']:.12g}|{r['q8_conditional_stderr_Re']:.12g}|{r['q8_conditional_stderr_Im']:.12g}|")
    report += ['', '## Final selected points','', '|a|b|t|MC Re|MC Im|stderr Re|stderr Im|exact q<=8 Re|exact q<=8 Im|delta Re|delta Im|z Re|z Im|q8 cond Re|q8 cond Im|','|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in final:
        if any(r['a']==p[0] and r['b']==p[1] and abs(r['t']-p[2])<1e-8 for p in POINTS):
            zr = r['delta_Re']/r['stderr_Re'] if r['stderr_Re'] else float('nan'); zi = r['delta_Im']/r['stderr_Im'] if r['stderr_Im'] else float('nan')
            report.append(f"|{r['a']}|{r['b']}|{r['t']:g}|{r['MC_Re']:.12g}|{r['MC_Im']:.12g}|{r['stderr_Re']:.8g}|{r['stderr_Im']:.8g}|{r['target_Re']:.12g}|{r['target_Im']:.12g}|{r['delta_Re']:.12g}|{r['delta_Im']:.12g}|{zr:.6g}|{zi:.6g}|{r['q8_conditional_Re']:.12g}|{r['q8_conditional_Im']:.12g}|")
    report += ['', '## q8 tails', f"Observed counts: >1e5={fs['tail_gt_1e5']}, >2e5={fs['tail_gt_2e5']}, >4e5={fs['tail_gt_4e5']}, >6e5={fs['tail_gt_6e5']}, >1e6={fs['tail_gt_1e6']}.", 'Expected q8 count from exact q<=8 sector: %.6f.'%expected_q8, '', 'Artifacts: checkpoints.csv, checkpoint_summary.csv, q_resolved_contributions.csv, q8_events.csv, final_summary.csv, convergence_total_linear.png, convergence_total_log.png, convergence_q8_linear.png, convergence_q8_log.png, convergence_z_linear.png, convergence_z_log.png.']
    (RUN/'LARGE_RUN_REPORT.md').write_text('\n'.join(report)+'\n',encoding='utf-8')
    print('\n'.join(report))

if __name__=='__main__': main()

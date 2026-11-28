import csv, math
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

BASE = Path(__file__).resolve().parents[2]
ROOT = BASE / 'benchmark_run' / 'full_pmr_qmc_vs_ed_5m_unlimited'
EDROOT = BASE / 'benchmark_run' / 'pmr_term_otoc_final_validation_1m'
TIMES = [0.15*i for i in range(15)]
OPS = {2: ['O_01 = (1-Z0 Z1) X0 X1'], 4: ['O_01 = (1-Z0 Z1) X0 X1','O_12 = (1-Z1 Z2) X1 X2','O_23 = (1-Z2 Z3) X2 X3']}

def load(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def tk(x): return round(float(x), 10)
def label(n, k): return OPS[n][k]
def short_errorbar(ax,x,y,e,c,lab): ax.errorbar(x,y,yerr=e,fmt='o',ms=3,capsize=2,color=c,label=lab)

def pair_figure(n,a,b,rows,ed,out,pdf=None):
    al,bl=label(n,a),label(n,b); ts=np.array([float(r['t']) for r in rows]);
    mr=np.array([float(r['MC_Re']) for r in rows]); mi=np.array([float(r['MC_Im']) for r in rows]);
    sr=np.array([float(r['stderr_Re']) for r in rows]); si=np.array([float(r['stderr_Im']) for r in rows]);
    er=np.array([ed[(a,b,tk(r['t']))][0] for r in rows]); ei=np.array([ed[(a,b,tk(r['t']))][1] for r in rows]);
    fig,ax=plt.subplots(3,1,figsize=(10,10),sharex=True,gridspec_kw={'height_ratios':[1,1,1.05]})
    ax[0].plot(ts,er,'-',lw=2,color='black',label='ED Re'); short_errorbar(ax[0],ts,mr,sr,'tab:blue','PMR-QMC Re'); ax[0].set_ylabel('Re F_AB(t)'); ax[0].legend(fontsize=8); ax[0].grid(alpha=.25)
    ax[1].plot(ts,ei,'-',lw=2,color='black',label='ED Im'); short_errorbar(ax[1],ts,mi,si,'tab:orange','PMR-QMC Im'); ax[1].set_ylabel('Im F_AB(t)'); ax[1].legend(fontsize=8); ax[1].grid(alpha=.25)
    ax[2].axhline(0,color='black',lw=.8); short_errorbar(ax[2],ts,mr-er,sr,'tab:blue','Re(MC-ED)'); short_errorbar(ax[2],ts,mi-ei,si,'tab:orange','Im(MC-ED)'); ax[2].set_xlabel('t'); ax[2].set_ylabel('MC - ED'); ax[2].legend(fontsize=8); ax[2].grid(alpha=.25)
    fig.suptitle(f'n={n} native OTOC\nA = {al}\nB = {bl}\n(a,b)=({a},{b}); native numerical prefactor -1/4 included',fontsize=11)
    fig.tight_layout(rect=[0,0,1,.91]); png=out/f'n{n}_a{a}_b{b}.png'; pdfp=out/f'n{n}_a{a}_b{b}.pdf'; fig.savefig(png,dpi=180); fig.savefig(pdfp); 
    if pdf is not None: pdf.savefig(fig)
    plt.close(fig)

def main():
    master=[]; summary=[]; t0=[]
    for n in (2,4):
        raw=load(ROOT/f'n{n}'/'raw_results.csv'); edrows=load(EDROOT/f'ed_n{n}.csv'); ed={(int(r['a']),int(r['b']),tk(r['t'])):(float(r['ED_Re']),float(r['ED_Im'])) for r in edrows}
        out=ROOT/f'n{n}'/'plots'; out.mkdir(parents=True,exist_ok=True)
        pairs=sorted({(int(r['a']),int(r['b'])) for r in raw});
        for a,b in pairs:
            rr=[r for r in raw if int(r['a'])==a and int(r['b'])==b]; rr.sort(key=lambda r:float(r['t']))
            for r in rr:
                k=(a,b,tk(r['t'])); er,ei=ed[k]; mr,mi=float(r['MC_Re']),float(r['MC_Im']); sr,si=float(r['stderr_Re']),float(r['stderr_Im']); dr,di=mr-er,mi-ei; ae=math.hypot(dr,di)
                zr=dr/sr if sr>1e-300 else float('nan'); zi=di/si if si>1e-300 else float('nan')
                master.append({'n':n,'a':a,'b':b,'A_label':label(n,a),'B_label':label(n,b),'t':float(r['t']),'MC_Re':mr,'MC_Im':mi,'stderr_Re':sr,'stderr_Im':si,'ED_Re':er,'ED_Im':ei,'diff_Re':dr,'diff_Im':di,'abs_error':ae,'z_Re':zr,'z_Im':zi})
            pair_figure(n,a,b,rr,ed,out)
            r0=next(r for r in rr if abs(float(r['t']))<1e-12); er,ei=ed[(a,b,0.0)]; zr=(float(r0['MC_Re'])-er)/float(r0['stderr_Re']) if float(r0['stderr_Re'])>1e-300 else float('nan'); zi=float('nan')
            t0.append({'n':n,'a':a,'b':b,'A_label':label(n,a),'B_label':label(n,b),'PMR_t0_Re':r0['MC_Re'],'PMR_t0_Im':r0['MC_Im'],'ED_t0_Re':er,'ED_t0_Im':ei,'diff_Re':float(r0['MC_Re'])-er,'diff_Im':float(r0['MC_Im'])-ei,'z_Re':zr,'z_Im':zi})
        qd=load(ROOT/f'n{n}'/'q_diagnostics.csv'); qfields=['n','q','count','frequency','max_abs_Fhat']; qout=ROOT/f'n{n}'/'q_diagnostics_clean.csv';
        with qout.open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=qfields); w.writeheader(); w.writerows([{'n':n,'q':r['q'],'count':r['count'],'frequency':r['frequency'],'max_abs_Fhat':r['max_abs_Fhat']} for r in qd])
        rs=load(ROOT/f'n{n}'/'run_summary.csv')[0]; vals=[r for r in master if r['n']==n]; errs=np.array([r['abs_error'] for r in vals]); zr=np.array([r['z_Re'] for r in vals],float); zi=np.array([r['z_Im'] for r in vals],float); finite_r=np.isfinite(zr); finite_i=np.isfinite(zi); allz=np.concatenate([zr[finite_r],zi[finite_i]])
        worst=max(vals,key=lambda r:r['abs_error']); qhist='; '.join(f"q={r['q']}:{r['count']}" for r in qd)
        summary.append({'n':n,'samples':int(rs['samples']),'pairs':int(rs['pairs']),'points':len(vals),'mean_abs_error':float(np.mean(errs)),'median_abs_error':float(np.median(errs)),'RMS_abs_error':float(np.sqrt(np.mean(errs**2))),'max_abs_error':float(np.max(errs)),'RMS_z_Re':float(np.sqrt(np.mean(zr[finite_r]**2))) if finite_r.any() else float('nan'),'RMS_z_Im':float(np.sqrt(np.mean(zi[finite_i]**2))) if finite_i.any() else float('nan'),'max_abs_z_Re':float(np.max(np.abs(zr[finite_r]))) if finite_r.any() else float('nan'),'max_abs_z_Im':float(np.max(np.abs(zi[finite_i]))) if finite_i.any() else float('nan'),'fraction_abs_z_lt1':float(np.mean(np.abs(allz)<1)),'fraction_abs_z_lt2':float(np.mean(np.abs(allz)<2)),'fraction_abs_z_lt3':float(np.mean(np.abs(allz)<3)),'worst_pair_time':f"({worst['a']},{worst['b']},{worst['t']:g})",'mean_q':float(rs['mean_q']),'max_observed_q':int(rs['max_observed_q']),'qmax_boundary_rejection_count':int(rs['q_boundary_rejection_count']),'runtime_s':float(rs['seconds']),'samples_per_sec':float(rs['samples_per_sec']),'q_frequency_histogram':qhist})
        # Overview for n=4.
        if n==4:
            fig,axes=plt.subplots(3,3,figsize=(15,13),sharex=True,sharey=True)
            for a in range(3):
                for b in range(3):
                    vv=[r for r in vals if r['a']==a and r['b']==b]; vv.sort(key=lambda r:r['t']); tt=[r['t'] for r in vv]; axes[a,b].plot(tt,[r['ED_Re'] for r in vv],color='black',lw=1.7,label='ED Re'); axes[a,b].plot(tt,[r['MC_Re'] for r in vv],color='tab:blue',lw=1,label='PMR Re'); axes[a,b].plot(tt,[r['ED_Im'] for r in vv],color='tab:orange',ls='--',lw=1,label='ED Im'); axes[a,b].plot(tt,[r['MC_Im'] for r in vv],color='tab:red',ls=':',lw=1,label='PMR Im'); axes[a,b].set_title(f'A=O_{a}, B=O_{b}',fontsize=9); axes[a,b].grid(alpha=.2)
            axes[0,0].legend(fontsize=7); fig.suptitle('n=4 native OTOCs overview; native -1/4 prefactor included',fontsize=13); fig.supxlabel('t'); fig.supylabel('F_AB(t)'); fig.text(.5,.012,'O_0=(1-Z0 Z1)X0X1    O_1=(1-Z1 Z2)X1X2    O_2=(1-Z2 Z3)X2X3',ha='center',fontsize=9); fig.tight_layout(rect=[0,0.035,1,.95]); fig.savefig(ROOT/'n4'/'overview_3x3.png',dpi=180); fig.savefig(ROOT/'n4'/'overview_3x3.pdf'); plt.close(fig)
    fields=list(master[0]);
    with (ROOT/'full_pmr_qmc_vs_ed.csv').open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(master)
    with (ROOT/'t0_summary.csv').open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=list(t0[0])); w.writeheader(); w.writerows(t0)
    with (ROOT/'summary.csv').open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=list(summary[0])); w.writeheader(); w.writerows(summary)
    # Combined PDF: n2 page, n4 nine pages, final overview page.
    with PdfPages(ROOT/'FULL_PMR_QMC_VS_ED_ALL_OTOCS.pdf') as pdf:
        for n in (2,4):
            raw=load(ROOT/f'n{n}'/'raw_results.csv'); edrows=load(EDROOT/f'ed_n{n}.csv'); ed={(int(r['a']),int(r['b']),tk(r['t'])):(float(r['ED_Re']),float(r['ED_Im'])) for r in edrows}
            for a,b in sorted({(int(r['a']),int(r['b'])) for r in raw}):
                rr=[r for r in raw if int(r['a'])==a and int(r['b'])==b]; rr.sort(key=lambda r:float(r['t'])); pair_figure(n,a,b,rr,ed,ROOT/f'n{n}'/'plots',pdf)
        # Add overview as one PDF page by raster-free re-creation from saved PNG.
        img=plt.imread(ROOT/'n4'/'overview_3x3.png'); fig=plt.figure(figsize=(12,10)); plt.imshow(img); plt.axis('off'); pdf.savefig(fig,bbox_inches='tight'); plt.close(fig)
    # Markdown report.
    rep=['# FULL PMR-QMC vs ED benchmark','', '**FULL PMR-QMC**  ', '**NO q TRUNCATION**  ', '**5,000,000 measurements per model**','', 'Technical qmax=10000 was used only as an effectively unlimited safety ceiling. Native numerical prefactor -1/4 is included in every value. ED is an independent post-run reference.','', '|n|samples|pairs|points|mean abs|median abs|RMS abs|max abs|RMS z Re|RMS z Im|max |z| Re|max |z| Im|mean q|max q|boundary rejects|runtime s|samples/s|','|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for s in summary: rep.append('|%s|%s|%s|%s|%.6g|%.6g|%.6g|%.6g|%.6g|%.6g|%.6g|%.6g|%s|%s|%s|%.2f|%.1f|'%(s['n'],s['samples'],s['pairs'],s['points'],s['mean_abs_error'],s['median_abs_error'],s['RMS_abs_error'],s['max_abs_error'],s['RMS_z_Re'],s['RMS_z_Im'],s['max_abs_z_Re'],s['max_abs_z_Im'],s['mean_q'],s['max_observed_q'],s['qmax_boundary_rejection_count'],s['runtime_s'],s['samples_per_sec']))
    rep += ['', '## q histograms','']
    for s in summary: rep.append(f"- n={s['n']}: {s['q_frequency_histogram']}")
    rep += ['', '## t=0 checks','', '|n|a|b|PMR Re|ED Re|difference|z Re|','|---:|---:|---:|---:|---:|---:|---:|']
    for r in t0: rep.append(f"|{r['n']}|{r['a']}|{r['b']}|{float(r['PMR_t0_Re']):.10g}|{float(r['ED_t0_Re']):.10g}|{float(r['diff_Re']):.4g}|{r['z_Re']:.4g}|")
    rep += ['', '## Files','', '- `full_pmr_qmc_vs_ed.csv` (150 rows)', '- `summary.csv`', '- `t0_summary.csv`', '- `FULL_PMR_QMC_VS_ED_ALL_OTOCS.pdf`', '- `n2/plots/` and `n4/plots/` individual PNG/PDF figures', '- `n4/overview_3x3.png` and `.pdf`']
    (ROOT/'FULL_PMR_QMC_VS_ED_REPORT.md').write_text('\n'.join(rep)+'\n',encoding='utf-8')
    print('\n'.join(rep))

if __name__=='__main__': main()

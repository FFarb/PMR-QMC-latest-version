import csv, math, re, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

root = Path(sys.argv[1])
times = np.arange(15, dtype=float) * 0.15

def rows(path):
    with path.open(newline='') as f: return list(csv.DictReader(f))

def run_meta(path):
    raw = path.read_bytes()
    text = raw.decode('utf-16', errors='replace') if b'\x00' in raw[:200] else raw.decode(errors='replace')
    m = re.search(r'N=(\d+) pairs=(\d+) samples=(\d+) mean_q=([0-9.eE+-]+) max_q=(\d+) average_sign=([0-9.eE+-]+) seconds=([0-9.eE+-]+)', text)
    if not m: return {}
    return dict(N=int(m.group(1)), pairs=int(m.group(2)), samples=int(m.group(3)), mean_q=float(m.group(4)), max_q=int(m.group(5)), average_sign=float(m.group(6)), runtime=float(m.group(7)))

all_rows=[]; summaries=[]; t0=[]
with PdfPages(root/'PMR_TERM_OTOC_FINAL_ALL_CURVES.pdf') as pdf:
    for n in (2,4,6):
        mc=rows(root/f'mc_n{n}.csv'); ed={(int(r['a']),int(r['b']),float(r['t'])):r for r in rows(root/f'ed_n{n}.csv')}
        meta=run_meta(root/f'run_n{n}.out'); errors=[]; zvals=[]
        plot_dir=root/f'plots_n{n}'; plot_dir.mkdir(exist_ok=True)
        for a in range(int(meta.get('pairs',1)**0.5) if meta else 0): pass
        pairs=sorted({(int(r['a']),int(r['b'])) for r in mc})
        for a,b in pairs:
            data=[]
            for r in mc:
                if int(r['a'])!=a or int(r['b'])!=b: continue
                key=(a,b,float(r['t'])); e=ed[key]
                mr,mi=float(r['MC_Re']),float(r['MC_Im']); er,ei=float(e['ED_Re']),float(e['ED_Im'])
                sr,si=float(r['stderr_Re']),float(r['stderr_Im']); dr,di=mr-er,mi-ei; ae=math.hypot(dr,di)
                zr=dr/sr if abs(sr)>1e-15 else None; zi=di/si if abs(si)>1e-15 else None
                if zr is not None: zvals.append(zr)
                if zi is not None: zvals.append(zi)
                errors.append((ae,a,b,float(r['t']),dr,di))
                all_rows.append([n,a,b,float(r['t']),mr,mi,sr,si,er,ei,dr,di,ae,'undefined' if zr is None else zr,'undefined' if zi is None else zi])
                if abs(float(r['t']))<1e-12: t0.append([n,a,b,mr,mi,er,ei,ae,zr,zi])
                data.append((float(r['t']),mr,mi,sr,si,er,ei,dr,di))
            data.sort(); x=np.array(data,float)
            fig,ax=plt.subplots(3,1,figsize=(8.5,9),sharex=True)
            ax[0].errorbar(x[:,0],x[:,1],yerr=x[:,3],fmt='o',label='PMRQMC Re',capsize=2); ax[0].plot(x[:,0],x[:,5],'-',label='ED Re'); ax[0].set_ylabel('Re F'); ax[0].legend()
            ax[1].errorbar(x[:,0],x[:,2],yerr=x[:,4],fmt='s',label='PMRQMC Im',capsize=2); ax[1].plot(x[:,0],x[:,6],'-',label='ED Im'); ax[1].set_ylabel('Im F'); ax[1].legend()
            ax[2].plot(x[:,0],x[:,7],label='Re residual'); ax[2].plot(x[:,0],x[:,8],label='Im residual'); ax[2].fill_between(x[:,0],-x[:,3],x[:,3],alpha=.15,label='±1σ Re'); ax[2].fill_between(x[:,0],-2*x[:,3],2*x[:,3],alpha=.08,label='±2σ Re'); ax[2].set_xlabel('t'); ax[2].set_ylabel('MC−ED'); ax[2].legend(fontsize=8)
            fig.suptitle(f'n={n}, A=D_{a}P_{a}, B=D_{b}P_{b}'); fig.tight_layout()
            fig.savefig(plot_dir/f'n{n}_a{a}_b{b}.png',dpi=150); pdf.savefig(fig); plt.close(fig)
        finite=np.asarray(zvals,float); worst=max(errors,key=lambda x:x[0])
        summaries.append(dict(N=n,pairs=len(pairs),points=len(mc),samples=meta.get('samples',''),mean_abs_error=float(np.mean([x[0] for x in errors])),max_abs_error=worst[0],RMS_z=float(np.sqrt(np.mean(finite*finite))) if finite.size else 'undefined',max_abs_z=float(np.max(np.abs(finite))) if finite.size else 'undefined',frac_z_lt1=float(np.mean(np.abs(finite)<1)) if finite.size else 'undefined',frac_z_lt2=float(np.mean(np.abs(finite)<2)) if finite.size else 'undefined',frac_z_lt3=float(np.mean(np.abs(finite)<3)) if finite.size else 'undefined',worst_a=worst[1],worst_b=worst[2],worst_t=worst[3],mean_q=meta.get('mean_q',''),max_q=meta.get('max_q',''),average_sign=meta.get('average_sign',''),runtime=meta.get('runtime','')))

fields=['N','a','b','t','MC_Re','MC_Im','stderr_Re','stderr_Im','ED_Re','ED_Im','diff_Re','diff_Im','abs_error','z_Re','z_Im']
with (root/'mc_ed_full_curve.csv').open('w',newline='') as f:
    w=csv.writer(f); w.writerow(fields); w.writerows(all_rows)
with (root/'t0_summary.csv').open('w',newline='') as f:
    w=csv.writer(f); w.writerow(['N','a','b','MC_Re','MC_Im','ED_Re','ED_Im','abs_error','z_Re','z_Im']); w.writerows(t0)
with (root/'summary.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=summaries[0].keys()); w.writeheader(); w.writerows(summaries)
with (root/'FINAL_VALIDATION_REPORT.md').open('w',encoding='utf-8') as f:
    f.write('# Native PMR-term OTOC final validation\n\n')
    f.write('| N | pairs | points | mean abs | max abs | RMS z | max |z| | |z|<1 | |z|<2 | |z|<3 | worst (a,b,t) | mean q | max q | sign | runtime s |\n|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|\n')
    for s in summaries: f.write(f"| {s['N']} | {s['pairs']} | {s['points']} | {s['mean_abs_error']:.8g} | {s['max_abs_error']:.8g} | {s['RMS_z']:.8g} | {s['max_abs_z']:.8g} | {s['frac_z_lt1']:.6g} | {s['frac_z_lt2']:.6g} | {s['frac_z_lt3']:.6g} | ({s['worst_a']},{s['worst_b']},{s['worst_t']}) | {s['mean_q']} | {s['max_q']} | {s['average_sign']} | {s['runtime']} |\n")
    f.write('\nAll rows are generated from the current rooted native-term implementation; ED is loaded only after PMRQMC files are complete.\n')
print('wrote', root/'mc_ed_full_curve.csv')
print('wrote', root/'summary.csv')

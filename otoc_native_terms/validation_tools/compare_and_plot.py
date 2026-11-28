import csv, sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

def read(path):
    with open(path,newline='') as f: return list(csv.DictReader(f))

def main():
    if len(sys.argv)!=5: raise SystemExit('usage: compare_and_plot.py mc.csv ed.csv output_dir combined.pdf')
    mc,ed=read(sys.argv[1]),read(sys.argv[2]); out=Path(sys.argv[3]); out.mkdir(parents=True,exist_ok=True)
    pdf=PdfPages(sys.argv[4]); by={}
    for r in mc:
        key=(int(r['N']),int(r['a']),int(r['b']),float(r['t'])); by.setdefault(key,{})['mc']=r
    for r in ed:
        key=(int(r['N']),int(r['a']),int(r['b']),float(r['t'])); by.setdefault(key,{})['ed']=r
    summary=[]
    for (n,a,b,t),x in sorted(by.items()):
        if 'ed' not in x: continue
        mr=float(x['mc']['MC_Re']); mi=float(x['mc']['MC_Im']); er=float(x['ed']['ED_Re']); ei=float(x['ed']['ED_Im'])
        summary.append((n,a,b,t,mr,mi,er,ei,np.hypot(mr-er,mi-ei)))
    arr=np.asarray(summary,float)
    with open(out/'comparison.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['N','a','b','beta','samples','seed','t','MC_Re','MC_Im','stderr_Re','stderr_Im','ED_Re','ED_Im','diff_Re','diff_Im','abs_error'])
        for n,a,b,t,mr,mi,er,ei,ae in arr:
            rr=next(v['mc'] for (nn,aa,bb,tt),v in by.items() if nn==int(n) and aa==int(a) and bb==int(b) and tt==t)
            w.writerow([int(n),int(a),int(b),rr['beta'],rr['samples'],rr['seed'],t,mr,mi,rr['stderr_Re'],rr['stderr_Im'],er,ei,mr-er,mi-ei,ae])
    for n in sorted(set(arr[:,0].astype(int))):
        pairs=sorted(set((int(x[1]),int(x[2])) for x in arr if int(x[0])==n))
        for a,b in pairs:
            z=arr[(arr[:,0]==n)&(arr[:,1]==a)&(arr[:,2]==b)]
            fig,ax=plt.subplots(2,1,figsize=(8,6),sharex=True)
            ax[0].errorbar(z[:,3],z[:,4],yerr=0,fmt='o',label='PMRQMC Re'); ax[0].plot(z[:,3],z[:,6],label='ED Re')
            ax[0].errorbar(z[:,3],z[:,5],yerr=0,fmt='s',label='PMRQMC Im'); ax[0].plot(z[:,3],z[:,7],label='ED Im')
            ax[0].set_title(f'N={n} term pair a={a}, b={b}'); ax[0].legend()
            ax[1].plot(z[:,3],z[:,4]-z[:,6],label='Re residual'); ax[1].plot(z[:,3],z[:,5]-z[:,7],label='Im residual'); ax[1].legend(); ax[1].set_xlabel('t')
            fig.tight_layout(); fig.savefig(out/f'N{n}_a{a}_b{b}.png',dpi=140); pdf.savefig(fig); plt.close(fig)
    pdf.close()

if __name__=='__main__': main()

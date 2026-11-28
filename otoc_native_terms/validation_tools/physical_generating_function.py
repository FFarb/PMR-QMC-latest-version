"""Independent n=4 physical generating-function checks for native-term OTOC.

This is diagnostic code only.  It constructs small dense matrices directly and
does not call PMR OTOC evaluators, PMR cuts, or production measurement code.
"""
from __future__ import annotations
import csv, itertools, math, pathlib
import numpy as np
from scipy.linalg import expm

ROOT = pathlib.Path(__file__).resolve().parents[1]
BASE = ROOT.parent / "benchmark_run" / "core_vs_literal_eq40_diag" / "fixed_q_validation"
OUT = BASE / "physical_generating_function"
OUT.mkdir(parents=True, exist_ok=True)

N = 4; DIM = 1 << N; BETA = 1.0
TIMES = [0.0, 0.30, 1.50, 2.10]
LAMBDAS = [0.0, 0.05, 0.10, 0.20, 0.30, -0.05, -0.10, -0.20]
P_MASKS = [0b0011, 0b0110, 0b1100]
D_MASKS = [[0,0b0011], [0,0b0110], [0,0b1100]]
D_COEFF = [[-0.25,0.25],[-0.25,0.25],[-0.25,0.25]]
D0_MASKS = [0b0011,0b0110,0b1100,1,2,4,8]
D0_COEFF = [-0.225,-0.225,-0.225,-0.05,-0.05,-0.05,-0.05]

def bit_value(mask, coeff, state):
    parity = ((mask & ((~state) & (DIM-1))).bit_count()) & 1
    return -(2*parity-1) * coeff

def d0_value(state):
    return sum(bit_value(m,c,state) for m,c in zip(D0_MASKS,D0_COEFF))

def native_term(g):
    M = np.zeros((DIM,DIM), dtype=np.complex128)
    for s in range(DIM):
        dest = s ^ P_MASKS[g]
        M[dest,s] = bit_value(D_MASKS[g][0],D_COEFF[g][0],dest) + bit_value(D_MASKS[g][1],D_COEFF[g][1],dest)
    return M

D0 = np.diag([d0_value(s) for s in range(DIM)]).astype(np.complex128)
TERMS = [native_term(g) for g in range(3)]
V = sum(TERMS, np.zeros_like(D0))

def direct_nphys(a,b,t,lam, cache=None):
    H = D0 + lam*V
    if cache is None:
        e1 = expm((-1j*t)*H); e2 = expm((1j*t)*H); e3 = e1; e4 = expm((-BETA+1j*t)*H)
    else:
        e1,e2,e3,e4 = cache
    A=TERMS[a]; B=TERMS[b]
    return np.trace(e4 @ A.conj().T @ e3 @ B.conj().T @ e2 @ A @ e1 @ B)

def block_coeffs(t, maxm=6):
    """Return coefficient blocks for each of the four contour exponentials."""
    taus = [-1j*t, 1j*t, -1j*t, -BETA+1j*t]
    out=[]
    for tau in taus:
        T = np.zeros(((maxm+1)*DIM,(maxm+1)*DIM), dtype=np.complex128)
        for k in range(maxm+1): T[k*DIM:(k+1)*DIM,k*DIM:(k+1)*DIM] = D0
        for k in range(maxm): T[k*DIM:(k+1)*DIM,(k+1)*DIM:(k+2)*DIM] = V
        E = expm(tau*T)
        out.append([E[0:DIM,k*DIM:(k+1)*DIM].copy() for k in range(maxm+1)])
    return out

def coeff_tensor(a,b,t,maxm=6):
    e1,e2,e3,e4 = block_coeffs(t,maxm)
    A=TERMS[a]; B=TERMS[b]
    c=np.zeros(maxm+1,dtype=np.complex128)
    for m in range(maxm+1):
        for k1 in range(m+1):
          for k2 in range(m-k1+1):
            for k3 in range(m-k1-k2+1):
              k4=m-k1-k2-k3
              c[m] += np.trace(e4[k4] @ A.conj().T @ e3[k3] @ B.conj().T @ e2[k2] @ A @ e1[k1] @ B)
    return c

def segment_coeffs(a,b,t,total=4):
    e1,e2,e3,e4=block_coeffs(t,total)
    A=TERMS[a]; B=TERMS[b]
    out={}
    for m1 in range(total+1):
      for m2 in range(total-m1+1):
       for m3 in range(total-m1-m2+1):
        m4=total-m1-m2-m3
        out[(m1,m2,m3,m4)] = np.trace(e4[m4] @ A.conj().T @ e3[m3] @ B.conj().T @ e2[m2] @ A @ e1[m1] @ B)
    return out

def cauchy_coeffs(a,b,t,r,npts=128,maxm=6):
    vals=np.empty(npts,dtype=np.complex128)
    for k in range(npts):
        z=r*np.exp(2j*np.pi*k/npts)
        H=D0+z*V
        cache=(expm(-1j*t*H),expm(1j*t*H),expm(-1j*t*H),expm((-BETA+1j*t)*H))
        vals[k]=direct_nphys(a,b,t,z,cache)
    return np.array([np.sum(vals*np.exp(-2j*np.pi*m*np.arange(npts)/npts))/(npts*r**m) for m in range(maxm+1)])

def load_pmr():
    p=BASE.parent / "n4_core_sum.csv.q.csv"
    rows={}
    with p.open(newline='') as f:
      for r in csv.DictReader(f):
        if int(r['q']) not in (4,6,8,10): continue
        key=(int(r['a']),int(r['b']),float(r['t']),int(r['q']))
        rows[key]=complex(float(r['N_q_Re']),float(r['N_q_Im']))
    return rows

def load_segment():
    p=BASE/'q8_segment_pmr.csv'; rows={}
    with p.open(newline='') as f:
      for r in csv.DictReader(f):
        key=(int(r['a']),int(r['b']),int(r['m1']),int(r['m2']),int(r['m3']),int(r['m4']))
        rows[key]=complex(float(r['N_PMR_Re']),float(r['N_PMR_Im']))
    return rows

def write_csv(path, fields, rows):
    with path.open('w',newline='') as f:
      w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)

def main():
    pmr=load_pmr(); seg=load_segment(); coeff_rows=[]; finite_rows=[]; seg_rows=[]
    max_block=max_c15=max_c25=0.0; max_q8=0.0; q8_case=None
    for a in range(3):
      for b in range(3):
       for t in TIMES:
        c=coeff_tensor(a,b,t,6); c15=cauchy_coeffs(a,b,t,.15); c25=cauchy_coeffs(a,b,t,.25)
        for m in range(7):
          q=m+4; p=pmr.get((a,b,t,q),0j) if q in (4,6,8,10) else 0j
          rb=abs(c[m]-p); r15=abs(c15[m]-p); r25=abs(c25[m]-p)
          max_block=max(max_block,rb); max_c15=max(max_c15,r15); max_c25=max(max_c25,r25)
          coeff_rows.append(dict(q=q,m=m,a=a,b=b,t=t,PMR_Re=p.real,PMR_Im=p.imag,block_Re=c[m].real,block_Im=c[m].imag,Cauchy_r015_Re=c15[m].real,Cauchy_r015_Im=c15[m].imag,Cauchy_r025_Re=c25[m].real,Cauchy_r025_Im=c25[m].imag,block_abs_diff=rb,cauchy015_abs_diff=r15,cauchy025_abs_diff=r25))
          if q==8 and a==0 and b==0 and abs(t-2.1)<1e-12: q8_case=(p,c[m])
        for lam in LAMBDAS:
          n=direct_nphys(a,b,t,lam)
          poly=sum((pmr.get((a,b,t,m+4),0j) if m+4 in (4,6,8,10) else 0j)*(lam**m) for m in range(7))
          finite_rows.append(dict(a=a,b=b,t=t,lambda_value=lam,Nphys_Re=n.real,Nphys_Im=n.imag,NPMR_Q10_Re=poly.real,NPMR_Q10_Im=poly.imag,abs_diff=abs(n-poly)))
        s=segment_coeffs(a,b,t,4)
        if abs(t-2.1)<1e-12:
          for key,v in s.items():
            p=seg.get((a,b,*key),0j); d=abs(v-p); seg_rows.append(dict(a=a,b=b,m1=key[0],m2=key[1],m3=key[2],m4=key[3],PMR_Re=p.real,PMR_Im=p.imag,dense_Re=v.real,dense_Im=v.imag,abs_diff=d))
    write_csv(OUT/'physical_lambda_coefficients.csv',list(coeff_rows[0]),coeff_rows)
    write_csv(OUT/'finite_lambda_reconstruction.csv',list(finite_rows[0]),finite_rows)
    write_csv(OUT/'q8_segment_coefficients.csv',list(seg_rows[0]),seg_rows)
    growth=BASE/'q8_growth_raw.csv'; growth_rows=[]
    with growth.open(newline='') as f:
      for r in csv.DictReader(f):
        af=float(r['abs_Fhat']); ag=float(r['abs_G']); ass=float(r['abs_S'])
        growth_rows.append(dict(r,log_abs_Fhat=(math.log(af) if af>0 else float('-inf')),neg_log_abs_G=(-math.log(ag) if ag>0 else float('inf')),log_abs_S=(math.log(ass) if ass>0 else float('-inf'))))
    write_csv(OUT/'q8_growth_mechanism.csv',list(growth_rows[0]),growth_rows)
    valid=[r for r in growth_rows if math.isfinite(float(r['log_abs_Fhat'])) and math.isfinite(float(r['neg_log_abs_G'])) and math.isfinite(float(r['log_abs_S']))]
    x=np.array([float(r['neg_log_abs_G']) for r in valid]); y=np.array([float(r['log_abs_Fhat']) for r in valid]); z=np.array([float(r['log_abs_S']) for r in valid])
    corr_g=float(np.corrcoef(x,y)[0,1]); corr_s=float(np.corrcoef(z,y)[0,1])
    top=sorted(growth_rows,key=lambda r:float(r['abs_Fhat']),reverse=True)[:10]
    segmax=max(float(r['abs_diff']) for r in seg_rows); finmax=max(float(r['abs_diff']) for r in finite_rows)
    finite_by_lam={lam:max(float(r['abs_diff']) for r in finite_rows if abs(float(r['lambda_value'])-lam)<1e-15) for lam in LAMBDAS}
    odd_max=max(abs(coeff_tensor(a,b,t,6)[m]) for a in range(3) for b in range(3) for t in TIMES for m in (1,3,5))
    status='PHYSICAL_FIXED_ORDER_AND_SEGMENT_MAPPING_VALIDATED' if max_block<2e-10 and segmax<2e-10 else ('PHYSICAL_Q_MAPPING_BUG' if max_block>=2e-10 else 'CONTOUR_SEGMENT_COMBINATORIAL_BUG')
    mechanism='SMALL_G_DENOMINATOR' if corr_g>corr_s and corr_g>0.8 else ('LARGE_NUMERATOR_KERNEL' if corr_s>corr_g and corr_s>0.8 else 'MIXED')
    finite_text='; '.join(f'{lam:g}: {finite_by_lam[lam]:.6g}' for lam in LAMBDAS)
    report=f'''# Physical generating-function diagnostic\n\n## Scope\nIndependent dense n=4 calculation; no PMR estimator, cuts, ED, sampler, or production code was used for the dense reference. Production files were not modified.\n\n## Results\n- coefficient block-exponential vs PMR q=m+4: max absolute difference `{max_block:.17g}`.\n- Cauchy coefficient check, radius 0.15: max PMR difference `{max_c15:.17g}`.\n- Cauchy coefficient check, radius 0.25: max PMR difference `{max_c25:.17g}`.\n- q=8 segment-resolved max absolute difference over all 9 pairs and 35 compositions: `{segmax:.17g}`.\n- finite-lambda rows: `{len(finite_rows)}`; maximum direct-vs-Q10 polynomial difference: `{finmax:.17g}`.\n- finite-lambda max error by lambda: `{finite_text}`.\n- maximum magnitude of odd coefficients (q=5,7,9) over all pairs/times: `{odd_max:.17g}`.\n\nThe fixed physical operators were `A=D_a P_a` and `B=D_b P_b`; only the Hamiltonian in the dense reference was scaled, `H(lambda)=D0+lambda V`. The q=8, `(a,b,t)=(0,0,2.10)` PMR coefficient was `{q8_case[0].real:.17g} {q8_case[0].imag:+.17g}i`, while the independent block coefficient was `{q8_case[1].real:.17g} {q8_case[1].imag:+.17g}i`.\n\n## q=8 growth mechanism\nAll deterministic q=8 closed configurations were exported (`{len(growth_rows)}` rows). Pearson correlation of `log|Fhat|` with `-log|G|` is `{corr_g:.6f}`; with `log|S|` it is `{corr_s:.6f}`. The requested classification from these diagnostics is **{mechanism}**. The ten largest entries are listed below by `|Fhat|`.\n\n|root|word|abs_G|abs_S|abs_Fhat|\n|---:|---|---:|---:|---:|\n'''
    for r in top: report += f"|{r['root']}|{r['word']}|{r['abs_G']}|{r['abs_S']}|{r['abs_Fhat']}|\n"
    report += f'''\n## Decision\n`{status}`\n\nThe growth audit is diagnostic only: it does not alter the sampler, PMR core, or production Eq.44 estimator.\n'''
    (OUT/'PHYSICAL_GENERATING_FUNCTION_REPORT.md').write_text(report,encoding='utf-8')
    print(report)

if __name__=='__main__': main()

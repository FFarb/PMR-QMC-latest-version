#!/usr/bin/env python3
"""Independent n=4 fixed-order Hilbert-space reference.

This diagnostic deliberately does not import or call the PMR OTOC evaluator.
It extracts Dyson coefficients from dense block-matrix exponentials.  Native
operator insertions are held fixed; for a PMR word order q, the four marked
native terms account for four V insertions and the contour exponentials carry
m=q-4 additional V insertions.
"""
import csv, itertools, math, os, sys
import numpy as np
from scipy.linalg import expm

if len(sys.argv) != 4:
    raise SystemExit("usage: fixed_q_hilbert_reference.py pmr_q_csv ed_csv output_dir")
pmr_path, ed_path, out = sys.argv[1:]
os.makedirs(out, exist_ok=True)
TIMES = [0.0, 0.30, 1.50, 2.10]
QS = [0, 2, 4, 6, 8]
N = 4; d = 1 << N; beta = 1.0

def bit_value(mask, coeff, state):
    parity = ((mask & ((~state) & ((1 << N)-1))).bit_count()) & 1
    return -(2*parity - 1) * coeff

# Literal n=4 production Hamiltonian definition, reconstructed as dense
# matrices here and not obtained from PMR code.
P_masks = [0b0011, 0b0110, 0b1100]
D0_masks = [0b0011,0b0110,0b1100,0b0001,0b0010,0b0100,0b1000]
D0_coeff = [-.225,-.225,-.225,-.05,-.05,-.05,-.05]
D_masks = [[0,0b0011],[0,0b0110],[0,0b1100]]
D_coeff = [[-.25,.25],[-.25,.25],[-.25,.25]]
D0 = np.diag([sum(bit_value(m,c,s) for m,c in zip(D0_masks,D0_coeff)) for s in range(d)]).astype(complex)
terms=[]
for g in range(3):
    M=np.zeros((d,d),complex)
    for s in range(d):
        dest=s ^ P_masks[g]
        dg=sum(bit_value(m,c,dest) for m,c in zip(D_masks[g],D_coeff[g]))
        M[dest,s]=dg
    terms.append(M)
V=sum(terms)

def coeff_blocks(tau, order):
    T=np.zeros(((order+1)*d,(order+1)*d),complex)
    for i in range(order+1): T[i*d:(i+1)*d,i*d:(i+1)*d]=D0
    for i in range(order): T[i*d:(i+1)*d,(i+1)*d:(i+2)*d]=V
    X=expm(tau*T)
    return [X[:d,k*d:(k+1)*d] for k in range(order+1)]

def z_reference(q):
    blocks=coeff_blocks(-beta,q)
    return np.trace(blocks[q])

def n_reference(a,b,q,t):
    # Four native marked insertions are fixed.  q<4 cannot contribute.
    if q < 4: return 0j
    m=q-4
    taus=[-1j*t,1j*t,-1j*t,-beta+1j*t]
    E=[coeff_blocks(tau,m) for tau in taus]
    total=0j
    for k1,k2,k3,k4 in itertools.product(range(m+1), repeat=4):
        if k1+k2+k3+k4 != m: continue
        total += np.trace(terms[b]@E[0][k1]@terms[a]@E[1][k2]@
                          terms[b].conj().T@E[2][k3]@terms[a].conj().T@E[3][k4])
    return total

def rows(path):
    with open(path,newline='') as f:return list(csv.DictReader(f))
pmr=[r for r in rows(pmr_path) if int(r['qcut'])==10 and int(r['q']) in QS]
ed=rows(ed_path)
pmr_by={(int(r['q']),int(r['a']),int(r['b']),round(float(r['t']),12)):r for r in pmr}
outrows=[]
zref={q:z_reference(q) for q in QS}
for q in QS:
    zpmr=next(float(r['Z_q']) for r in pmr if int(r['q'])==q)
    for a in range(3):
        for b in range(3):
            for t in TIMES:
                r=pmr_by[(q,a,b,round(t,12))]
                nr=float(r['N_q_Re']); ni=float(r['N_q_Im']); zr=float(zref[q].real); zi=float(zref[q].imag)
                nref=n_reference(a,b,q,t); dn=complex(nr-nref.real,ni-nref.imag); dz=complex(float(r['Z_q'])-zr,0-zi)
                outrows.append({'q':q,'a':a,'b':b,'t':t,'Z_q_PMR_Re':float(r['Z_q']),'Z_q_reference_Re':zr,'Z_abs_difference':abs(dz),'Z_relative_difference':abs(dz)/max(abs(zref[q]),1e-300),'N_q_PMR_Re':nr,'N_q_PMR_Im':ni,'N_q_reference_Re':float(nref.real),'N_q_reference_Im':float(nref.imag),'N_abs_difference':abs(dn),'N_relative_difference':abs(dn)/max(abs(nref),1e-300)})
with open(os.path.join(out,'fixed_q_reference_vs_pmr.csv'),'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(outrows[0]));w.writeheader();w.writerows(outrows)

# q=8 sector audit for the requested main point.  Configuration-level extrema
# come from the already-captured q=8 diagnostic snapshots, not from sampler
# analysis or any new MC run.
snap_path=os.path.join(os.path.dirname(out),'dominating_n4','all_q8_snapshots.csv')
snap=[]
if os.path.exists(snap_path):
    snap=rows(snap_path)
ext_path=os.path.join(out,'q8_extrema.csv')
ext=rows(ext_path)[0] if os.path.exists(ext_path) else {}
q8rows=[r for r in outrows if r['q']==8 and r['a']==0 and r['b']==0 and abs(r['t']-2.1)<1e-12]
q8pmr=q8rows[0]; z8=float(q8pmr['Z_q_PMR_Re']); n8=complex(float(q8pmr['N_q_PMR_Re']),float(q8pmr['N_q_PMR_Im']))
with open(os.path.join(out,'q8_sector_audit.csv'),'w',newline='') as f:
    fields=['q','a','b','t','Z_8_PMR','Z_8_reference','N_8_PMR_Re','N_8_PMR_Im','N_8_reference_Re','N_8_reference_Im','mu_8_Re','mu_8_Im','min_abs_Fhat_q8_all_closed','max_abs_Fhat_q8_all_closed','closed_q8_count','min_abs_Fhat_q8_samples','max_abs_Fhat_q8_samples','q8_sample_count','weighted_second_moment','abs_weighted_second_moment']
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerow({'q':8,'a':0,'b':0,'t':2.1,'Z_8_PMR':z8,'Z_8_reference':float(zref[8].real),'N_8_PMR_Re':n8.real,'N_8_PMR_Im':n8.imag,'N_8_reference_Re':float(n_reference(0,0,8,2.1).real),'N_8_reference_Im':float(n_reference(0,0,8,2.1).imag),'mu_8_Re':n8.real/z8,'mu_8_Im':n8.imag/z8,'min_abs_Fhat_q8_all_closed':ext.get('min_abs_Fhat','NA'),'max_abs_Fhat_q8_all_closed':ext.get('max_abs_Fhat','NA'),'closed_q8_count':ext.get('closed_count','NA'),'min_abs_Fhat_q8_samples':min([float(r['abs_Fhat']) for r in snap]) if snap else 'NA','max_abs_Fhat_q8_samples':max([float(r['abs_Fhat']) for r in snap]) if snap else 'NA','q8_sample_count':len(snap),'weighted_second_moment':ext.get('weighted_second_moment','NA'),'abs_weighted_second_moment':ext.get('abs_weighted_second_moment','NA')})

max_z=max(r['Z_abs_difference'] for r in outrows); max_n=max(r['N_abs_difference'] for r in outrows)
bad=[r for r in outrows if r['N_abs_difference']>1e-10 or r['Z_abs_difference']>1e-10]
lines=['# Fixed-order independent Hilbert-space validation','','Reference construction: dense n=4 matrices, block-matrix exponentials, and explicit Dyson coefficients. No PMR OTOC evaluator, Eq.40 helper, or PMR divided-difference OTOC code is called. For native terms, PMR order q corresponds to four marked operator insertions plus m=q-4 unmarked Hamiltonian V insertions in the contour exponentials; q=0,2 numerator references are therefore exactly zero.','',f'Checked q sectors: {QS}; 9 ordered native pairs; times {TIMES}.',f'Max |Z_PMR-Z_reference|: {max_z:.17g}.',f'Max |N_PMR-N_reference|: {max_n:.17g}.',f'Rows outside 1e-10: {len(bad)}.','', '## Main point (a,b,t)=(0,0,2.10)','',f"Z8 = {z8:.17g}; N8_PMR = {n8.real:.17g} {n8.imag:+.17g}i; N8_reference = {float(n_reference(0,0,8,2.1).real):.17g} {float(n_reference(0,0,8,2.1).imag):+.17g}i.",f"mu8_PMR = {n8.real/z8:.17g} {n8.imag/z8:+.17g}i.",f"All closed q=8 configurations: count={ext.get('closed_count','NA')}, min |Fhat|={ext.get('min_abs_Fhat','NA')}, max |Fhat|={ext.get('max_abs_Fhat','NA')}.",f"Exact weighted second moments: signed={ext.get('weighted_second_moment','NA')}, absolute-weight={ext.get('abs_weighted_second_moment','NA')}.",'The sampled q=8 extrema are also retained in q8_sector_audit.csv; no new MC was run.','', '## Interpretation','', 'FIXED_ORDER_OTOC_IMPLEMENTATION_VALIDATED' if not bad else 'Q8_OTOC_NORMALIZATION_OR_COMBINATORIAL_BUG']
open(os.path.join(out,'FIXED_Q_VALIDATION_REPORT.md'),'w',encoding='utf-8').write('\n'.join(lines)+'\n')
print('rows',len(outrows),'max_Z',max_z,'max_N',max_n,'bad',len(bad))

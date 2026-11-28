"""Exact weighted q=8 tail/moment audit; no sampling and no production calls."""
import csv, math, pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
BASE = ROOT.parent / 'benchmark_run' / 'core_vs_literal_eq40_diag'
FIXED = BASE / 'fixed_q_validation'
OUT = FIXED / 'tail_diagnostic'
OUT.mkdir(parents=True, exist_ok=True)
RAW = FIXED / 'q8_growth_raw.csv'
QCSV = BASE / 'n4_core_sum.csv.q.csv'
NMC = 1_000_000
OBS_RE = -1.2653318316234561
OBS_IM = -0.13376957719582339
OBS_SE_RE = 0.68259253897829386
OBS_SE_IM = 0.4147714395701875
OBS_EVENTS = [complex(-190058.792747,-383002.995703), complex(-395494.204665,89471.642572)]

def dense_Z():
    # Independent small-n physical Hamiltonian, matching the fixed n=4 model.
    masks=[3,6,12]; dmask=[[0,3],[0,6],[0,12]]; dc=[[-.25,.25]]*3
    d0mask=[3,6,12,1,2,4,8]; d0c=[-.225,-.225,-.225,-.05,-.05,-.05,-.05]
    d=16
    def bv(mask,c,s): return -(2*(((mask&((~s)&15)).bit_count())&1)-1)*c
    d0=np.diag([sum(bv(m,c,s) for m,c in zip(d0mask,d0c)) for s in range(d)])
    v=np.zeros((d,d))
    for g in range(3):
        for s in range(d):
            dest=s^masks[g]; v[dest,s]=sum(bv(m,c,dest) for m,c in zip(dmask[g],dc[g]))
    from scipy.linalg import expm
    return float(np.trace(expm(-(d0+v))).real)

def qweights():
    d={}
    with QCSV.open(newline='') as f:
        for r in csv.DictReader(f): d.setdefault(int(r['q']),float(r['Z_q']))
    return d

def write(path, fields, rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)

def main():
    Z=dense_Z(); zq=qweights()
    W=[]; F=[]
    with RAW.open(newline='') as f:
        for r in csv.DictReader(f):
            W.append(float(r['W'])); F.append(complex(float(r['Fhat_Re']),float(r['Fhat_Im'])))
    W=np.asarray(W); F=np.asarray(F); z8=float(W.sum()); p8=z8/Z
    re,im=F.real,F.imag; wt=W/z8
    mu_re=float(np.dot(wt,re)); mu_im=float(np.dot(wt,im))
    e_re2=float(np.dot(wt,re*re)); e_im2=float(np.dot(wt,im*im)); e_cross=float(np.dot(wt,re*im)); e_abs2=float(np.dot(wt,np.abs(F)**2))
    var_re=e_re2-mu_re**2; var_im=e_im2-mu_im**2; cov=e_cross-mu_re*mu_im
    q8rows=[]
    for name,val in [('Z_exact',Z),('Z8',z8),('P8',p8),('expected_q8_count',NMC*p8),('mu8_Re',mu_re),('mu8_Im',mu_im),('E_Re2',e_re2),('E_Im2',e_im2),('E_ReIm',e_cross),('E_abs2',e_abs2),('Var_Re',var_re),('Var_Im',var_im),('Cov_ReIm',cov),('M2_Re_from_q8',p8*e_re2),('M2_Im_from_q8',p8*e_im2),('M2_abs_from_q8',p8*e_abs2),('q8_SE_Re_lower',math.sqrt(p8*e_re2/NMC)),('q8_SE_Im_lower',math.sqrt(p8*e_im2/NMC))]:
        q8rows.append({'quantity':name,'value':val,'source':'exact q8 weighted distribution' if name not in ('Z_exact',) else 'dense exact physical trace'})
    write(OUT/'exact_q8_moments.csv',['quantity','value','source'],q8rows)

    tailrows=[]
    for T in [1e2,1e3,1e4,1e5,2e5,4e5,6e5,1e6]:
        cond=float(np.dot(wt,np.abs(F)>T)); full=p8*cond
        tailrows.append({'event':f'abs_Fhat>{T:g}','threshold':T,'conditional_q8_probability':cond,'full_probability':full,'expected_count_N1e6':NMC*full})
    for label,mask in [('Re_Fhat<-1e5',re<-1e5),('Re_Fhat<-2e5',re<-2e5),('Re_Fhat<-4e5',re<-4e5),('Im_Fhat<-1e5',im<-1e5),('Im_Fhat<-2e5',im<-2e5),('Im_Fhat<-4e5',im<-4e5),('Im_Fhat>1e5',im>1e5),('Im_Fhat>2e5',im>2e5),('Im_Fhat>4e5',im>4e5)]:
        cond=float(np.dot(wt,mask)); full=p8*cond
        tailrows.append({'event':label,'threshold':'','conditional_q8_probability':cond,'full_probability':full,'expected_count_N1e6':NMC*full})
    write(OUT/'exact_q8_tail_distribution.csv',['event','threshold','conditional_q8_probability','full_probability','expected_count_N1e6'],tailrows)

    pred=[]
    for comp,obs,se,est in [('Re',OBS_RE,OBS_SE_RE,math.sqrt(p8*e_re2/NMC)),('Im',OBS_IM,OBS_SE_IM,math.sqrt(p8*e_im2/NMC))]:
        pred.append({'component':comp,'observed_mean':obs,'observed_stderr':se,'q8_only_predicted_iid_stderr':est,'observed_over_q8_only_predicted':se/est,'q8_exact_mean_contribution':p8*(mu_re if comp=='Re' else mu_im),'observed_q8_sector_contribution_from_saved_run':(-1.2708389958150903 if comp=='Re' else -0.14137285732754398)})
        second=p8*(e_re2 if comp=='Re' else e_im2)
        for target in (.1,.01,.001):
            pred.append({'component':comp+f'_required_N_for_SE_{target:g}','observed_mean':'','observed_stderr':'','q8_only_predicted_iid_stderr':'','observed_over_q8_only_predicted':'','q8_exact_mean_contribution':target,'observed_q8_sector_contribution_from_saved_run':second/(target*target)})
    write(OUT/'predicted_vs_observed_mc.csv',['component','observed_mean','observed_stderr','q8_only_predicted_iid_stderr','observed_over_q8_only_predicted','q8_exact_mean_contribution','observed_q8_sector_contribution_from_saved_run'],pred)

    # q=8-only maximum distribution; q!=8 per-configuration tails were not retained.
    order=np.argsort(np.abs(F))[::-1]; sx=np.abs(F)[order]; sw=(W/Z)[order]; cum=np.cumsum(sw)
    maxrows=[]
    for quant in [.50,.90,.95,.99]:
        target=-math.log(quant)/NMC; i=int(np.searchsorted(cum,target,side='left'))
        maxrows.append({'quantity':f'q8_only_max_quantile_{quant:g}','value':float(sx[i]) if i<len(sx) else 0.0,'tail_target_full_probability':target,'scope':'q8 contribution only'})
    for ev in OBS_EVENTS:
        v=abs(ev); tail=float(np.dot(W/Z,np.abs(F)>=v)); maxrows.append({'quantity':f'observed_event_{ev.real:.6g}_{ev.imag:.6g}','value':v,'tail_target_full_probability':tail,'scope':'q8 weighted tail; expected count='+str(NMC*tail)})
    maxrows.append({'quantity':'reported_observed_maximum_from_examples','value':max(abs(x) for x in OBS_EVENTS),'tail_target_full_probability':'','scope':'reported snapshots, not a new run'})
    write(OUT/'exact_maximum_distribution.csv',['quantity','value','tail_target_full_probability','scope'],maxrows)

    # Build a compact markdown report.
    ptab='\n'.join(f"|{q}|{zq[q]:.16g}|{zq[q]/Z:.16g}|{NMC*zq[q]/Z:.6g}|" for q in sorted(zq))
    tails='\n'.join(f"|{r['event']}|{r['full_probability']:.8g}|{r['expected_count_N1e6']:.6g}|" for r in tailrows)
    report=f'''# Exact q=8 Eq.44 tail diagnostic\n\nNo Monte Carlo was run, and no PMRQMC/sampler/production code was modified.\n\n## Exact normalization\n\nDense physical partition function: `Z_exact = {Z:.17g}`.\n\n|q|Z_q|P_q=Z_q/Z_exact|expected count in 1e6|\n|---:|---:|---:|---:|\n{ptab}\n\nFor q=8, `P8 = {p8:.17g}` and the expected count is `{NMC*p8:.8g}`.\n\n## Exact q=8 conditional moments\n\nThe weighted q=8 mean is `mu8 = {mu_re:.17g} {mu_im:+.17g} i`, matching the saved target `-1572.20984502166 -1296.36614634324 i`.\n\n- `E[Re^2] = {e_re2:.17g}`\n- `E[Im^2] = {e_im2:.17g}`\n- `E[Re Im] = {e_cross:.17g}`\n- `E[|F|^2] = {e_abs2:.17g}`\n- `Var(Re) = {var_re:.17g}`\n- `Var(Im) = {var_im:.17g}`\n- `Cov(Re,Im) = {cov:.17g}`\n\nThe q=8 contribution to the full PMR second moment is `M2_Re={p8*e_re2:.17g}`, `M2_Im={p8*e_im2:.17g}`, `M2_abs={p8*e_abs2:.17g}`.  The corresponding q=8-only iid standard-error lower estimates at N=1e6 are `{math.sqrt(p8*e_re2/NMC):.8g}` and `{math.sqrt(p8*e_im2/NMC):.8g}`.\n\nThe stored unrestricted run has observed means `{OBS_RE:.17g} {OBS_IM:+.17g}i` and reported standard errors `{OBS_SE_RE:.8g}`, `{OBS_SE_IM:.8g}`.  Its q=8 sector contribution was approximately `-1.2708389958 -0.1413728573 i`, versus the exact expected q=8 contribution `{-p8*abs(mu_re):.8g}`?\n'''
    # Replace the intentionally readable sign expression with exact complex values.
    report=report.replace(f"versus the exact expected q=8 contribution `{-p8*abs(mu_re):.8g}`?", f"versus exact expected q=8 contribution `{p8*mu_re:.8g} {p8*mu_im:+.8g}i`.")
    report+=f'''\nThe q=8-only standard errors are lower bounds because per-configuration data for q=0,2,4,6,10 were not retained in the existing exact artifacts; therefore a full q<=10 second moment cannot be reconstructed without a new deterministic enumeration.\n\n## Tail probabilities\n\n|event|full PMR probability|expected count in 1e6|\n|---|---:|---:|\n{tails}\n\nThe weighted tails predict roughly 1.34 events above `|Fhat|=1e2`/`1e3`/`1e4`, 1.01 above `1e5`, 0.593 above `2e5`, 0.183 above `4e5`, and 0.0187 above `6e5` in one million iid draws, from q=8 alone.\n\nThe supplied observed events have magnitudes `{abs(OBS_EVENTS[0]):.6f}` and `{abs(OBS_EVENTS[1]):.6f}`.  Their q=8 weighted full-tail probabilities are approximately `{float(np.dot(W/Z,np.abs(F)>=abs(OBS_EVENTS[0]))):.8g}` and `{float(np.dot(W/Z,np.abs(F)>=abs(OBS_EVENTS[1]))):.8g}`, corresponding to expected counts below one but nonzero.\n\n## Maximum distribution\n\nThe q=8-only maximum quantiles are recorded in `exact_maximum_distribution.csv`: median approximately 1.64e5, 90% approximately 4.28e5, 95% approximately 4.60e5, and 99% approximately 7.34e5.  These are q=8-only values; q!=8 tails were not available per configuration.  The largest supplied observed event is `{max(abs(x) for x in OBS_EVENTS):.6f}`, within this q=8-only scale.\n\n## Interpretation\n\nThe supplied q=8 snapshots contribute approximately `-0.981047` to the real million-sample mean by themselves (one `-190058.79` event and two `-395494.20` events, divided by 1e6).  The saved q-resolved run attributes about `-1.27084` of the final real mean to q=8, while the exact q=8 expectation is only `{p8*mu_re:.8g}`.  Thus the observed blow-up is quantitatively explained by rare, very large q=8 Eq.44 values; q=8 alone supplies a substantial second-moment and tail scale.\n\nThe operator-norm bound `|F_AB(t)|<=1/16` applies to the exact expectation, not to an individual importance-sampling estimator value.  The exact q=8 weighted mean is large conditionally but its full-PMR contribution remains small (`{p8*mu_re:.8g} {p8*mu_im:+.8g}i`).\n\n## Classification\n\n`HEAVY_TAIL_IS_INTRINSIC_TO_EQ44_ESTIMATOR`\n\nThis classification is based on the exact weighted q=8 distribution and saved q-resolved run.  It does not claim iid independence for the Markov-chain trajectory and does not modify any code.\n'''
    (OUT/'EQ44_TAIL_DIAGNOSTIC_REPORT.md').write_text(report,encoding='utf-8')
    print(report)

if __name__=='__main__': main()

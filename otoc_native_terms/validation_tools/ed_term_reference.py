"""Independent ED reference for native PMR terms D_a P_a.

This file is validation-only and is never included by the PMRQMC executable.
"""
import csv, sys
from pathlib import Path
import numpy as np
from scipy.linalg import eigh

TIMES = np.arange(15, dtype=float) * .15

def pauli(n, site, kind):
    I=np.eye(2, dtype=complex)
    X=np.array([[0,1],[1,0]],complex)
    Y=np.array([[0,-1j],[1j,0]],complex)
    Z=np.diag([1,-1]).astype(complex)
    m={'I':I,'X':X,'Y':Y,'Z':Z}[kind]
    out=np.array([[1]],complex)
    for s in range(1,n+1): out=np.kron(out, m if s==site else I)
    return out

def model(n):
    delta=.9; field=.05
    H=np.zeros((2**n,2**n),complex); terms=[]
    for i in range(1,n):
        zz=pauli(n,i,'Z')@pauli(n,i+1,'Z')
        P=pauli(n,i,'X')@pauli(n,i+1,'X')
        D=-.25*np.eye(2**n)+.25*zz
        H += -.25*delta*zz + D@P
        terms.append(D@P)
    for i in range(1,n+1): H += -.05*pauli(n,i,'Z')
    return H,terms

def curves(n,beta=1.0):
    H, terms=model(n); E,V=eigh(H); w=np.exp(-beta*E); Z=w.sum()
    TE=[V.conj().T@x@V for x in terms]
    rows=[]
    for a,A in enumerate(TE):
        for b,B in enumerate(TE):
            for t in TIMES:
                phase=np.exp(1j*t*(E[:,None]-E[None,:]))
                At=phase*A
                Q=At@B@At@B
                f=np.sum(w*np.diag(Q))/Z
                rows.append((n,a,b,beta,t,float(f.real),float(f.imag)))
    return rows

def main():
    if len(sys.argv)!=3: raise SystemExit('usage: ed_term_reference.py N output.csv')
    n=int(sys.argv[1]); out=Path(sys.argv[2]); out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['N','a','b','beta','t','ED_Re','ED_Im'])
        w.writerows(curves(n))

if __name__=='__main__': main()

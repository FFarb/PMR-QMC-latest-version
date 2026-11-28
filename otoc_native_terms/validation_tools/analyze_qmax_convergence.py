import csv, math, re, sys
from collections import defaultdict
from pathlib import Path

root = Path(sys.argv[1])
out = root / "qmax_summary.csv"
exact_files = {
    (4, 6): root.parent / "pmr_term_otoc_n2n4n6_1m" / "exact_n4_q8.csv",
    (4, 8): root.parent / "pmr_term_otoc_n2n4n6_1m" / "exact_n4_q8.csv",
    (4, 10): root.parent / "pmr_term_otoc_n2n4n6_1m" / "exact_n4_q10.csv",
}

def read_csv(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))

def f(row, key): return float(row[key])

def parse_run(path):
    raw = path.read_bytes()
    txt = raw.decode("utf-16", errors="replace") if b"\x00" in raw[:200] else raw.decode(errors="replace")
    m = re.search(r"N=(\d+) pairs=(\d+) samples=(\d+) mean_q=([0-9.eE+-]+) max_q=(\d+) average_sign=([0-9.eE+-]+) seconds=([0-9.eE+-]+)", txt)
    if not m:
        return {}
    return {"N": int(m.group(1)), "pairs": int(m.group(2)), "samples": int(m.group(3)),
            "mean_q": float(m.group(4)), "max_q": int(m.group(5)),
            "average_sign": float(m.group(6)), "runtime_s": float(m.group(7))}

def exact_curve(path, cap):
    if not path.exists(): return None
    rows = read_csv(path)
    agg = defaultdict(lambda: [0.0, 0.0, 0.0])
    for r in rows:
        q = int(r["q"])
        if q > cap: continue
        key = (int(r["a"]), int(r["b"]), float(r["t"]))
        agg[key][0] += f(r, "Z_q")
        agg[key][1] += f(r, "N_Re")
        agg[key][2] += f(r, "N_Im")
    return {k: (v[1]/v[0], v[2]/v[0]) for k,v in agg.items() if abs(v[0]) > 0.0}

def ed_map(path):
    return {(int(r["a"]), int(r["b"]), float(r["t"])): (f(r,"ED_Re"), f(r,"ED_Im")) for r in read_csv(path)}

summary = []
targets = []
for model in (4, 6):
    ed = ed_map(root / f"ed_n{model}.csv")
    for cap in (6, 8, 10, 12):
        mcrows = read_csv(root / f"mc_n{model}_q{cap}.csv")
        run = parse_run(root / f"run_n{model}_q{cap}.out")
        ed_err = []
        stderrs = []
        for r in mcrows:
            key = (int(r["a"]), int(r["b"]), float(r["t"]))
            er, ei = ed[key]
            dr, di = f(r,"MC_Re")-er, f(r,"MC_Im")-ei
            ed_err.append(math.hypot(dr,di))
            stderrs.append(math.hypot(f(r,"stderr_Re"),f(r,"stderr_Im")))
        ex = exact_curve(exact_files.get((model,cap), Path("__missing__")), cap)
        trunc_err = []
        if ex is not None:
            # Exact enumeration is available only on its five-time diagnostic grid.
            for r in mcrows:
                key = (int(r["a"]), int(r["b"]), float(r["t"]))
                if key in ex:
                    xr, xi = ex[key]
                    trunc_err.append(math.hypot(f(r,"MC_Re")-xr, f(r,"MC_Im")-xi))
        row = {"model":model,"qmax":cap,"cases":len(mcrows),
               "truncated_exact_cases":len(trunc_err),
               "mean_mc_truncated":sum(trunc_err)/len(trunc_err) if trunc_err else "NA",
               "max_mc_truncated":max(trunc_err) if trunc_err else "NA",
               "mean_mc_ed":sum(ed_err)/len(ed_err),"max_mc_ed":max(ed_err),
               "mean_complex_stderr":sum(stderrs)/len(stderrs),"max_complex_stderr":max(stderrs),
               **run}
        summary.append(row)
        for a,b,t in ((0,0,2.10),(1,1,1.50)) if model==4 else ((0,0,2.10),(1,1,1.50),(2,2,2.10),(3,3,2.10),(4,4,2.10)):
            key=(a,b,float(t)); mr=next(r for r in mcrows if int(r['a'])==a and int(r['b'])==b and abs(float(r['t'])-t)<1e-9)
            er,ei=ed[key]
            tr=ex.get(key) if ex else None
            targets.append({"model":model,"qmax":cap,"a":a,"b":b,"t":t,
                            "MC_Re":f(mr,'MC_Re'),"MC_Im":f(mr,'MC_Im'),
                            "MC_ED_abs":math.hypot(f(mr,'MC_Re')-er,f(mr,'MC_Im')-ei),
                            "truncated_Re":tr[0] if tr else "NA","truncated_Im":tr[1] if tr else "NA",
                            "MC_truncated_abs":math.hypot(f(mr,'MC_Re')-tr[0],f(mr,'MC_Im')-tr[1]) if tr else "NA",
                            "ED_Re":er,"ED_Im":ei,"stderr_abs":math.hypot(f(mr,'stderr_Re'),f(mr,'stderr_Im'))})

def write_rows(path, rows):
    fields=[]
    for r in rows:
        for k in r:
            if k not in fields: fields.append(k)
    with path.open("w", newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)

write_rows(out, summary)
write_rows(root / "qmax_target_points.csv", targets)
with (root / "qmax_convergence_report.md").open("w", encoding="utf-8") as f:
    f.write("# PMR-term OTOC qmax convergence (diagnostic)\n\n")
    f.write("The sampler was rebuilt in a temporary source copy for each qmax; production source/core and Eq.44/45 were not changed. MC rows use the complete 15-time grid. Truncated exact sums are reported only where independently enumerated.\n\n")
    f.write("| N | qmax | cases | exact rows | MC-truncated mean/max | MC-ED mean/max | mean/max complex stderr | mean q | max observed q | runtime (s) |\n|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n")
    for r in summary:
        trunc = "NA" if r["mean_mc_truncated"] == "NA" else f"{float(r['mean_mc_truncated']):.6g} / {float(r['max_mc_truncated']):.6g}"
        f.write(f"| {r['N']} | {r['qmax']} | {r['cases']} | {r['truncated_exact_cases']} | {trunc} | {float(r['mean_mc_ed']):.6g} / {float(r['max_mc_ed']):.6g} | {float(r['mean_complex_stderr']):.6g} / {float(r['max_complex_stderr']):.6g} | {float(r['mean_q']):.6g} | {r['max_q']} | {float(r['runtime_s']):.4f} |\n")
    f.write("\n## Requested points\n\n")
    f.write("| N | qmax | (a,b,t) | MC | ED | MC-ED | truncated exact | MC-truncated | stderr |\n|---:|---:|:---:|:---|:---|---:|:---|---:|---:|\n")
    for r in targets:
        mc=f"{float(r['MC_Re']):.9g}{float(r['MC_Im']):+.9g}i"
        ed=f"{float(r['ED_Re']):.9g}{float(r['ED_Im']):+.9g}i"
        tr="NA" if r['truncated_Re']=="NA" else f"{float(r['truncated_Re']):.9g}{float(r['truncated_Im']):+.9g}i"
        ce="NA" if r['MC_truncated_abs']=="NA" else f"{float(r['MC_truncated_abs']):.6g}"
        f.write(f"| {r['model']} | {r['qmax']} | ({r['a']},{r['b']},{r['t']}) | {mc} | {ed} | {float(r['MC_ED_abs']):.6g} | {tr} | {ce} | {float(r['stderr_abs']):.6g} |\n")
    f.write("\nTruncated exact coverage is n=4 at t = 0, 0.30, 0.60, 1.50, 2.10 (45 rows per qmax). n=6 exact enumeration was not completed in this run; the n=6 columns therefore remain NA rather than being inferred.\n")
print(f"wrote {out}")
print(f"wrote {root / 'qmax_target_points.csv'}")

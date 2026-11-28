import csv,sys
m=list(csv.DictReader(open(sys.argv[1])))
e={(int(r['a']),int(r['b']),float(r['t'])):r for r in csv.DictReader(open(sys.argv[2]))}
z=[]
for r in m:
    ee=e[(int(r['a']),int(r['b']),float(r['t']))]
    mc=complex(float(r['MC_Re']),float(r['MC_Im'])); ed=complex(float(ee['ED_Re']),float(ee['ED_Im']))
    z.append((abs(mc-ed),int(r['a']),int(r['b']),float(r['t']),mc,ed,float(r['stderr_Re']),float(r['stderr_Im'])))
for x in sorted(z,reverse=True)[:20]: print(x)

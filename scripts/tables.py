"""Regenerate numeric tables and summaries using archived sufficient statistics."""
import argparse
from statistics import mean
from study import *

def pct(x, digits=2):
    return f"{float(100*x):.{digits}f}"

def simulations(out):
    decisions=[]
    ranges=[]
    anchors, mean_f1, agreement, differences = [], [], [], []
    summary, resource, details, comparisons = [], [], [], []
    for ds in BENCH:
        groups=defaultdict(lambda:defaultdict(dict))
        t=defaultdict(list)
        for r in scored(ds):
            n,i,rep=key(r)
            groups[n,i][r["method"],r["rule"]][rep]=r
            details.append({k:float(v) if isinstance(v,Fraction) else v for k,v in dict(dataset=ds,**r).items()})
        for r in grid(ds)[2]:
            t[r["size"],r["ils"],r["method"]].append(r)
        for m in QMC:
            z=[r for r in details if r["dataset"]==ds and r["method"]==m]
            decisions.append(dict(dataset=ds,method=m,datasets_with_loss=sum(r["L"]>0 for r in z),
                lost=sum(r["L"] for r in z),removed=sum(r["D"] for r in z)))
        for (n,i),g in groups.items():
            guides=list(g["guide","primary"].values())
            ranges.append(dict(dataset=ds,size=n,ils=i,**{f+"_"+op.__name__:op(int(r[f]) for r in guides)
                               for f in ("taxa","loci") for op in (min,max)}))
            labels=dict(dataset=ds,size=n,ils=i)
            def group(m,rule=None):
                return g[m,rule or ("late" if m in EC else "primary")]
            def avg(m,metric="F1",rule=None):
                z=[r[metric] for r in group(m,rule).values() if r[metric] is not None]
                return mean(z) if z else None
            methods=["guide"]+QMC+(EC if int(n)<=100 else [])
            for m in methods:
                rows=list(group(m).values())
                summary.append(dict(**labels,method=m,n=len(rows),mean_F1=float(avg(m)),
                    mean_FNR=float(avg(m,"FNR")),mean_FPR=float(avg(m,"FPR")),
                    defined_FPR=sum(x["FPR"] is not None for x in rows),
                    false_contractions=sum(x["L"]>0 for x in rows),
                    genuine_lost=sum(x["L"] for x in rows),mean_D_over_F=float(avg(m,"D_over_F"))))
                if m=="guide":continue
                timed=t[n,i,m]
                resource.append(dict(**labels,method=m,n=len(timed),
                    mean_seconds=mean(float(r["seconds"]) for r in timed),
                    mean_peak_MB=mean(float(r["peak_rss_MiB"]) for r in timed)*2**20/1e6))
            for a,b in [("tob_default","dse_b1"),("dse_b1","tob_3f1a"),("dse_b1","t1_b1")]:
                gap=[(r["F1"]-group(b)[k]["F1"])*100 for k,r in group(a).items()]
                comparisons.append(dict(**labels,a=a,b=b,a_higher=sum(v>0 for v in gap),equal=gap.count(0),
                                    b_higher=sum(v<0 for v in gap),mean_delta_pp=float(mean(gap))))
                if ds=="level2" and n=="50" and i=="0.25" and a=="tob_default":
                    import numpy as np
                    x=np.random.default_rng(42).choice(list(map(float,gap)),(10000,50)).mean(axis=1)
                    lo,hi=np.percentile(x,[2.5,97.5])
                    write(out/"paired-bootstrap.csv",[dict(**comparisons[-1],lower=lo,upper=hi)])
            scores={m:pct(avg(m)) if m in methods else "" for m in ["guide"]+QMC}
            scores["gap_pp"]=pct(avg("dse_b1")-avg("t1_b1"))
            scores.update({m:pct(avg(m)) if m in methods else "" for m in EC})
            mean_f1.append(dict(**labels,**scores))
            if ds=="camus":
                a,b=avg("dse_a","D_over_F"),avg("dse_b1","D_over_F")
                z=[r["D"]-group("dse_a")[k]["D"] for k,r in group("dse_b1").items()]
                anchors.append(dict(size=n,fixed_pct=pct(a),adaptive_pct=pct(b),gain_pp=pct(b-a),
                               more=sum(v>0 for v in z),same=z.count(0),fewer=sum(v<0 for v in z)))
            if int(n)>100:continue
            same={}
            for m in EC:
                same[m]=0
                for rep,e in group(m,"early").items():
                    l=group(m)[rep]
                    # Early and late are nested contractions in the same sequence.
                    if e["S"]==l["S"]:
                        same[m]+=1
                        continue
                    em,lm=avg(m,rule="early"),avg(m)
                    differences.append(dict(**labels,replicate=rep,method=m,delta_D=int(e["S"])-int(l["S"]),
                        early_pct=pct(e["F1"]),late_pct=pct(l["F1"]),mean_early_pct=pct(em),
                        mean_late_pct=pct(lm),delta_pp=pct(lm-em,3)))
            agreement.append(dict(**labels,**same,total=sum(same.values())))
    outputs = {
        "main-decisions": decisions,
        "input-ranges": ranges,
        "anchor-selection": anchors,
        "mean-f1": mean_f1,
        "ectoblob-early-late-agreement": agreement,
        "ectoblob-early-late-differences": differences,
        "resource-means": resource,
        "simulation-summary": summary,
        "paired-comparisons": comparisons,
        "per-tree": details,
    }
    for name, rows in outputs.items():
        write(out / (name + ".csv"), rows)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=Path("derived/tables"))
    out=p.parse_args().out
    simulations(out)
    print("Wrote study tables and summaries to",out)

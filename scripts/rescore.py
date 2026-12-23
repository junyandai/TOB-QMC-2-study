"""Score the release or a set of reconstructed trees against external reference trees."""
from study import *
import argparse

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",choices=BENCH)
    p.add_argument("--inputs",type=Path,required=True,help="external reference root")
    p.add_argument("--trees",type=Path,help="rerun root, default is released data")
    p.add_argument("--out",type=Path,required=True,help="new directory for cases.csv and accuracy.csv")
    a=p.parse_args()
    ds=a.dataset
    cases,groups,_=grid(ds)
    scores=[];metadata=[];mismatches=0
    for k,rows in groups.items():
        selected=[r for r in rows if r["method"]!="guide" and
                  (a.trees is None or (a.trees/treepath(ds,r)).is_file())]
        if not selected:
            if a.trees is None:raise ValueError("No estimates")
            continue
        _,ref=external(ds,cases[k],a.inputs)
        taxa,truth,_=parse(ref.read_text(),ref)
        require(len(taxa)==int(cases[k]["taxa"]),str(ref))
        metadata.append(dict(cases[k],R=len(truth)))
        mismatches+=int(len(truth)!=int(cases[k]["R"]))
        guide=next(x for x in rows if x["method"]=="guide")
        for r in [guide]+selected:
            f=treepath(ds,r)
            text=tree_text(f) if r==guide or a.trees is None else (a.trees/f).read_text()
            labs,s,_=parse(text,f)
            if r==guide:allowed=s
            require(labs==taxa and s<=allowed,str(f))
            C=len(s&truth)
            scores.append(dict(r,S=len(s),C=C))
            mismatches+=int((int(r["S"]),int(r["C"]))!=(len(s),C))
    require(scores,"No matching reconstructions")
    a.out.mkdir(parents=True,exist_ok=False)
    write(a.out/"cases.csv",metadata)
    write(a.out/"accuracy.csv",scores)
    print("Scored",len(scores),"trees across",len(metadata),"cases")
    if mismatches:raise SystemExit(f"{mismatches} reference or score differences. See {a.out}")

if __name__=="__main__":main()

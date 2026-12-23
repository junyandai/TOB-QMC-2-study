"""Print or run a selected set of tree reconstructions in new working directories."""
import argparse
import csv
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

from study import BENCH, DATA, EC, QMC, directory, external, grid, parse, require, tree_text, treepath

SCRIPTS=Path(__file__).resolve().parent

def command(a,m,genes,guide,rounds=SCRIPTS/"rounds.tsv"):
    if m in EC:
        correction = "Bon" if "_bon" in m else "BBC"
        return [a.rscript,"--vanilla",str(SCRIPTS/"ectoblob.R"),str(genes),str(guide),correction,
                "1" if m.endswith("_no_star") else "0.95",a.dataset] + (["--measure"] if a.measure else [])
    cmd=[a.binary,"--blob","--guide-tree",str(guide),"-i",str(genes),"-o","result.nwk",
         "--polyseed","42","--cutseed","42"]
    if m in ("tob_default","tob_3f1a"):
        cmd+="--tob-fwer 0.01 --beta 0.95 --tob-cache-mb 1024 --tob-report-prefix report".split()
        if a.measure:cmd+=["--tob-counting","optimized"]
        if m=="tob_3f1a":cmd+=["--3f1a"]
    else:
        cmd+=("""--anchor-likelihood --anchor-component anchor --anchor-seed 42
           --anchor-likelihood-cache-mb 1024 --anchor-discovery-fraction 0.5
           --anchor-bins 4 --anchor-bin-min-resolved 0 --anchor-repeat-directions single
           --anchor-repeats 2 --anchor-repeat-merge arithmetic --anchor-inner-score loo
           --anchor-quartet-evidence arithmetic --min-observed-loci 2 --min-coverage-fraction 0
           --anchor-fwer 0.01 --anchor-panel-weights equal --anchor-cover-order portable
           --anchor-report-prefix report""").split()
        cmd+=["--anchor-test","t1" if m=="t1_b1" else "dse",
              "--anchor-selection","taxon-order" if m=="dse_a" else "trained",
              "--anchor-ranking","phylogenetic" if m=="dse_a" else "quartet",
              "--anchor-round-assignments",str(rounds)]
    return cmd

def tasks(a):
    ds=a.dataset
    cases,groups,_=grid(ds)
    for k,rows in groups.items():
        if any(v and v!=w for v,w in zip((a.size,a.ils,a.replicate),k)):continue
        genes,_=external(ds,cases[k],a.inputs)
        dest=directory(ds,cases[k])
        work=defaultdict(dict)
        for r in rows:
            if r["method"]!="guide":work[r["method"]][r["rule"]]=treepath(ds,r).name
        for m,outputs in work.items():
            yield k,m,genes,dest,outputs,int(cases[k]["loci"])

def check_loci(path, loci):
    with path.open("rb") as f:
        require(sum(line.count(b";") for line in f) == loci, "Locus count mismatch for " + str(path))


def benchmark(a, method, genes, work, loci):
    """Stage and warm the inputs before timing one fresh method process."""
    guide = work / "guide.nwk"
    local_genes = work / ("genes" + genes.suffix)
    rounds = work / "rounds.tsv"
    shutil.copyfile(genes, local_genes)
    check_loci(local_genes, loci)
    shutil.copyfile(SCRIPTS / "rounds.tsv", rounds)
    cmd = command(a, method, local_genes, guide, rounds)
    print(shlex.join(cmd), flush=True)
    env = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                 "RCPP_PARALLEL_NUM_THREADS"):
        env[name] = "1"
    env.update(OMP_DYNAMIC="FALSE", MKL_DYNAMIC="FALSE", LC_ALL="C")
    if method in EC:
        env.pop("R_HOME", None)
    for path in (local_genes, guide, rounds):
        with path.open("rb") as f:
            while f.read(1024 * 1024):
                pass

    with (work / "stdout.log").open("wb") as out, (work / "stderr.log").open("wb") as err:
        start = time.perf_counter()
        proc = subprocess.Popen(cmd, cwd=work, stdout=out, stderr=err, env=env)
        try:
            _, status, usage = os.wait4(proc.pid, 0)
            seconds = time.perf_counter() - start
            proc.returncode = os.waitstatus_to_exitcode(status)
        except BaseException:
            proc.kill()
            proc.wait()
            raise
    if proc.returncode:
        for name in ("stdout.log", "stderr.log"):
            with (work / name).open("rb") as log:
                shutil.copyfileobj(log, sys.stderr.buffer)
        raise subprocess.CalledProcessError(proc.returncode, cmd)
    peak_mib = usage.ru_maxrss / (1024 if sys.platform == "linux" else 2**20)
    require(seconds > 0 and peak_mib > 0, "Missing process measurements")
    return seconds, peak_mib


def record(path, case, method, seconds, peak_mib):
    """Append one validated process, including both selections for ECToBlob."""
    import fcntl
    header = ["size", "ils", "replicate", "method", "seconds", "peak_rss_MiB"]
    identity = [*case, method]
    with path.open("a+", newline="", encoding="utf-8") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        f.seek(0)
        rows = csv.reader(f)
        first = next(rows, None)
        require(first is None or first == header, "Unexpected CSV header in " + str(path))
        require(all(row[:4] != identity for row in rows), "Measurement already exists in " + str(path))
        f.seek(0, os.SEEK_END)
        writer = csv.writer(f, lineterminator="\n")
        if first is None:
            writer.writerow(header)
        writer.writerow([*identity, seconds, peak_mib])
        f.flush()
    print(f"# {seconds:.6f} s, peak RSS {peak_mib:.3f} MiB -> {path}", flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",choices=BENCH)
    p.add_argument("--inputs",required=True,type=Path)
    p.add_argument("--method",choices=QMC+EC+["dse_a"])
    p.add_argument("--size")
    p.add_argument("--replicate")
    p.add_argument("--ils",choices=["0.25","0.5","1.0","2.0"])
    p.add_argument("--timed-only",action="store_true",help="select only the 3 benchmark inputs per condition")
    p.add_argument("--measure", action="store_true",
                   help="with --run, record wall time and peak RSS for each selected process")
    p.add_argument("--binary",default="tree-qmc")
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--out",default=Path("rerun"),type=Path)
    p.add_argument("--run",action="store_true",help="execute the commands, otherwise print a plan")
    a=p.parse_args()
    a.inputs=a.inputs.resolve()
    a.out=a.out.resolve()
    require(DATA.resolve()!=a.out and DATA.resolve() not in a.out.parents,"Choose a separate output directory")
    for tool in ("binary","rscript"):
        if "/" in getattr(a,tool):setattr(a,tool,str(Path(getattr(a,tool)).resolve()))
    resources = a.out / BENCH[a.dataset] / "resources.csv"
    if a.measure and a.run:
        if sys.platform not in ("linux", "darwin") or not hasattr(os, "wait4"):
            p.error("--measure requires Linux or macOS with os.wait4")
        if sys.platform == "linux":
            os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
        require(DATA.resolve() not in resources.resolve().parents, "Choose a separate output directory")
        print("# Measurements:", resources, flush=True)
    timed=set()
    if a.timed_only:
        timed={(directory(a.dataset,r),r["method"]) for r in grid(a.dataset)[2]}
    count=0
    different=[]
    for case,m,genes,base,outputs,loci in tasks(a):
        if a.method and a.method!=m:continue
        if timed and (base,m) not in timed:continue
        count+=1
        guide=base/"guide.nwk"
        dest=base
        print("#",dest,m,flush=True)
        if not a.run:
            archive=DATA/guide.parts[0]/"trees.tar.gz"
            member=Path(*guide.parts[1:]).as_posix()
            print(shlex.join(["tar","-xOzf",str(archive),member])+" > guide.nwk",flush=True)
            print(shlex.join(command(a,m,genes,"guide.nwk")),flush=True)
            continue
        guide_text=tree_text(guide)
        if not a.measure:
            check_loci(genes, loci)
        tips,allowed,_=parse(guide_text,guide)
        folder=a.out/dest
        folder.mkdir(parents=True,exist_ok=True)
        require(all(not (folder/name).exists() for name in outputs.values()),"Output already exists in "+str(folder))
        scratch = folder
        if a.measure:
            scratch = Path(os.environ.get("SLURM_TMPDIR") or tempfile.gettempdir())
            scratch.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=scratch) as wd:
            work = Path(wd).resolve()
            (work/"guide.nwk").write_text(guide_text,encoding="utf-8")
            if a.measure:
                seconds, peak_mib = benchmark(a, m, genes, work, loci)
            else:
                cmd=command(a,m,genes,"guide.nwk")
                print(shlex.join(cmd),flush=True)
                subprocess.run(cmd,cwd=wd,check=True)
            matches = True
            for rule,name in outputs.items():
                raw=Path(wd)/("result.nwk" if rule=="primary" else rule+".nwk")
                t,s,clean=parse(raw.read_text(),raw)
                require(t==tips and s<=allowed,"Invalid contraction")
                target=folder/name
                with target.open("x") as f:f.write(clean)
                ref=dest/name
                if parse(tree_text(ref),ref)[:2]!=(t,s):
                    matches = False
                    different.append(str(ref))
            if a.measure and matches:
                record(resources, case, m, seconds, peak_mib)
    if not count:p.error("No tasks match these filters")
    if a.measure and not a.run:
        print("# --run will measure each selected process and write", resources)
    print("#",count,"processes", "executed" if a.run else "planned only")
    if different:raise SystemExit("Topology differences:\n"+"\n".join(different))

if __name__=="__main__":
    main()

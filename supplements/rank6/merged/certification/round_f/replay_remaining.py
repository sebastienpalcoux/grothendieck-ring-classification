"""Replay the historical per-ring proofs not settled by the two uniform tests.

Run verify_census.py first. Provide the path to the classification repository
after restoring its data. The eleven source-bound m9_completion certificates
use evidence/correctness_20261025/replay_immutable_m9.py in that repository.
"""
import argparse
import gzip
import hashlib
import json
import os
import shutil
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def load_gzip(path):
    with gzip.open(path,"rt") as stream:
        return json.load(stream)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--audit",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=2)
    args=p.parse_args()
    require(not args.output.exists(),"Choose a fresh output filename")
    require(os.getenv("SYMPY_GROUND_TYPES")=="python","Set SYMPY_GROUND_TYPES=python")
    root=Path(__file__).resolve().parents[2]
    repo=args.repository.resolve()
    src=repo/"supplements/rank6"
    rows=load_gzip(root/"census/census_through9.json.gz")
    ledger=load_gzip(root/"certification/inherited/decisions_through9_20261029.json.gz")
    require(rows==json.loads((src/"data/census.json").read_bytes()),"different census")
    require(ledger==json.loads((src/"data/decisions.json").read_bytes()),"different ledger")
    rings={x["id"]:x for x in rows}; decisions={x["id"]:x for x in ledger}
    audit=args.audit.read_bytes()
    require(hashlib.sha256(audit).hexdigest()=="b612e2993f342059dc968db59f84a1d1b768ec1e7e19d6a4a01473983848127c","different independent census report")
    entries=json.loads(audit)["other_excluded_ids"]
    residual=set(entries)
    require(len(residual)==len(entries)==1222 and args.jobs>0,"residual inventory or job count")
    require(all(decisions[k]["status"]=="excluded" for k in residual),"ledger mismatch")
    immutable={k for k in residual if decisions[k]["certificate"]["kind"].startswith("m9_completion_")}
    require(len(immutable)==11,"immutable certificate inventory")
    jobs=sorted(residual-immutable)
    with tempfile.TemporaryDirectory(prefix="rank-six-workers-") as private:
        dest=Path(private)/"supplements/rank6";dest.mkdir(parents=True)
        for sub in ("software","data","research","certificates","verification","systems"):
            shutil.copytree(src/sub,dest/sub,ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copy2(src/"verify.py",dest/"verify.py")
        sys.path.insert(0,str(dest))
        from verify import worker
        with ProcessPoolExecutor(max_workers=args.jobs) as pool, args.output.open("x") as stream:
            future={pool.submit(worker,(rings[k],decisions[k]["certificate"])):k for k in jobs}
            for f in as_completed(future):
                k=future[f];result=f.result()
                result["certificate_sha256"]=hashlib.sha256(json.dumps(decisions[k]["certificate"],
                    sort_keys=True,separators=(",",":")).encode()).hexdigest()
                require(result["id"]==k,"worker identity")
                stream.write(json.dumps(result,separators=(",",":"))+"\n");stream.flush()
    results=[json.loads(x) for x in args.output.read_text().splitlines()]
    require({x["id"] for x in results}==set(jobs) and len(results)==len(jobs),"worker coverage")
    failures=[r["id"] for r in results if not r["passed"]]
    print(json.dumps({"passed":len(jobs)-len(failures),"failed_ids":failures,"immutable_ids":sorted(immutable)}))
    require(not failures,"Incomplete worker replay")


if __name__=="__main__":
    main()

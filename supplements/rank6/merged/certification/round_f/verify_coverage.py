"""Bind the two independent eligibility tests and all remaining proof records to the historical ledger."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip
import json


def require(condition,message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def cert_hash(cert):
    return digest(json.dumps(cert,sort_keys=True,separators=(",",":")).encode())


def main():
    here=Path(__file__).resolve().parent
    ledger_path=here.parents[1]/"certification/inherited/decisions_through9_20261029.json.gz"
    with gzip.open(ledger_path,"rt") as stream:
        ledger={r["id"]:r for r in json.load(stream)}
    excluded={i for i,r in ledger.items() if r["status"]=="excluded"}
    audit_bytes=(here/"census_fresh.json").read_bytes()
    require(digest(audit_bytes)=="b612e2993f342059dc968db59f84a1d1b768ec1e7e19d6a4a01473983848127c","fresh census report")
    audit=json.loads(audit_bytes)
    ordinary=[json.loads(x) for x in (here/"remaining.jsonl").read_text().splitlines()]
    m9=json.loads((here/"immutable-m9/receipt.json").read_bytes())
    require(m9["status"]=="PASS" and m9["source_context_commit"]=="8014c749c17ddd2ad3d1b99a4359d49a8be921c5","immutable source")
    for k,n in [('completion_receipt_sha256','completion.json'),('log_sha256','replay.log')]:
        require(m9[k]==digest((here/'immutable-m9'/n).read_bytes()),"immutable "+n)
    completion=json.loads((here/"immutable-m9/completion.json").read_bytes())
    require(completion["passed"] and completion["complete"] and completion["count"]==11,"immutable completion")
    mi=set(m9["ids"]); ids={r["id"] for r in ordinary}
    replayed=completion["results"]
    require(len(replayed)==len(mi)==len(m9["ids"])==11 and {r["id"] for r in replayed}==mi,
            "immutable individual records")
    for row in replayed:
        cert=ledger[row["id"]]["certificate"]
        require(row["passed"] and not row["optimizer_used"] and not row["optimized_python"] and
                row["certificate_sha256"]==cert_hash(cert) and row["tensor_sha256"]==cert["tensor_sha256"],
                "immutable individual proof: "+row["id"])
    residual=set(audit["other_excluded_ids"])
    require(len(mi)==11 and len(ids)==len(ordinary)==1211 and not mi & ids and
            mi|ids==residual and residual<=excluded,"case partition")
    for case in ordinary:
        cert=ledger[case["id"]]["certificate"]
        require(case["passed"] and case["kind"]==cert["kind"] and
                case["certificate_sha256"]==cert_hash(cert),
                "historical proof: "+case["id"])
    require(all(ledger[i]["certificate"]["kind"].startswith("m9_completion_") for i in mi),"immutable kinds")
    require(len(excluded)==25362 and len(excluded-residual)==audit["excluded_by_the_two_tests"]==24140,
            "census allocation")
    print(json.dumps({"status":"PASS","census_based_rings":audit["based_rings"],
                      "independent_two_test_exclusions":len(excluded-residual),
                      "historical_certificates_replayed":len(ids),"immutable_certificates_replayed":len(mi),
                      "excluded_cases_accounted_for":len(excluded),
                      "historical_worker_counts":dict(sorted(Counter(c["kind"] for c in ordinary).items())),
                      "fresh_upstream_enumeration":False},indent=2))


if __name__=="__main__":
    main()

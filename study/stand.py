"""Recompute Figures 2–4 from versioned measurement checkpoints. No network required."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
import urllib.request

ROOT = Path(__file__).resolve().parent
SERIES = ("GSE118125", "GSE199533", "GSE57780")
PIN = "e055602f59d3ff76ee051d59d7ebfd9b90028686"
FA = "20160915_SPIKE-IN_SYNTHETIC_POOL_FULL_CORRECTED.fa"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, cols, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w",encoding="utf8",newline="") as f:
        w=csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols.split())
        w.writerows(data)


def check(condition, message):
    if not condition:
        raise ValueError(str(message))


def panel_from_crosswalk(path, dest):
    rows = read(path)
    check(len(rows) == len(set((r["pair"],r["arm"]) for r in rows)) == 144, "Crosswalk shape")
    assignments=[]
    for r in rows:
        name=r["pair"],r["arm"]
        for rule in ("archive","miRBase","MirGeneDB"):
            if r[rule] not in ("NA",""):
                assignments.append((*name,rule,r[rule]))
        n=len(r["archive"])
        tags={t[:l] for t in r["template_ends"].split("|")
              for l in range(max(18,n-3),n+4) if l<=len(t)}
        check(r["archive"] in tags, name)
        assignments.extend((*name,"pool",s) for s in sorted(tags))
    check(len(set(t[3] for t in assignments))==1021, "Target count")
    write(dest/"panel.tsv","pair arm rule sequence",assignments)
    write(dest/"accessions.tsv","pair arm MIMAT",((r["pair"],r["arm"],r["MIMAT"]) for r in rows))


def stage(inputs, tables, out, geo):
    out.mkdir(parents=True,exist_ok=False)
    # Stage only data as data. All subprocess sources come from this software distribution.
    pins=json.loads((inputs/"checksums.json").read_text(encoding="utf8"))
    for rel,digest in pins.items():
        path=(inputs/rel).resolve()
        dst=(out/rel).resolve()
        check(path.is_relative_to(inputs) and dst.is_relative_to(out) and
              path.suffix in (".json",".tsv") and sha(path)==digest,rel)
        dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(path,dst)
    for f in (ROOT/"stand_legacy").rglob("*.py"):
        dst=out/f.relative_to(ROOT/"stand_legacy")
        dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(f,dst)
    (out/"tables").mkdir()
    shutil.copyfile(tables/"S8_standard.tsv",out/"tables/S8_standard.tsv")
    shutil.copytree(ROOT.parent/"armcheck",out/"armcheck",ignore=shutil.ignore_patterns("__pycache__","*.pyc"))
    panel_from_crosswalk(tables/"S26_arm_crosswalk.tsv",out/"armcheck/data")
    truth=read(out/"study/truth_pairs.tsv")
    write(out/"results/standard.tsv","pair arm rule sequence",
          ((t["pair"],a+"p","standard",t["seq"+a]) for t in truth for a in "53"))
    # Project audit counts, never IsoMiRmap or miRDeep2 counts, into the original panel.
    obs=defaultdict(dict)
    for t in read(out/"comparators/iso_public.tsv"):
        d=obs[t["series"],t["sample"]]
        check(t["sequence"] not in d and int(t["audit_count"])>0, t["sample"])
        d[t["sequence"]]=int(t["audit_count"])
    check(len(obs)==52,"Expected 52 public count exports")
    panel={t["sequence"] for t in read(out/"armcheck/data/panel.tsv")}
    for (s,j),d in obs.items():
        check(s in SERIES and j.startswith("GSM") and j[3:].isdigit() and d.keys()<=panel, j)
        if geo:
            values={t["sequence"]:int(t["count"]) for t in read(geo/"projection"/s/(j+".tsv"))
                    if t["sequence"] in panel and int(t["count"])>0}
            check(d==values,"Public GEO source check failed for "+j)
        write(out/"projection"/s/(j+".tsv"),"sequence count",sorted(d.items()))
    return len(pins)


def same(a,b):
    if a == b:
        return True
    try:
        return math.isclose(float(a),float(b),rel_tol=1e-8,abs_tol=1e-9)
    except (ValueError, TypeError):
        return False


def compare(actual, expected):
    values,ref=read(actual),read(expected)
    check(len(values)==len(ref) and (not ref or list(values[0])==list(ref[0])),(actual.name,len(values),len(ref)))
    for i,(x,y) in enumerate(zip(values,ref),2):
        for key in x:
            check(same(x[key],y[key]),(actual.name,i,key,x[key],y[key]))
    return len(values)


def benchmark(out,tables):
    old=out/"comparators/runtime.tsv"
    meta=json.loads((old.parent/"runtime_environment.json").read_text())
    check(sha(old)==meta["timings_sha256"]==sha(tables/"S47_runtime_runs.tsv"),"Timing log hash")
    check(len(read(old))==60, "Historic benchmark dimensions")
    runs=read(tables/"S84_screen_runs.tsv")
    summary=read(tables/"S83_screen_summary.tsv")
    check(len(runs)==36 and len(summary)==6,"Matched benchmark dimensions")
    for s in SERIES:
        sub=[r for r in runs if r["series"]==s]
        check(len({r["calls_sha256"] for r in sub})==1,"Top-1 vs full classification")
        for mode in ("local-top1","all"):
            block=[r for r in sub if r["mode"]==mode]
            row,=[r for r in summary if r["mode"]==mode and r["series"]==s]
            check(len(block)==int(row["repeats"])==6 and sum(int(t["position"]) for t in block)==9,"Unbalanced run order")
            for t in block:
                check(all(row[k]==t[k] for k in ("version","observations","libraries","tests","events","affected")),s)
            for k in ("wall_s","cpu_s","peak_MiB"):
                for label,fn in (("min",min),("median",statistics.median),("max",max)):
                    x=round(fn([float(r[k]) for r in block]),6)
                    check(same(row[k+"_"+label],str(x)),(k,label,x))
    return {k:sum(int(r[k]) for r in summary if r["mode"]=="all") for k in ("observations","affected","tests","events")}


def fetch_reference(out):
    target=out/"combined_control"/FA
    target.parent.mkdir(exist_ok=True)
    url="https://raw.githubusercontent.com/rspengle/CrossU01_exRNA_Manuscript2017/"+PIN+"/data/"+FA
    with urllib.request.urlopen(url,timeout=90) as f:
        payload=f.read()
    check(hashlib.sha256(payload).hexdigest()=="2d1cef495d8dfe345bb45aac82b63ed9b0bc64bff54f321c8b99f45ce583ae7f","Combined reference SHA")
    target.write_bytes(payload)
    url="https://raw.githubusercontent.com/rspengle/CrossU01_exRNA_Manuscript2017/"+PIN+"/data/ratiometric.sequence.annotations.txt"
    with urllib.request.urlopen(url,timeout=90) as f:
        data=f.read()
    check(hashlib.sha1(b"blob %d"%len(data)+bytes(1)+data).hexdigest()=="b2b4d3411e2ba1301253075a9e49f9b1ac98a21f","Ratiometric definitions")
    (out/"study/oligos.tsv").write_bytes(data)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("inputs","tables","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--geo",type=Path,help="Optional independent GEO projection check")
    p.add_argument("--reference",action="store_true",help="Retrieve combined synthetic FASTA, verify all target IDs and rerun orientation checks")
    a=p.parse_args()
    if not __debug__:
        p.error("Run without -O")
    src,tables,out=(z.resolve() for z in (a.inputs,a.tables,a.out))
    n=stage(src,tables,out,a.geo)
    report=dict(verified_input_files=n,python=platform.python_version(),geo_comparison=bool(a.geo),
                rechecked_combined_reference=a.reference,computed_rows={},calls=[])
    def run(*args):
        print("Running",*args,flush=True)
        with (out/"commands.log").open("a",encoding="utf8") as f:
            f.write("\n"+" ".join(args)+"\n")
            f.flush()
            subprocess.run([sys.executable,"-B","-X","utf8",*args],cwd=out,stdout=f,stderr=subprocess.STDOUT,check=True)
        report["calls"].append(args)
    if a.geo:
        # Preserve the measured workload exactly. The original projections also included
        # standards targets that the 72-pair screen ignores.
        meta=json.loads((out/"comparators/screen_environment.json").read_text())
        panel={r["sequence"] for r in read(out/"armcheck/data/panel.tsv")}
        panel.update(r["sequence"] for r in read(out/"results/standard.tsv"))
        report["timed_input_files"]=0
        for s in SERIES:
            meta_s=meta["provenance"][s]
            for j,digest in meta_s["library_sha256"].items():
                check(j.startswith("GSM") and j[3:].isdigit(),j)
                source=a.geo/"external_a"/s/"counts"/(j+".tsv")
                dest=out/"projection"/s/(j+".tsv")
                write(dest,"sequence count",sorted((t["sequence"],t["count"]) for t in read(source)
                      if t["sequence"] in panel and int(t["count"])>0))
                check(sha(dest)==digest,"Archived timing input changed: "+j)
                report["timed_input_files"]+=1
            for folder,name,key in (("external_a","metadata.tsv","donors_sha256"),("projection","manifest.tsv","manifest_sha256")):
                check(sha(a.geo/folder/s/name)==meta_s[key],"Archived metadata changed: "+s)
                shutil.copyfile(a.geo/folder/s/name,out/folder/s/name)
    run("crosslab.py","both")
    run("support.py")
    run("orientation/summarize.py")
    run("orientation/depth_replay.py")
    run("orientation/check_counts.py")
    if a.reference:
        fetch_reference(out)
        run("orientation/verify_real.py")
    run("strand_summary.py")
    run("comparators/matched.py")
    run("comparators/summary_iso.py")
    run("log_summary.py")
    for i in (12,13,14,15,16,17,18,27,28,33,48):
        f,=tables.glob(f"S{i}_*.tsv")
        report["computed_rows"][f.name]=compare(out/"tables"/f.name,f)
    for key,names in (("orientation","pairs summary dyads paired_errors depth_pairs"),
                      ("comparators","mirdeep_matched mirdeep_drivers iso_sequences iso_arm_summary iso_target_summary iso_unreported")):
        for name in names.split():
            f=key+"/"+name+".tsv"
            report["computed_rows"][f]=compare(out/f,src/f)
    report["matched_screen_full"]=benchmark(out,tables)
    report["scope"]="Counts, projected assignments and recorded resource metrics. No new alignments or remeasurement."
    (out/"verification.json").write_text(json.dumps(report,indent=2)+"\n", encoding="utf8")
    print("Verified",len(report["computed_rows"]),"derived tables.",report["matched_screen_full"])


if __name__=="__main__":
    main()

"""Paired, process-level timing of the two library screens on the same 52 count files."""
import argparse, csv, hashlib, json, os, platform, statistics, subprocess, sys, tempfile, time
from pathlib import Path

SCREEN = Path(__file__).resolve().parents[1] / "local_screen.py"
SERIES = ("GSE118125", "GSE199533", "GSE57780")
MODES = ("local-top1", "all")


def measure(command):
    # Windows retains peak working set and CPU time on the process handle.
    if os.name == "nt":
        import ctypes
        from ctypes import wintypes as wt
        class Memory(ctypes.Structure):
            _fields_ = [("cb", wt.DWORD), ("faults", wt.DWORD)] + [
                (k, ctypes.c_size_t) for k in ("peak","current","p1","p2","p3","p4","p5","p6")]
        data = Memory()
        data.cb = ctypes.sizeof(data)
        dll = ctypes.WinDLL("psapi", use_last_error=True)
        dll.GetProcessMemoryInfo.argtypes = [wt.HANDLE, ctypes.POINTER(Memory), wt.DWORD]
        dll.GetProcessMemoryInfo.restype = wt.BOOL
    else:
        import resource
        prev = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    with subprocess.Popen(command, stdout=subprocess.DEVNULL, env=dict(os.environ, PYTHONHASHSEED="0")) as p:
        rc = p.wait()
        wall = time.perf_counter() - start
        if rc:
            raise RuntimeError("Screen exited with status %d" % rc)
        if os.name == "nt":
            stamps = [wt.FILETIME() for _ in range(4)]
            if not ctypes.windll.kernel32.GetProcessTimes(wt.HANDLE(p._handle), *map(ctypes.byref, stamps)):
                raise OSError("GetProcessTimes failed")
            cpu = sum((t.dwHighDateTime << 32) + t.dwLowDateTime for t in stamps[2:]) / 1e7
            if not dll.GetProcessMemoryInfo(p._handle, ctypes.byref(data), data.cb):
                raise OSError("GetProcessMemoryInfo failed")
            peak = data.peak / (2**20)
        else:
            end = resource.getrusage(resource.RUSAGE_CHILDREN)
            cpu = end.ru_utime + end.ru_stime - prev.ru_utime - prev.ru_stime
            # Child has exited. RUSAGE_CHILDREN is cumulative, so no per-process peak is claimed.
            peak = None
    return dict(wall_s=round(wall,6), cpu_s=round(cpu,6), peak_MiB=round(peak,4) if peak else "NA")


def rows(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, data):
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--geo", required=True, type=Path, help="Output of study/geo.py")
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--source",type=Path,default=SCREEN.parent,help="Path to source checkout for the timed version")
    p.add_argument("--rounds", default=6, type=int)
    a = p.parse_args()
    screen = a.source.resolve() / "local_screen.py"
    if a.rounds < 2 or a.rounds % 2:
        p.error("Use a positive even number of rounds, at least 2")
    a.out.mkdir(parents=True, exist_ok=False)
    meta = dict(python=platform.python_version(), os=platform.platform(), processor=platform.processor(),
                hashseed=0, logical_cpus=os.cpu_count(), repeats=a.rounds, screen_sha256=sha(screen),
                timing_sha256=sha(Path(__file__)), provenance={})
    panel = a.geo / "armcheck/data/panel.tsv"
    data = []
    signatures = {}
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(a.rounds):
            for j in range(3):
                series = SERIES[(i+j) % 3]
                manifest = a.geo / "projection" / series / "manifest.tsv"
                donors = a.geo / "external_a" / series / "metadata.tsv"
                for position, mode in enumerate(MODES[::1 if (i + SERIES.index(series))%2 == 0 else -1], 1):
                    out = Path(tmp) / f"{series}_{i}_{mode}"
                    metrics = measure([sys.executable, "-B", "-X", "utf8", str(screen),
                            "--panel", str(panel), "--manifest", str(manifest), "--donors", str(donors),
                            "--rules", "archive", "pool", "--screen", mode, "--out", str(out)])
                    prov = json.loads((out/"run.json").read_text(encoding="utf8"))
                    if prov.pop("screen") != mode or prov != meta["provenance"].setdefault(series,prov):
                        raise RuntimeError("Input or source changed during timing")
                    stats = next(r for r in rows(out/"summary.tsv") if r["support"] == "all_eligible")
                    calls = [(r["pair"],r["library"],r["status"],r["affected"]) for r in rows(out/"eligibility.tsv")]
                    sig = hashlib.sha256(json.dumps(sorted(calls)).encode("ascii")).hexdigest()
                    if signatures.setdefault(series,sig) != sig:
                        raise RuntimeError("Screen calls diverged")
                    data.append(dict(series=series, mode=mode, trial=i+1, position=position, version=prov["tool"],
                                     libraries=len(prov["library_sha256"]), observations=stats["observations"],
                                     affected=stats["affected"], tests=stats["tested"], events=stats["events"],
                                     **metrics, calls_sha256=sig))
    summary = []
    for s in SERIES:
        for mode in MODES:
            batch = [r for r in data if r["series"] == s and r["mode"] == mode]
            z = {k:v for k,v in batch[0].items() if k in ("series","mode","version","libraries","observations","affected","tests","events")}
            z["repeats"] = a.rounds
            for m in ("wall_s","cpu_s","peak_MiB"):
                values = [r[m] for r in batch]
                for label,fn in (("min",min),("median",statistics.median),("max",max)):
                    z[m+"_"+label] = round(fn(values),6) if "NA" not in values else "NA"
            summary.append(z)
    write(a.out/"screen_runs.tsv", data)
    write(a.out/"screen_summary.tsv", summary)
    (a.out/"screen_environment.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf8")
    print("Validated matched inputs and identical calls for",len(data),"processes.")


if __name__ == "__main__":
    main()

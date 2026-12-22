#!/usr/bin/env python3
"""Download first N pairs/sample from ENA under blinded names (Phase 1).

Reads blinding_key.json (only this worker). Direct streaming truncated
mid-transfer on first attempt (validation caught it), so this uses HTTP
range chunks: fetch the compressed prefix (~110% of the estimated bytes
for N pairs) in 32 MiB chunks, each size-verified and retried, then
gzip -dc | head -n 4*N | header-scrub | gzip -1 -n. Headers rewritten
@<ACCESSION>.<spot> -> @<CODE>.<counter> so blinded files carry no
accession. Validates exact line count, sha256. Writes
results/download_log.md (UNBLINDED, chmod 600) and adds sha256/lines
columns to results/blinded_manifest.tsv. Console: codes only.
"""
import csv, gzip, hashlib, json, math, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
N_PAIRS = 6_000_000
LINES = 4 * N_PAIRS
DATA = BASE / "data"
CHUNK = 32 * 1024 * 1024
PRIOR_DISCARDED_BYTES = 1_000_000_000  # approx, truncated streaming attempts

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def count_lines(p):
    out = subprocess.run(f"gzip -dc {p} 2>/dev/null | wc -l", shell=True,
                         capture_output=True, text=True)
    return int(out.stdout.strip() or 0)

def fetch_chunk(url, start, end, dest):
    """One range chunk with retries. Returns (ok, transferred_bytes)."""
    want = end - start + 1
    transferred = 0
    for attempt in range(1, 7):
        r = subprocess.run(
            ["curl", "-sL", "--connect-timeout", "30", "--max-time", "900",
             "--speed-limit", "10240", "--speed-time", "60",
             "-r", f"{start}-{end}", "-o", str(dest),
             "-w", "%{size_download}", url],
            capture_output=True, text=True)
        try:
            transferred += int(r.stdout.strip() or 0)
        except ValueError:
            pass
        if dest.exists() and dest.stat().st_size == want:
            return True, transferred
        time.sleep(min(5 * attempt, 30))
    return False, transferred

def fetch(sample, mate):
    code = sample["code"]
    url = "https://" + sample["fastq_ftp"][mate - 1]
    full_bytes = sample["fastq_bytes"][mate - 1]
    out = DATA / f"{code}_{mate}.fq.gz"
    if out.exists() and out.stat().st_size > 0 and count_lines(out) == LINES:
        return dict(code=code, mate=mate, url=url, status="skip-valid",
                    bytes_transferred=0, seconds=0.0, attempts=0,
                    size=out.stat().st_size, lines=LINES, sha256=sha256(out))
    t0 = time.time()
    transferred = 0
    prefix = DATA / f".{code}_{mate}.prefix.gz"
    est = int(full_bytes * N_PAIRS / sample["pairs_total"] * 1.10)
    target = min(full_bytes, math.ceil(est / CHUNK) * CHUNK)
    have = 0
    if prefix.exists():
        have = prefix.stat().st_size // CHUNK * CHUNK
        with open(prefix, "r+b") as f:
            f.truncate(have)
    while True:
        while have < target:
            end = min(have + CHUNK, target) - 1
            part = DATA / f".{code}_{mate}.chunk"
            ok, tx = fetch_chunk(url, have, end, part)
            transferred += tx
            if not ok:
                return dict(code=code, mate=mate, url=url, status="FAILED-chunk",
                            bytes_transferred=transferred,
                            seconds=time.time() - t0, attempts=0,
                            size=0, lines=0, sha256="")
            with open(prefix, "ab") as pf, open(part, "rb") as cf:
                pf.write(cf.read())
            part.unlink(missing_ok=True)
            have = end + 1
            print(f"{code} mate{mate}: prefix {have/1e6:.0f}/{target/1e6:.0f}MB "
                  f"{time.time()-t0:.0f}s", flush=True)
        tmp = DATA / f".{code}_{mate}.tmp.gz"
        awk = (f"awk -v c={code} 'NR%4==1{{sub(/^@[^ ]+/,\"@\"c\".\"++i)}}"
               f"{{print}}'")
        subprocess.run(["bash", "-c",
                        f"gzip -dc {prefix} 2>/dev/null | head -n {LINES} "
                        f"| {awk} | gzip -1 -n > {tmp}"], capture_output=True)
        lines = count_lines(tmp) if tmp.exists() and tmp.stat().st_size else 0
        print(f"{code} mate{mate}: extracted lines={lines}", flush=True)
        if lines == LINES:
            os.replace(tmp, out)
            prefix.unlink(missing_ok=True)
            return dict(code=code, mate=mate, url=url, status="ok",
                        bytes_transferred=transferred,
                        seconds=time.time() - t0, attempts=1,
                        size=out.stat().st_size, lines=lines,
                        sha256=sha256(out))
        if target >= full_bytes:
            return dict(code=code, mate=mate, url=url, status="FAILED-lines",
                        bytes_transferred=transferred,
                        seconds=time.time() - t0, attempts=1,
                        size=0, lines=lines, sha256="")
        target = min(full_bytes, target + 4 * CHUNK)  # prefix too short; extend
        tmp.unlink(missing_ok=True)

def main():
    key = json.loads((BASE / "blinding_key.json").read_text())
    DATA.mkdir(exist_ok=True)
    jobs = [(s, m) for s in key["samples"] for m in (1, 2)]
    results = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(fetch, s, m) for s, m in jobs]
        for fut in as_completed(futs):
            results.append(fut.result())
    wall = time.time() - t0
    results.sort(key=lambda r: (r["code"], r["mate"]))
    failed = [r for r in results if r["status"].startswith("FAILED")]
    total_tx = sum(r["bytes_transferred"] for r in results)

    checks = {}
    for s in key["samples"]:
        for mate in (1, 2):
            p = DATA / f"{s['code']}_{mate}.fq.gz"
            if not p.exists():
                continue
            lens, hdr_ok = set(), True
            with gzip.open(p, "rt") as f:
                for i in range(10000):
                    h = f.readline(); seq = f.readline()
                    f.readline(); f.readline()
                    if not h.startswith(f"@{s['code']}."):
                        hdr_ok = False
                    lens.add(len(seq.strip()))
            checks[f"{s['code']}_{mate}"] = (hdr_ok, sorted(lens))

    by = {(r["code"], r["mate"]): r for r in results}
    man = BASE / "results" / "blinded_manifest.tsv"
    rows = list(csv.DictReader(open(man), delimiter="\t"))
    with open(man, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["code", "group_code", "file_1", "file_2",
                    "sha256_1", "sha256_2", "lines_1", "lines_2",
                    "pairs", "size_1_bytes", "size_2_bytes"])
        for row in rows:
            c = row["code"]
            w.writerow([c, row["group_code"], row["file_1"], row["file_2"],
                        by[(c, 1)]["sha256"], by[(c, 2)]["sha256"],
                        by[(c, 1)]["lines"], by[(c, 2)]["lines"],
                        N_PAIRS, by[(c, 1)]["size"], by[(c, 2)]["size"]])

    log = BASE / "results" / "download_log.md"
    sby = {s["code"]: s for s in key["samples"]}
    with open(log, "w") as f:
        f.write("# Phase 1 download log — UNBLINDED (code<->accession). "
                "Counting worker must NOT read.\n\n")
        f.write(f"Protocol: first {N_PAIRS:,} pairs/sample from ENA FASTQ.gz "
                f"via HTTP range-chunk compressed prefix (32 MiB chunks, "
                f"size-verified, retried; direct streaming truncated "
                f"mid-transfer and was discarded, ~1.0 GB wasted, estimated "
                f"from discarded partial sizes), headers scrubbed to "
                f"@CODE.counter, gzip -1 -n. Identical all 6 samples. "
                f"Wall time {wall:.0f}s, 3 parallel streams. Transferred "
                f"(range chunks incl. retries): {total_tx:,} bytes "
                f"({total_tx/1e9:.2f} GB); plus ~1.0 GB discarded streaming "
                f"attempts = ~{(total_tx+PRIOR_DISCARDED_BYTES)/1e9:.2f} GB "
                f"total, cap ~25 GB. Full-depth primary FASTQ total would "
                f"be 19.58 GB.\n\n")
        f.write("| code | group | condition | rep | run | pairs_total | "
                "depth_frac | mate | source_url | status | "
                "transferred_B | seconds | lines | size_B | sha256 |\n")
        f.write("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n")
        for r in results:
            s = sby[r["code"]]
            f.write(f"| {r['code']} | {s['group_code']} | {s['condition']} | "
                    f"{s['replicate']} | {s['run_accession']} | "
                    f"{s['pairs_total']:,} | {N_PAIRS/s['pairs_total']:.4f} | "
                    f"{r['mate']} | {r['url']} | {r['status']} | "
                    f"{r['bytes_transferred']:,} | {r['seconds']:.0f} | "
                    f"{r['lines']:,} | {r['size']:,} | {r['sha256']} |\n")
        f.write("\nHeader/length spot-check (first 10,000 records/file): "
                + "; ".join(f"{k}: header_ok={v[0]} seq_lens={v[1]}"
                            for k, v in sorted(checks.items())) + "\n")
    os.chmod(log, 0o600)
    for r in results:
        print(f"{r['code']} mate{r['mate']}: {r['status']} lines={r['lines']} "
              f"size={r['size']} sha256={r['sha256'][:16]}...")
    print(f"wall={wall:.0f}s transferred={total_tx/1e9:.2f}GB failed={len(failed)}")
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Step 01d: Parallel download & DIAMOND range-culling extraction of 6 Sukunaarchaeum-
clade genomes from Logan S3 + ENA (using 6 parallel workers to maximize throughput
and deleting each archive immediately upon extracting the ~200 kb clade contig).
"""
import subprocess
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
CLADE = BASE / "data" / "clade"
TMP = BASE / "data" / "ena_raw"
TMP.mkdir(parents=True, exist_ok=True)
UA = "Mozilla/5.0 (compatible; ResearchBot/1.0)"
DMND_DB = TMP / "AP040136.dmnd"

def extract_one(args):
    label, url, is_zst, min_len = args
    out_fa = CLADE / f"{label}.fna"
    if out_fa.exists() and out_fa.stat().st_size > 15000:
        return f"[cached] {label}: {out_fa.stat().st_size:,} B"

    ext = ".fa.zst" if is_zst else ".fa.gz"
    arch = TMP / f"{label}{ext}"
    long_fa = TMP / f"{label}_long.fna"
    tsv = TMP / f"{label}_hits.tsv"

    t0 = time.time()
    # Download with retries and resume
    ok = False
    for attempt in range(4):
        r = subprocess.run([
            "curl", "-sSL", "--fail", "-C", "-", "--connect-timeout", "15",
            "--max-time", "240", "-A", UA, url, "-o", str(arch)
        ], capture_output=True)
        if r.returncode == 0 and arch.exists() and arch.stat().st_size > 50000:
            ok = True
            break
        time.sleep(2)
    if not ok:
        arch.unlink(missing_ok=True)
        return f"[FAIL DL] {label}"

    sz_mb = arch.stat().st_size / 1e6
    # Filter contigs >= min_len
    dec = ["zstd", "-dc", str(arch)] if is_zst else ["gzip", "-dc", str(arch)]
    p = subprocess.Popen(dec, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    kept = total = 0
    with open(long_fa, "w") as fout:
        hdr = None
        chunks = []
        for line in p.stdout:
            if line.startswith(">"):
                if hdr is not None:
                    total += 1
                    seq = "".join(chunks)
                    if len(seq) >= min_len:
                        fout.write(f"{hdr}\n{seq}\n")
                        kept += 1
                hdr = line.strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if hdr is not None:
            total += 1
            seq = "".join(chunks)
            if len(seq) >= min_len:
                fout.write(f"{hdr}\n{seq}\n")
                kept += 1
    p.wait()
    arch.unlink(missing_ok=True)
    if kept == 0:
        long_fa.unlink(missing_ok=True)
        return f"[EMPTY] {label} ({sz_mb:.1f} MB)"

    # Run DIAMOND blastx with range-culling (3 threads per worker x 6 workers = 18 cores)
    subprocess.run([
        "diamond", "blastx", "-q", str(long_fa), "-d", str(DMND_DB),
        "-o", str(tsv), "--threads", "3", "-e", "1e-6",
        "--max-target-seqs", "0", "--range-culling", "-F", "15",
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "bitscore", "qlen",
        "--quiet"
    ], check=True)

    hits = defaultdict(set)
    bits = defaultdict(float)
    qlen = {}
    pids = defaultdict(list)
    for line in open(tsv):
        q, s, pid, al, bs, ql = line.strip().split("\t")
        hits[q].add(s)
        bits[q] += float(bs)
        qlen[q] = int(ql)
        pids[q].append(float(pid))

    ranked = sorted(hits.keys(), key=lambda c: (len(hits[c]), bits[c]), reverse=True)
    selected = set()
    summary = []
    for c in ranked[:5]:
        np_ = len(hits[c])
        ql_ = qlen[c]
        dens = np_ / (ql_ / 10000.0)
        mp = sum(pids[c]) / len(pids[c])
        summary.append(f"{c}({ql_//1000}kb,{np_}p,{mp:.0f}%,d={dens:.1f})")
        # Sukunaarchaeum-clade contigs have high AP040136 protein density (typically >3-6 prots/10kb, >=15 prots or >=10 on 20-80kb)
        if (np_ >= 15 and dens >= 1.5 and ql_ <= 350000) or (np_ >= 10 and dens >= 2.5 and ql_ <= 250000):
            selected.add(c)

    if selected:
        with open(out_fa, "w") as fout:
            keep = False
            for line in open(long_fa):
                if line.startswith(">"):
                    keep = line[1:].strip().split()[0] in selected
                if keep:
                    fout.write(line)
        msg = f"[SAVED {len(selected)} contigs, {out_fa.stat().st_size//1000} kb] {label} ({sz_mb:.0f} MB in {time.time()-t0:.0f}s) | top: {'; '.join(summary[:3])}"
    else:
        msg = f"[NO MATCH] {label} ({sz_mb:.0f} MB in {time.time()-t0:.0f}s) | top: {'; '.join(summary[:3])}"

    long_fa.unlink(missing_ok=True)
    tsv.unlink(missing_ok=True)
    return msg

def main():
    if not DMND_DB.exists():
        subprocess.run(["diamond", "makedb", "--in", str(CLADE / "AP040136.faa"), "-d", str(DMND_DB), "--quiet"], check=True)

    targets = [
        ("ERZ28654971", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ286/ERZ28654971/TARA_SAMEA4397265_METAG.scaffolds.min500.fasta.gz", False, 15000),
        ("SRR23031602_Logan", "https://logan-pub.s3.amazonaws.com/c/SRR23031602/SRR23031602.contigs.fa.zst", True, 15000),
        ("ERZ1764467", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ176/ERZ1764467/20180511.10-plus.fna.gz", False, 15000),
        ("SRR31514744_Logan", "https://logan-pub.s3.amazonaws.com/c/SRR31514744/SRR31514744.contigs.fa.zst", True, 15000),
        ("ERZ27247672", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ272/ERZ27247672/SAMN06267283-assembled.fa.gz", False, 15000),
        ("ERZ925373", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ925/ERZ925373/256318_metagenome.PRJEB7840.ERR688351.contigs.fasta.gz", False, 15000),
        ("ERZ28011780", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ280/ERZ28011780/SAMN06264995-assembled.fa.gz", False, 15000),
        ("SRR31534962_Logan", "https://logan-pub.s3.amazonaws.com/c/SRR31534962/SRR31534962.contigs.fa.zst", True, 15000),
    ]
    print(f"Launching 6 parallel workers across {len(targets)} metagenome assemblies ...", flush=True)
    with ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(extract_one, targets):
            print(" ", res, flush=True)

if __name__ == "__main__":
    main()

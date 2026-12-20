#!/usr/bin/env python3
"""
Step 01e: Ultra-fast extraction of Sukunaarchaeum-clade genomes:
  1. Extract SRR23031602_5981 + SRR23031602_33199 + SRR23031602_6915 directly from
     already-local ena_raw/SRR23031602_Logan_long.fna (0 seconds!).
  2. Stream ONLY the first 30 MB of each length-sorted ENA metagenome assembly
     (capturing all >=50 kb scaffolds/circles in ~10-20s each!) and screen with
     DIAMOND --sensitive --max-target-seqs 0 --range-culling -F 15.
"""
import subprocess
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
CLADE = BASE / "data" / "clade"
TMP = BASE / "data" / "ena_raw"
DMND_DB = TMP / "AP040136.dmnd"
UA = "Mozilla/5.0 (compatible; ResearchBot/1.0)"

def extract_from_local_srr23031602():
    long_fa = TMP / "SRR23031602_Logan_long.fna"
    out_fa = CLADE / "SRR23031602_clade.fna"
    want = {"SRR23031602_5981", "SRR23031602_33199", "SRR23031602_6915"}
    if long_fa.exists():
        n = 0
        with open(out_fa, "w") as fout:
            keep = False
            for line in open(long_fa):
                if line.startswith(">"):
                    cid = line[1:].strip().split()[0]
                    keep = cid in want
                    if keep: n += 1
                if keep:
                    fout.write(line)
        print(f"  Extracted {n} contigs from local SRR23031602 -> {out_fa.name} ({out_fa.stat().st_size:,} B)", flush=True)

def stream_prefix_ena(args):
    label, url, max_mb, min_len = args
    out_fa = CLADE / f"{label}.fna"
    if out_fa.exists() and out_fa.stat().st_size > 20000:
        return f"[cached] {label}: {out_fa.stat().st_size:,} B"
    long_fa = TMP / f"{label}_top.fna"
    tsv = TMP / f"{label}_top.tsv"
    t0 = time.time()

    # Stream first max_mb MB via HTTP byte-range or early pipe close
    max_bytes = max_mb * 1024 * 1024
    p_curl = subprocess.Popen(
        ["curl", "-sSL", "--connect-timeout", "15", "--max-time", "90",
         "-r", f"0-{max_bytes}", "-A", UA, url],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
    )
    p_gz = subprocess.Popen(["gzip", "-dc"], stdin=p_curl.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    p_curl.stdout.close()

    kept = total = 0
    with open(long_fa, "w") as fout:
        hdr = None
        chunks = []
        for line in p_gz.stdout:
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
    p_gz.wait()
    p_curl.wait()
    if kept == 0:
        long_fa.unlink(missing_ok=True)
        return f"[0 long contigs] {label} ({time.time()-t0:.1f}s, scanned {total})"

    subprocess.run([
        "diamond", "blastx", "-q", str(long_fa), "-d", str(DMND_DB),
        "-o", str(tsv), "--threads", "4", "--sensitive", "-e", "1e-6",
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
        hits[q].add(s); bits[q] += float(bs); qlen[q] = int(ql); pids[q].append(float(pid))

    ranked = sorted(hits.keys(), key=lambda c: (len(hits[c]), bits[c]), reverse=True)
    selected = set()
    top_info = []
    for c in ranked[:5]:
        np_ = len(hits[c])
        ql_ = qlen[c]
        mp = sum(pids[c]) / len(pids[c])
        dens = np_ / (ql_ / 10000.0)
        top_info.append(f"{c}({ql_//1000}kb,{np_}p,{mp:.0f}%,d={dens:.1f})")
        # Accept Sukunaarchaeum-clade contigs: >=6 distinct AP040136 prots & dens >= 0.5 & <= 350 kb
        if np_ >= 6 and dens >= 0.5 and ql_ <= 350000:
            selected.add(c)

    if selected:
        with open(out_fa, "w") as fout:
            keep = False
            for line in open(long_fa):
                if line.startswith(">"):
                    keep = line[1:].strip().split()[0] in selected
                if keep:
                    fout.write(line)
        msg = f"[SAVED {len(selected)}, {out_fa.stat().st_size//1000}kb] {label} ({time.time()-t0:.1f}s) | {'; '.join(top_info[:3])}"
    else:
        msg = f"[NO MATCH] {label} ({time.time()-t0:.1f}s, {kept} long) | {'; '.join(top_info[:3])}"

    long_fa.unlink(missing_ok=True)
    tsv.unlink(missing_ok=True)
    return msg

def main():
    extract_from_local_srr23031602()
    targets = [
        ("ERZ28654971", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ286/ERZ28654971/TARA_SAMEA4397265_METAG.scaffolds.min500.fasta.gz", 8, 25000),
        ("ERZ925373", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ925/ERZ925373/256318_metagenome.PRJEB7840.ERR688351.contigs.fasta.gz", 30, 20000),
        ("ERZ28011780", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ280/ERZ28011780/SAMN06264995-assembled.fa.gz", 30, 20000),
        ("ERZ27247672", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ272/ERZ27247672/SAMN06267283-assembled.fa.gz", 30, 20000),
        ("ERZ1764467", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ176/ERZ1764467/20180511.10-plus.fna.gz", 30, 20000),
        ("ERZ21818090", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ218/ERZ21818090/Sval_Dec_2017_contigs.fasta.gz", 35, 40000),
    ]
    with ThreadPoolExecutor(max_workers=4) as ex:
        for res in ex.map(stream_prefix_ena, targets):
            print(" ", res, flush=True)

if __name__ == "__main__":
    main()

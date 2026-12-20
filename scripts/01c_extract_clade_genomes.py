#!/usr/bin/env python3
"""
Step 01c: Reliably download (resumable curl -C -), filter contigs >=15 kb,
screen with DIAMOND blastx (--max-target-seqs 0 --range-culling -F 15) against
Sukunaarchaeum mirabile AP040136, save ONLY the Sukunaarchaeum-clade contigs,
and immediately remove the temporary archive.
"""
import gzip
import os
import subprocess
import time
from collections import defaultdict
from pathlib import Path

BASE = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
CLADE = BASE / "data" / "clade"
TMP = BASE / "data" / "ena_raw"
TMP.mkdir(parents=True, exist_ok=True)
UA = "Mozilla/5.0 (compatible; ResearchBot/1.0)"

# Remove stray partial 939M zip if present
(CLADE / "GCA_041442895.1.zip").unlink(missing_ok=True)

def process_target(label: str, url: str, is_zst: bool, dmnd_db: Path, min_len: int = 12000):
    out_fa = CLADE / f"{label}.fna"
    if out_fa.exists() and out_fa.stat().st_size > 10000:
        print(f"  [cached] {label}: {out_fa.stat().st_size:,} B", flush=True)
        return True

    ext = ".fa.zst" if is_zst else ".fa.gz"
    arch = TMP / f"{label}{ext}"
    long_fa = TMP / f"{label}_long.fna"
    tsv = TMP / f"{label}_hits.tsv"

    print(f"  Downloading {label} ...", flush=True)
    t0 = time.time()
    r = subprocess.run([
        "curl", "-sSL", "--fail", "-C", "-", "--retry", "5", "--retry-delay", "2",
        "--connect-timeout", "15", "--max-time", "240", "-A", UA, url, "-o", str(arch)
    ], capture_output=True, text=True)
    if r.returncode != 0 or not arch.exists() or arch.stat().st_size < 10000:
        print(f"    Download failed for {label}: rc={r.returncode} {r.stderr[:120]}", flush=True)
        arch.unlink(missing_ok=True)
        return False
    print(f"    Downloaded {label}: {arch.stat().st_size/1e6:.1f} MB in {time.time()-t0:.1f}s", flush=True)

    # Filter contigs >= min_len
    dec = ["zstd", "-dc", str(arch)] if is_zst else ["gzip", "-dc", str(arch)]
    p = subprocess.Popen(dec, stdout=subprocess.PIPE, text=True)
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
    arch.unlink(missing_ok=True)  # free disk immediately!
    print(f"    Filtered {label}: {total:,} -> {kept:,} contigs >= {min_len} bp ({long_fa.stat().st_size/1e6:.1f} MB)", flush=True)
    if kept == 0:
        long_fa.unlink(missing_ok=True)
        return False

    # Run DIAMOND blastx with range-culling so ALL proteins along a 200-kb contig are found!
    subprocess.run([
        "diamond", "blastx", "-q", str(long_fa), "-d", str(dmnd_db),
        "-o", str(tsv), "--threads", "16", "-e", "1e-8",
        "--max-target-seqs", "0", "--range-culling", "-F", "15",
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "bitscore", "qlen",
        "--quiet"
    ], check=True)

    hits_by_contig = defaultdict(set)
    score_by_contig = defaultdict(float)
    qlen_by_contig = {}
    pident_by_contig = defaultdict(list)
    for line in open(tsv):
        q, s, pid, alen, bs, ql = line.strip().split("\t")
        hits_by_contig[q].add(s)
        score_by_contig[q] += float(bs)
        qlen_by_contig[q] = int(ql)
        pident_by_contig[q].append(float(pid))

    ranked = sorted(hits_by_contig.keys(), key=lambda c: (len(hits_by_contig[c]), score_by_contig[c]), reverse=True)
    selected = set()
    for c in ranked[:8]:
        nprot = len(hits_by_contig[c])
        ql = qlen_by_contig[c]
        dens = nprot / (ql / 10000.0)
        mpid = sum(pident_by_contig[c]) / len(pident_by_contig[c])
        print(f"      {c}: len={ql:,} bp, prots={nprot}, mean_pid={mpid:.1f}%, bits={score_by_contig[c]:.0f}, dens={dens:.2f}/10kb", flush=True)
        # Sukunaarchaeum-clade contigs have dense AP040136 hits (~4-8 prots per 10 kb, >15 prots or >=8 on smaller contig)
        if nprot >= 8 and dens >= 1.2 and ql <= 400000:
            selected.add(c)

    if selected:
        with open(out_fa, "w") as fout:
            keep = False
            for line in open(long_fa):
                if line.startswith(">"):
                    cid = line[1:].strip().split()[0]
                    keep = cid in selected
                if keep:
                    fout.write(line)
        print(f"    -> SAVED {len(selected)} contig(s) to {out_fa.name} ({out_fa.stat().st_size:,} B)", flush=True)
    long_fa.unlink(missing_ok=True)
    tsv.unlink(missing_ok=True)
    return bool(selected)

def main():
    dmnd_db = TMP / "AP040136.dmnd"
    subprocess.run(["diamond", "makedb", "--in", str(CLADE / "AP040136.faa"), "-d", str(dmnd_db), "--quiet"], check=True)

    # Check Logan SRR31514691, SRR31514744, SRR31534962, SRR23031602 + 4 ENA assemblies
    targets = [
        ("SRR23031602_Logan", "https://logan-pub.s3.amazonaws.com/c/SRR23031602/SRR23031602.contigs.fa.zst", True, 12000),
        ("SRR31514691_Logan", "https://logan-pub.s3.amazonaws.com/c/SRR31514691/SRR31514691.contigs.fa.zst", True, 12000),
        ("SRR31514744_Logan", "https://logan-pub.s3.amazonaws.com/c/SRR31514744/SRR31514744.contigs.fa.zst", True, 12000),
        ("SRR31534962_Logan", "https://logan-pub.s3.amazonaws.com/c/SRR31534962/SRR31534962.contigs.fa.zst", True, 12000),
        ("ERZ28654971", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ286/ERZ28654971/TARA_SAMEA4397265_METAG.scaffolds.min500.fasta.gz", False, 12000),
        ("ERZ1764467", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ176/ERZ1764467/20180511.10-plus.fna.gz", False, 12000),
        ("ERZ925373", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ925/ERZ925373/256318_metagenome.PRJEB7840.ERR688351.contigs.fasta.gz", False, 12000),
        ("ERZ28011780", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ280/ERZ28011780/SAMN06264995-assembled.fa.gz", False, 12000),
    ]
    for label, url, is_zst, ml in targets:
        try:
            process_target(label, url, is_zst, dmnd_db, min_len=ml)
        except Exception as e:
            print(f"  ERROR {label}: {e}", flush=True)

if __name__ == "__main__":
    main()

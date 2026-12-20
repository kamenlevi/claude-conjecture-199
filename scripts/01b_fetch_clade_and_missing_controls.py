#!/usr/bin/env python3
"""
Step 01b: Instant fetch of NCBI/ENA clade MAGs + missing controls via ENA XML
direct HTTPS FASTA URLs (zero NCBI FTP hangs!), plus streaming filter of the
5 ENA metagenome assemblies and Logan SRR23031602.
"""
import gzip
import re
import subprocess
import time
from collections import defaultdict
from pathlib import Path

BASE = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
DATA = BASE / "data"
CLADE = DATA / "clade"
TMP = DATA / "ena_raw"
TMP.mkdir(parents=True, exist_ok=True)
UA = "Mozilla/5.0 (compatible; ResearchBot/1.0)"

def fetch_via_ena_xml(acc: str, dest_dir: Path) -> bool:
    out_fna = dest_dir / f"{acc}.fna"
    if out_fna.exists() and out_fna.stat().st_size > 500:
        return True
    r = subprocess.run(
        ["curl", "-sSL", "--connect-timeout", "10", "--max-time", "20",
         f"https://www.ebi.ac.uk/ena/browser/api/xml/{acc}"],
        capture_output=True, text=True
    )
    if r.returncode != 0 or not r.stdout:
        return False
    # Look for WGS_SET_FASTA or FASTA URL in XML
    urls = re.findall(r"<URL>(https?://[^<]+\.fasta\.gz|ftp://[^<]+\.fasta\.gz)</URL>", r.stdout)
    if not urls:
        # Fallback: direct chromosome/sequence accession in XML -> ENA fasta API
        accs = re.findall(r"<ACCESSION>([A-Z]{2}\d{6}\.\d+)</ACCESSION>", r.stdout)
        if accs:
            seq_url = f"https://www.ebi.ac.uk/ena/browser/api/fasta/{','.join(accs)}?download=true"
            r2 = subprocess.run(["curl", "-sSL", "--fail", "--connect-timeout", "10", "--max-time", "60", seq_url, "-o", str(out_fna)], capture_output=True)
            return r2.returncode == 0 and out_fna.exists() and out_fna.stat().st_size > 500
        return False
    url = urls[0].replace("ftp://", "https://")
    gz = dest_dir / f"{acc}.fna.gz"
    r2 = subprocess.run(["curl", "-sSL", "--fail", "--connect-timeout", "15", "--max-time", "60", "-A", UA, url, "-o", str(gz)], capture_output=True)
    if r2.returncode == 0 and gz.exists() and gz.stat().st_size > 100:
        out_fna.write_bytes(gzip.decompress(gz.read_bytes()))
        gz.unlink(missing_ok=True)
        return out_fna.stat().st_size > 500
    gz.unlink(missing_ok=True)
    return False

def stream_extract_sukuna_contigs(label: str, url: str, decompressor: list, dmnd_db: Path, min_len: int = 10000):
    out_fa = CLADE / f"{label}.fna"
    if out_fa.exists() and out_fa.stat().st_size > 5000:
        print(f"  [cached] {label}: {out_fa.stat().st_size:,} B", flush=True)
        return True

    long_fa = TMP / f"{label}_long.fna"
    print(f"  Streaming {label} ...", flush=True)
    t0 = time.time()
    p_curl = subprocess.Popen(["curl", "-sSL", "--fail", "--connect-timeout", "15", "--max-time", "300", "-A", UA, url], stdout=subprocess.PIPE)
    p_dec = subprocess.Popen(decompressor, stdin=p_curl.stdout, stdout=subprocess.PIPE, text=True)
    p_curl.stdout.close()

    kept = total = 0
    with open(long_fa, "w") as fout:
        hdr = None
        chunks = []
        for line in p_dec.stdout:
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
    p_dec.wait()
    p_curl.wait()
    print(f"    {label}: {time.time()-t0:.1f}s | {total:,} contigs -> {kept:,} >= {min_len} bp ({long_fa.stat().st_size/1e6:.1f} MB)", flush=True)
    if kept == 0:
        long_fa.unlink(missing_ok=True)
        return False

    tsv = TMP / f"{label}_hits.tsv"
    subprocess.run([
        "diamond", "blastx", "-q", str(long_fa), "-d", str(dmnd_db),
        "-o", str(tsv), "--threads", "14", "-e", "1e-10", "--max-target-seqs", "1",
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "bitscore", "qlen",
        "--quiet"
    ], check=True)

    hits_by_contig = defaultdict(set)
    score_by_contig = defaultdict(float)
    qlen_by_contig = {}
    for line in open(tsv):
        q, s, pid, alen, bs, ql = line.strip().split("\t")
        hits_by_contig[q].add(s)
        score_by_contig[q] += float(bs)
        qlen_by_contig[q] = int(ql)

    ranked = sorted(hits_by_contig.keys(), key=lambda c: (len(hits_by_contig[c]), score_by_contig[c]), reverse=True)
    selected = set()
    for c in ranked[:8]:
        nprot = len(hits_by_contig[c])
        ql = qlen_by_contig[c]
        dens = nprot / (ql / 10000.0)
        print(f"      {c}: len={ql:,} bp, prots={nprot}, bits={score_by_contig[c]:.0f}, dens={dens:.2f}/10kb", flush=True)
        if nprot >= 8 and dens >= 0.8 and ql <= 500000:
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
        print(f"    -> Saved {len(selected)} contig(s) to {out_fa.name} ({out_fa.stat().st_size:,} B)", flush=True)
    long_fa.unlink(missing_ok=True)
    tsv.unlink(missing_ok=True)
    return bool(selected)

def main():
    print("=== 1. Fetching 3 NCBI Clade MAGs + Missing Controls via ENA XML ===", flush=True)
    for a in ["GCA_041442895.1", "GCA_041443065.1", "GCA_041447055.1"]:
        print(f"  clade {a}: {fetch_via_ena_xml(a, CLADE)}", flush=True)
    for a in ["GCA_000023645.1", "GCA_000147015.1"]:
        print(f"  ultra {a}: {fetch_via_ena_xml(a, DATA / 'ultra_reduced')}", flush=True)
    for a in ["GCA_002438785.1", "GCA_002399785.1", "GCA_002404835.1", "GCA_002483745.1"]:
        print(f"  ctrl {a}: {fetch_via_ena_xml(a, DATA / 'controls')}", flush=True)

    print("=== 2. Building DIAMOND DB of AP040136 ===", flush=True)
    dmnd_db = TMP / "AP040136.dmnd"
    subprocess.run(["diamond", "makedb", "--in", str(CLADE / "AP040136.faa"), "-d", str(dmnd_db), "--quiet"], check=True)

    print("=== 3. Stream-filtering ENA & Logan clade assemblies ===", flush=True)
    targets = [
        ("ERZ28654971", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ286/ERZ28654971/TARA_SAMEA4397265_METAG.scaffolds.min500.fasta.gz", ["gzip", "-dc"], 10000),
        ("ERZ1764467", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ176/ERZ1764467/20180511.10-plus.fna.gz", ["gzip", "-dc"], 10000),
        ("SRR23031602_Logan", "https://logan-pub.s3.amazonaws.com/c/SRR23031602/SRR23031602.contigs.fa.zst", ["zstd", "-dc"], 10000),
        ("ERZ925373", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ925/ERZ925373/256318_metagenome.PRJEB7840.ERR688351.contigs.fasta.gz", ["gzip", "-dc"], 10000),
        ("ERZ28011780", "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ280/ERZ28011780/SAMN06264995-assembled.fa.gz", ["gzip", "-dc"], 10000),
    ]
    for label, url, dec, ml in targets:
        try:
            stream_extract_sukuna_contigs(label, url, dec, dmnd_db, min_len=ml)
        except Exception as e:
            print(f"  ERROR {label}: {e}", flush=True)

if __name__ == "__main__":
    main()

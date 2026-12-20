#!/usr/bin/env python3
"""
Step 01: Download Sukunaarchaeum mirabile (AP040136), its clade relatives from
NCBI / ENA / Logan, ultra-reduced complete-genome controls (<250 kb), DPANN &
archaeal controls, and reviewed Swiss-Prot archaeal + bacterial reference proteins.
"""
import gzip
import json
import os
import subprocess
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = Path("/Users/kamen/.gemini/antigravity/scratch/conjecture-199")
DATA = BASE / "data"
for sub in ["clade", "controls", "ultra_reduced", "sprot", "ena_raw", "pdb"]:
    (DATA / sub).mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "Mozilla/5.0 (compatible; ResearchBot/1.0)"}

def curl_dl(url: str, dest: Path, timeout: int = 120) -> bool:
    if dest.exists() and dest.stat().st_size > 200:
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = ["curl", "-sSL", "--fail", "--max-time", str(timeout), "-A", UA["User-Agent"], url, "-o", str(tmp)]
    r = subprocess.run(cmd, capture_output=True)
    if r.returncode == 0 and tmp.exists() and tmp.stat().st_size > 100:
        tmp.rename(dest)
        return True
    if tmp.exists():
        tmp.unlink()
    return False

def ncbi_assembly_fna(acc: str, dest_dir: Path) -> bool:
    """Download genomic fna.gz from NCBI Datasets API (or FTP via summary)."""
    out_fna = dest_dir / f"{acc}.fna"
    if out_fna.exists() and out_fna.stat().st_size > 500:
        return True
    # Use NCBI Datasets v2 genome download zip or assembly summary FTP
    zip_path = dest_dir / f"{acc}.zip"
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download?include_annotation_type=GENOME_FASTA,GENOME_GFF,PROT_FASTA"
    if curl_dl(url, zip_path, timeout=180):
        # Extract fna and faa
        r = subprocess.run(
            ["python3", "-c", f"""
import zipfile, pathlib
zp = zipfile.ZipFile({str(zip_path)!r})
out_dir = pathlib.Path({str(dest_dir)!r})
for name in zp.namelist():
    if name.endswith('_genomic.fna'):
        (out_dir / '{acc}.fna').write_bytes(zp.read(name))
    elif name.endswith('protein.faa'):
        (out_dir / '{acc}.faa').write_bytes(zp.read(name))
    elif name.endswith('genomic.gff'):
        (out_dir / '{acc}.gff').write_bytes(zp.read(name))
"""],
            capture_output=True, text=True
        )
        zip_path.unlink(missing_ok=True)
        if out_fna.exists() and out_fna.stat().st_size > 500:
            return True
    return False

def main():
    print("=== 1. Downloading Sukunaarchaeum mirabile AP040136 (FASTA + GenBank) ===")
    ok_fa = curl_dl(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=AP040136&rettype=fasta&retmode=text",
        DATA / "clade" / "AP040136.fna"
    )
    ok_gb = curl_dl(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=AP040136&rettype=gbwithparts&retmode=text",
        DATA / "clade" / "AP040136.gbk"
    )
    ok_faa = curl_dl(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=AP040136&rettype=fasta_cds_aa&retmode=text",
        DATA / "clade" / "AP040136.faa"
    )
    ok_ffn = curl_dl(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=AP040136&rettype=fasta_cds_na&retmode=text",
        DATA / "clade" / "AP040136.ffn"
    )
    print(f"  AP040136: fna={ok_fa}, gbk={ok_gb}, faa={ok_faa}, ffn={ok_ffn}")

    print("=== 2. Downloading NCBI Clade Relatives ===")
    ncbi_clade = ["GCA_041442895.1", "GCA_041443065.1", "GCA_041447055.1"]
    with ThreadPoolExecutor(max_workers=6) as ex:
        res = list(ex.map(lambda a: (a, ncbi_assembly_fna(a, DATA / "clade")), ncbi_clade))
    for a, ok in res:
        print(f"  {a}: {ok}")

    print("=== 3. Downloading Ultra-Reduced Complete Genomes (<260 kb controls) ===")
    # Famous ultra-reduced complete bacterial endosymbionts (standard CAG=Gln!)
    # Nasuia (112 kb), Tremblaya (139 kb), Hodgkinia (144 kb), Carsonella (160 kb),
    # Zinderia (208 kb), Sulcia (245 kb), Uzinura (263 kb)
    ultra = [
        ("Nasuia_deltocephalinicola", "GCF_000442605.1"),
        ("Tremblaya_princeps", "GCF_000219195.1"),
        ("Hodgkinia_cicadicola", "GCF_000023645.1"),
        ("Carsonella_ruddii", "GCF_000010365.1"),
        ("Zinderia_insecticola", "GCF_000147015.1"),
        ("Sulcia_muelleri", "GCF_000017525.1"),
    ]
    with ThreadPoolExecutor(max_workers=6) as ex:
        res = list(ex.map(lambda x: (x[0], x[1], ncbi_assembly_fna(x[1], DATA / "ultra_reduced")), ultra))
    for name, acc, ok in res:
        print(f"  {name} ({acc}): {ok}")

    print("=== 4. Downloading Archaeal & DPANN Control Genomes ===")
    controls = [
        "GCA_000008085.1",  # Nanoarchaeum equitans (490 kb)
        "GCF_000091665.1",  # Methanocaldococcus jannaschii
        "GCF_000016525.1",  # Methanobrevibacter smithii
        "GCF_000012545.1",  # Methanothermobacter / control
        "GCF_000017185.1",  # Ignicoccus hospitalis
        "GCF_003550015.1",  # Nanoarchaeota / control
        "GCA_002438785.1",  # DPANN
        "GCA_002399785.1",  # DPANN
        "GCA_002404835.1",  # DPANN
        "GCA_002483745.1",  # DPANN
        "GCA_018829335.1",  # DPANN
        "GCA_027068385.1",  # Njordarchaeales
        "GCA_000402355.1",  # Nanoarchaeote Nst1
        "GCA_030055615.1",  # control
        "GCA_035655375.1",  # control
    ]
    with ThreadPoolExecutor(max_workers=6) as ex:
        res = list(ex.map(lambda a: (a, ncbi_assembly_fna(a, DATA / "controls")), controls))
    for a, ok in res:
        print(f"  {a}: {ok}")

    print("=== 5. Downloading Reviewed Swiss-Prot (All Archaea + Model Bacteria) ===")
    # Archaea reviewed Swiss-Prot (~19,500 entries, ~6 MB compressed)
    sp_arc = DATA / "sprot" / "sprot_archaea.fasta.gz"
    ok_arc = curl_dl(
        "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=(taxonomy_id:2157)+AND+(reviewed:true)",
        sp_arc, timeout=180
    )
    # Bacterial model strains reviewed Swiss-Prot (E. coli K12 83333, B. subtilis 224308, M. genitalium 243273, T. thermophilus 262724, A. aeolicus 224324, T. maritima 243274)
    sp_bac = DATA / "sprot" / "sprot_bacteria_models.fasta.gz"
    ok_bac = curl_dl(
        "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=((taxonomy_id:83333)+OR+(taxonomy_id:224308)+OR+(taxonomy_id:243273)+OR+(taxonomy_id:262724)+OR+(taxonomy_id:224324)+OR+(taxonomy_id:243274))+AND+(reviewed:true)",
        sp_bac, timeout=180
    )
    print(f"  Swiss-Prot archaea={ok_arc} ({sp_arc.stat().st_size if ok_arc else 0} B), bacteria_models={ok_bac} ({sp_bac.stat().st_size if ok_bac else 0} B)")

    print("=== 6. Checking ENA Clade Metagenome Assembly URLs ===")
    erzs = ["ERZ1764467", "ERZ21818090", "ERZ925373", "ERZ28654971", "ERZ28011780"]
    for erz in erzs:
        url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={erz}&result=analysis&fields=analysis_accession,submitted_ftp,submitted_bytes,generated_ftp"
        r = subprocess.run(["curl", "-sL", url], capture_output=True, text=True)
        print(f"  {erz}: {r.stdout.strip().splitlines()[-1] if r.stdout.strip() else 'EMPTY'}")

    print("=== 7. Checking Logan SRR23031602 size ===")
    r = subprocess.run(["curl", "-sI", "https://logan-pub.s3.amazonaws.com/c/SRR23031602/SRR23031602.contigs.fa.zst"], capture_output=True, text=True)
    for line in r.stdout.splitlines():
        if line.lower().startswith("content-length") or line.startswith("HTTP"):
            print("  Logan SRR23031602:", line)

if __name__ == "__main__":
    main()

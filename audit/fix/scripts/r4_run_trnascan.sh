#!/bin/bash
# R4: re-call tRNAs with tRNAscan-SE 2.0.12 (Infernal 1.1.5), built from source into audit/tools/local.
# Clade contigs: --max (Infernal without HMM filter; needed to recover the divergent tRNA(CUG)); controls: default mode.
# Archaea / clade -> -A (archaeal model); bacteria -> -B.
B="$(cd "$(dirname "$0")/../../.." && pwd)"
export PATH="$B/audit/tools/local/bin:$PATH"
O=$B/audit/fix/results/trnascan
mkdir -p $O; cd $O
run() { # name fna mode extra
  n=$1; f=$2; m=$3; shift 3
  if [ -s ${n}.out ]; then echo "skip $n"; return; fi
  nice -n 15 tRNAscan-SE $m --detail --thread 2 "$@" -o ${n}.out -f ${n}.ss -a ${n}.fa -m ${n}.stats $f > ${n}.log 2>&1
  echo "done $n $(date +%T)"
}
for g in ERZ28654971 ERZ21818090 ERZ925373; do run $g $B/data/clade/$g.fna -A --max -X 10; done
for g in GCA_000008085.1 GCA_000402355.1 GCA_018829335.1 GCA_027068385.1 GCA_030055615.1 GCA_035655375.1 GCF_000016525.1 GCF_000017185.1 GCF_000091665.1; do run $g $B/data/controls/$g.fna -A; done
for g in GCA_002399785.1 GCA_002404835.1 GCA_002438785.1 GCA_002483745.1 GCF_003550015.1; do run $g $B/data/controls/$g.fna -B; done
for g in GCA_000023645.1 GCA_000147015.1 GCF_000010365.1 GCF_000017525.1 GCF_000219195.1 GCF_000442605.1; do run $g $B/data/ultra_reduced/$g.fna -B; done
echo ALLDONE

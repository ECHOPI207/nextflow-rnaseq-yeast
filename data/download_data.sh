#!/usr/bin/env bash
# Download the 6 selected runs of ENA study PRJNA386616 (S. cerevisiae,
# SC control vs low-phosphate) at full depth, verifying gzip integrity.
# ENA read counts: SC_R1 1,184,580; SC_R2 1,245,453; SC_R3 1,394,311;
# LowPi_R1 834,770; LowPi_R2 1,064,483; LowPi_R3 764,236.
set -euo pipefail
cd "$(dirname "$0")/raw_fastq"
fetch() {
  local sample=$1 run=$2 mate=$3
  local subdir=$(printf "%03d" $((10#${run: -1})))
  local url="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR555/${subdir}/${run}/${run}_${mate}.fastq.gz"
  local out="${sample}_R${mate}.fastq.gz"
  for attempt in 1 2 3; do
    curl -sL --retry 3 --retry-delay 5 "$url" -o "$out"
    if gzip -t "$out" 2>/dev/null; then
      echo "$out ok: $(( $(zcat "$out" | wc -l) / 4 )) reads"
      return 0
    fi
    echo "$out attempt $attempt corrupt, retrying"
  done
  echo "FAILED $out" >&2
  return 1
}
fetch SC_R1 SRR5557964 1; fetch SC_R1 SRR5557964 2
fetch SC_R2 SRR5557963 1; fetch SC_R2 SRR5557963 2
fetch SC_R3 SRR5557962 1; fetch SC_R3 SRR5557962 2
fetch LowPi_R1 SRR5557960 1; fetch LowPi_R1 SRR5557960 2
fetch LowPi_R2 SRR5557959 1; fetch LowPi_R2 SRR5557959 2
fetch LowPi_R3 SRR5557972 1; fetch LowPi_R3 SRR5557972 2

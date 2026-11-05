#!/bin/zsh
set -euo pipefail

base="ANALYSIS_GATE4_SC_INTAKE_PILOT_2026-10-30/数据"
log_dir="ANALYSIS_GATE4_SC_INTAKE_PILOT_2026-10-30/日志"
mkdir -p "$base/GSE283080" "$base/GSE248453" "$log_dir"

download_one() {
  local url="$1"
  local out="$2"
  echo "$(date -u +%FT%TZ) DOWNLOAD $url" >> "$log_dir/download.log"
  curl -L --fail --silent --show-error --retry 3 --retry-delay 2 --continue-at - \
    -o "$out" "$url"
  shasum -a 256 "$out" >> "$log_dir/download.sha256"
}

for spec in \
  "GSE283080|GSM8655601|GSM8655601_Infla1" \
  "GSE283080|GSM8655602|GSM8655602_Infla2" \
  "GSE283080|GSM8655603|GSM8655603_Fibro1" \
  "GSE283080|GSM8655604|GSM8655604_Fibro2" \
  "GSE248453|GSM7914562|GSM7914562_DK1_low" \
  "GSE248453|GSM7914563|GSM7914563_DK2_high" \
  "GSE248453|GSM7914564|GSM7914564_DK3_low" \
  "GSE248453|GSM7914565|GSM7914565_DK4_low" \
  "GSE248453|GSM7914566|GSM7914566_DK5_high" \
  "GSE248453|GSM7914567|GSM7914567_DK6_high" \
  "GSE248453|GSM7914568|GSM7914568_DK7_high" \
  "GSE248453|GSM7914569|GSM7914569_DK8_low"; do
  IFS='|' read -r gse gsm prefix <<< "$spec"
  if [[ "$gse" == "GSE283080" ]]; then
    sample_dir="GSM8655nnn"
  else
    sample_dir="GSM7914nnn"
  fi
  for suffix in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
    url="https://ftp.ncbi.nlm.nih.gov/geo/samples/${sample_dir}/${gsm}/suppl/${prefix}_${suffix}"
    out="$base/$gse/${prefix}_${suffix}"
    download_one "$url" "$out"
  done
done

echo "$(date -u +%FT%TZ) DOWNLOADS_COMPLETE" >> "$log_dir/download.log"

#!/bin/bash
# Download each site zip, extract only the FLUXMET_MM monthly csv, discard the zip.
set -u
cd "/Users/bsen3/Library/Mobile Documents/com~apple~CloudDocs/Documents/SFTS"
mkdir -p data/fluxnet_mm
tmp=$(mktemp -d)
while IFS=$'\t' read -r sid igbp nyr link; do
  [ -f "data/fluxnet_mm/${sid}.csv" ] && { echo "skip $sid (exists)"; continue; }
  echo "downloading $sid ($igbp, ${nyr}yr)..."
  curl -sL "$link" -o "$tmp/${sid}.zip" || { echo "  FAILED download $sid"; continue; }
  unzip -j -o "$tmp/${sid}.zip" "*FLUXMET_MM*" -d "$tmp/ex_${sid}" >/dev/null 2>&1
  mm=$(ls "$tmp/ex_${sid}"/*FLUXMET_MM*.csv 2>/dev/null | head -1)
  if [ -n "$mm" ]; then mv "$mm" "data/fluxnet_mm/${sid}.csv"; echo "  extracted $sid ($(wc -c < data/fluxnet_mm/${sid}.csv) bytes)"; else echo "  NO MM file in $sid"; fi
  rm -rf "$tmp/${sid}.zip" "$tmp/ex_${sid}"
done < "${1:-data/_fluxnet_sites.txt}"
rm -rf "$tmp"
echo "DONE. Extracted $(ls data/fluxnet_mm/*.csv 2>/dev/null | wc -l | tr -d ' ') site files."

#!/bin/bash
# Download ODIAC2023 monthly 1 km rasters for 2000, 2005, 2010, 2015 and 2020 with 8 parallel
# range connections, sum each month over the 2025 GHS-UCDB R2024A polygons, then delete the raster.
# Rasters are stored in $EXT_DATA/odiac (default data/external/odiac). Run from the paper folder.
# Resumable: months already in the output CSV are skipped.
set -u
BASE="https://db.cger.nies.go.jp/nies_data/10.17595/20170411.001/odiac2023/1km_tiff"
TMP="${EXT_DATA:-data/external}/odiac"; mkdir -p "$TMP"
OUT="data/clean/odiac24_city_monthly.csv"
N=8

for Y in 2000 2005 2010 2015 2020; do
  YY=${Y:2:2}
  for M in 01 02 03 04 05 06 07 08 09 10 11 12; do
    if [ -f "$OUT" ] && grep -q ",$Y,$((10#$M))," "$OUT"; then echo "skip $Y-$M"; continue; fi
    F="odiac2023_1km_excl_intl_${YY}${M}.tif.gz"; U="$BASE/$Y/$F"
    SIZE=$(curl -sI "$U" | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
    CH=$(( (SIZE + N - 1) / N ))
    # Each piece is fetched until it has exactly its expected bytes; a dropped
    # connection resumes from where that piece stopped (up to 20 tries).
    get_part() {
      local i=$1 S=$2 E=$3 P="$TMP/$F.part$1" want=$(( $3 - $2 + 1 )) have tries=0
      : > "$P"
      while :; do
        have=$(stat -f%z "$P")
        [ "$have" -eq "$want" ] && break
        [ "$have" -gt "$want" ] && : > "$P"
        tries=$((tries+1)); [ $tries -gt 20 ] && { echo "part $i failed"; return 1; }
        # Keep a retry only if the server honoured the range (HTTP 206);
        # a 200 means it sent the whole file, which is discarded.
        code=$(curl -s --retry 5 --max-time 600 -r $((S+have))-$E -o "$P.try" -w '%{http_code}' "$U")
        [ "$code" = "206" ] && cat "$P.try" >> "$P"
        rm -f "$P.try"
      done
    }
    for i in $(seq 0 $((N-1))); do
      S=$((i*CH)); E=$((S+CH-1)); [ $E -ge $SIZE ] && E=$((SIZE-1))
      get_part $i $S $E &
    done
    wait
    cat $(for i in $(seq 0 $((N-1))); do echo "$TMP/$F.part$i"; done) > "$TMP/$F"
    rm -f "$TMP/$F".part*
    GOT=$(stat -f%z "$TMP/$F")
    if [ "$GOT" != "$SIZE" ]; then echo "size mismatch $F ($GOT vs $SIZE)"; rm -f "$TMP/$F"; exit 1; fi
    gunzip -f "$TMP/$F"
    Rscript code/v24/06_odiac24_extract.R "$TMP/${F%.gz}" $Y $((10#$M)) "$OUT" || exit 1
    rm -f "$TMP/${F%.gz}"
  done
done
echo DONE

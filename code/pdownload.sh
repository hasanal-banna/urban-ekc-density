#!/bin/bash
# Parallel range download: pdownload.sh <url> <output file> [connections, default 8]
# Splits the file into byte ranges, fetches each over its own connection, resumes
# dropped pieces (keeping only HTTP 206 replies), joins them and checks the size
# against Content-Length. Falls back to one connection if ranges are not supported.
set -u
U="$1"; OUT="$2"; N="${3:-8}"
SIZE=$(curl -sIL "$U" | tr -d '\r' | awk 'tolower($1)=="content-length:"{v=$2} END{print v}')
[ -z "$SIZE" ] && { echo "no size for $U"; exit 1; }
if [ -f "$OUT" ] && [ "$(stat -f%z "$OUT")" = "$SIZE" ]; then echo "have $OUT"; exit 0; fi
code=$(curl -s -r 0-0 -o /dev/null -w '%{http_code}' "$U")
if [ "$code" != "206" ]; then
  echo "ranges not supported, single connection: $OUT"
  curl -sL --retry 5 -o "$OUT" "$U"
else
  CH=$(( (SIZE + N - 1) / N ))
  get_part() {
    local i=$1 S=$2 E=$3 P="$OUT.part$1" want=$(( $3 - $2 + 1 )) have tries=0 c
    : > "$P"
    while :; do
      have=$(stat -f%z "$P")
      [ "$have" -eq "$want" ] && break
      [ "$have" -gt "$want" ] && : > "$P"
      tries=$((tries+1)); [ $tries -gt 20 ] && { echo "part $i failed"; return 1; }
      c=$(curl -s --retry 5 --max-time 900 -r $((S+have))-$E -o "$P.try" -w '%{http_code}' "$U")
      [ "$c" = "206" ] && cat "$P.try" >> "$P"
      rm -f "$P.try"
    done
  }
  for i in $(seq 0 $((N-1))); do
    S=$((i*CH)); E=$((S+CH-1)); [ $E -ge $SIZE ] && E=$((SIZE-1))
    get_part $i $S $E &
  done
  wait
  cat $(for i in $(seq 0 $((N-1))); do echo "$OUT.part$i"; done) > "$OUT"
  rm -f "$OUT".part*
fi
GOT=$(stat -f%z "$OUT")
if [ "$GOT" != "$SIZE" ]; then echo "size mismatch $OUT ($GOT vs $SIZE)"; rm -f "$OUT"; exit 1; fi
echo "ok $OUT $SIZE"

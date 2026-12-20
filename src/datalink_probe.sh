#!/bin/bash
# Probe Gaia DataLink with a single-star request every INTERVAL seconds (default 600); log the HTTP status.
# Stops after the first success (exit 0) or once MAX seconds have passed (exit 1; 0 = no limit).
# Usage: src/datalink_probe.sh [INTERVAL] [MAX]
cd "$(dirname "$0")/.."
INTERVAL=${1:-600}; MAX=${2:-0}; T0=$(date +%s)
mkdir -p data/probe
while true; do
  code=$(curl -sS -m 180 -o data/probe/dl_probe.bin -w "%{http_code}" "https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&ID=4736075559880622976&FORMAT=csv&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_STANDARD&VALID_DATA=false" 2>/dev/null)
  echo "$(date -u +%FT%TZ) $code $(file -b data/probe/dl_probe.bin | cut -c1-40)" >> data/datalink_probe.log
  if [ "$code" = "200" ]; then exit 0; fi
  if [ "$MAX" -gt 0 ] && [ $(( $(date +%s) - T0 + INTERVAL )) -gt "$MAX" ]; then exit 1; fi
  sleep "$INTERVAL"
done

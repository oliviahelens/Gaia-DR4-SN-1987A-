#!/bin/bash
# Probe the Gaia DataLink service every 10 minutes; log HTTP status. Stops after the first success.
cd "$(dirname "$0")/.."
mkdir -p data/probe
while true; do
  code=$(curl -sS -m 120 -o data/probe/dl_probe.bin -w "%{http_code}" "https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&ID=4736075559880622976&FORMAT=csv&RELEASE=Gaia+DR4&DATA_STRUCTURE=DATAMODEL_STANDARD&VALID_DATA=false" 2>/dev/null)
  echo "$(date -u +%FT%TZ) $code $(file -b data/probe/dl_probe.bin | cut -c1-40)" >> data/datalink_probe.log
  if [ "$code" = "200" ]; then break; fi
  sleep 600
done

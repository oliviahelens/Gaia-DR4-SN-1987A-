#!/bin/bash
# Exit (and so notify) when the DataLink probe log records HTTP 200.
cd "$(dirname "$0")/.."
until grep -q " 200 " data/datalink_probe.log 2>/dev/null; do sleep 30; done
echo "DATALINK BACK: $(grep ' 200 ' data/datalink_probe.log | head -1)"

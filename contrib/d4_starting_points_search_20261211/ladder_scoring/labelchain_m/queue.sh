#!/bin/bash
cd "$(dirname "$0")"
while pgrep -f "runjobs.sh jobs_m3" >/dev/null; do sleep 10; done
for f in "$@"; do ./runjobs.sh $f; done

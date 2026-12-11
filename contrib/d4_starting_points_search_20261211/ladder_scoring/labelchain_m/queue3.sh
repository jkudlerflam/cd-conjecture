#!/bin/bash
cd "$(dirname "$0")"
while [ $(pgrep -fc "python3 lcm_dmrg") -gt 0 ]; do sleep 5; done
./runjobs.sh jobs_final.txt

#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
echo 'e715e1b4b87fd0c625c33d760392b51ad67705ad3fb0934557e95a67b1f155d1  ../../src/w46/W46_S1_census_5m_6m/ff_5m_6m_all.jsonl' | sha256sum -c -
python3 -B -O verify_bridge.py

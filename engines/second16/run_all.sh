#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PYTHONPATH="$PWD" python -O spectral_gap_16vertex.py > SPECTRAL_GAP_RUN.log
PYTHONPATH="$PWD" CELLS=0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25 python -O -u full_16vertex_taylor_engine.py > REPLAY_ALL26.log
PYTHONPATH="$PWD" PARENTS=0,1,3,4 DEPTH=1 python -O -u refine_cover.py > REPLAY_REFINED.log
PYTHONPATH="$PWD" python -O test_second_engine.py > REPLAY_TEST.log
PYTHONPATH="$PWD" python -O check_complete_cover.py > REPLAY_COVER.log

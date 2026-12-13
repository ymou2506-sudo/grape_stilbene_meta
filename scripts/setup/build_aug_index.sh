#!/usr/bin/env bash
set -e
cd .
export PATH=$PWD/tools/cenv/bin:$PATH
export LD_LIBRARY_PATH=$PWD/tools/cenv/lib:$PWD/tools/cenv/lib64:$LD_LIBRARY_PATH
if [ ! -d resources/ref/salmon_index_aug ]; then
  salmon index -t resources/ref/Vitvi_PN40024_transcripts_aug.fa \
    -i resources/ref/salmon_index_aug -k 31 --keepDuplicates --threads 8
fi
echo "[INDEX DONE]"
ls resources/ref/salmon_index_aug/ | head

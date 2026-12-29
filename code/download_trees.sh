#!/bin/sh
# GTDB release 232 reference trees (https://gtdb.ecogenomic.org), into the data folder
set -e
cd "$(dirname "$0")/../data"
B=https://data.gtdb.ecogenomic.org/releases/release232/232.0
for d in ar53 bac120; do [ -s ${d}_r232.tree ] || { curl -fL -o ${d}_r232.tree.gz $B/${d}_r232.tree.gz && gunzip -f ${d}_r232.tree.gz; }; done

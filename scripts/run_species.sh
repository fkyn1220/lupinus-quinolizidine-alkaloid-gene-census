#!/bin/bash
# usage: run_species.sh <species_key> <ftp_dir> <genomic_file>
set -u
KEY="$1"; FTP="$2"; FILE="$3"
BASE=~/workspace/legume-quinolizidine/main/work
MP=$BASE/bin/miniprot
mkdir -p $BASE/genomes $BASE/miniprot
GZ=$BASE/genomes/${KEY}.fna.gz
if [ ! -s "$GZ" ]; then
  curl -sL --retry 3 --max-time 1800 "${FTP}${FILE}" -o "$GZ.tmp" && mv "$GZ.tmp" "$GZ"
fi
ls -la "$GZ"
gzip -t "$GZ" && echo GZIP_OK
time $MP -t4 -p 0.5 -N 100 --outn=100 --outs=0.5 --outc=0.3 -u "$GZ" $BASE/teacher16.faa > $BASE/miniprot/${KEY}.paf 2> $BASE/miniprot/${KEY}.log
echo "paf lines: $(wc -l < $BASE/miniprot/${KEY}.paf)"
time $MP -t4 -p 0.5 -N 100 --outn=100 --outs=0.5 --outc=0.3 --trans "$GZ" $BASE/teacher16.faa > $BASE/miniprot/${KEY}.trans.faa 2>> $BASE/miniprot/${KEY}.log
echo "trans seqs: $(grep -c '^>' $BASE/miniprot/${KEY}.trans.faa)"

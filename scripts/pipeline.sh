#!/bin/bash
# Sequential miniprot (memory), parallel download only.
set -u
BASE=~/workspace/legume-quinolizidine/main/work
MP=$BASE/bin/miniprot
MAN=$BASE/species_manifest.tsv
# download missing (4 parallel curl)
tail -n +2 "$MAN" | while IFS=$'\t' read -r sp tribe scope acc level ann ftp file size; do
  key=$(echo "$sp" | sed 's/ //g;s/\./_/g' | sed 's/__/_/g')
  # key format must match classify key_of: spaces->_ , dots removed
  key=$(echo "$sp" | tr ' ' '_' | tr -d '.')
  gz=$BASE/genomes/${key}.fna.gz
  if [ ! -s "$gz" ]; then echo "$key $ftp$file $gz"; fi
done > $BASE/download_list.txt
cat $BASE/download_list.txt
download_one() {
  key=$1; url=$2; gz=$3
  curl -sL --retry 3 --max-time 1800 "$url" -o "$gz.tmp" && mv "$gz.tmp" "$gz" && echo "DL_DONE $key $(stat -c%s "$gz")"
}
export -f download_one
xargs -a $BASE/download_list.txt -P 4 -L 1 bash -c 'download_one "$@"' _
echo ALL_DOWNLOADS_DONE
# sequential miniprot, single --trans run (contains PAF + ##STA protein)
tail -n +2 "$MAN" | while IFS=$'\t' read -r sp tribe scope acc level ann ftp file size; do
  key=$(echo "$sp" | tr ' ' '_' | tr -d '.')
  gz=$BASE/genomes/${key}.fna.gz
  trans=$BASE/miniprot/${key}.trans.faa
  if [ -s "$trans" ] && grep -q '##STA' "$trans"; then echo "SKIP $key"; continue; fi
  echo "MINIPROT_START $key $(date +%H:%M:%S)"
  $MP -t2 -M 3 -p 0.5 -N 100 --outn=100 --outs=0.5 --outc=0.3 --trans "$gz" $BASE/teacher16.faa > "$trans.tmp" 2> $BASE/miniprot/${key}.log
  mv "$trans.tmp" "$trans"
  grep -v '^##STA' "$trans" > $BASE/miniprot/${key}.paf
  echo "MINIPROT_DONE $key paf=$(wc -l < $BASE/miniprot/${key}.paf) $(date +%H:%M:%S)"
done
echo PIPELINE_ALL_DONE

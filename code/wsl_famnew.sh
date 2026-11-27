#!/usr/bin/env bash
# v4.8 fresh run, WSL: famnew for ALL classes (author decision 2026-11-15): every class consensus of the existing arrays (out/) and of
# the new candidates (new03_<G>/) is BLASTed against the family library of both haplotypes (>G|family); families written to
# famnew.tsv per set; the existing copies get them in family_id (famnew.py apply); new03_<G>/famnew.tsv and new_allvsall.tsv then hold
# BOTH sets, so 59 / 59d name 'new:' classes of either set the same way.
# v4.9 copy (2026-11-18): ROOT = parent of the folder holding this script (override SATCHAIN_ROOT_WSL, a /mnt/... path). In v4.9 the
# BLAST families are replaced by the de novo definitions (run_definitions.sh step 5 keeps them as *.blast_pass3); what later steps read
# from this step: class_consensus.fa (famcirc, array_architecture.py) and satlib/satlib.fa (famcirc). The library is the v4.5 one: when
# step 5 has already replaced 04_satellite_family_consensuses.fa, its kept copy *.v45 is used.
# usage (Git Bash; needs the author's go for WSL): MSYS_NO_PATHCONV=1 wsl.exe -e bash /mnt/f/data/satellite_FISH/satchain_v4.9_2026-11-18/code/wsl_famnew.sh
set -eo pipefail
source ~/mambaforge/etc/profile.d/conda.sh; conda activate assembly; set -u
R=${SATCHAIN_ROOT_WSL:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}; SC=/mnt/f/data/SatChain_classify/satchain; T=${THREADS:-4}
B='6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen'
echo "== famnew: root $R $(date '+%F %T')"; mkdir -p $R/satlib
# 2026-11-15: library DOUBLED (each consensus twice, code/double_fa.py) so a class consensus in another phase than the family consensus
# aligns over its full length; BLAST rows get slen halved back (half_slen) so famnew / 59d use the original lengths.
# BLAST with -dust no -soft_masking false (simple repeats were masked) and -word_size 7 -evalue 1e-2 (36-bp units); identity >= 80 % and
# coverage >= 50 % in famnew.py / 59d do the filtering.
if [ ! -s $R/satlib/satlib_x2.nsq ]; then
  for G in Gar Mac; do L4=$R/out/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa; [ -s $L4.v45 ] && L4=$L4.v45; sed "s/^>/>${G}|/" $L4; done > $R/satlib/satlib.fa
  python3 -B $R/code/double_fa.py $R/satlib/satlib.fa $R/satlib/satlib_x2.fa
  makeblastdb -in $R/satlib/satlib_x2.fa -dbtype nucl -out $R/satlib/satlib_x2 > /dev/null
fi
half_slen() { awk -F'	' 'BEGIN{OFS="	"}{$12=int($12/2); print}'; }
BO="-evalue 1e-2 -dust no -soft_masking false -word_size 7 -num_threads $T"
for G in Gar Mac; do
  O=$R/out/fClaHyb_${G}_satellites; N=$R/new03_$G
  for D in $O $N; do
    echo "== famnew $G $(basename $D) $(date '+%F %T')"
    python3 -B $SC/famnew.py export $G $D $D/class_consensus.fa
    blastn -task blastn -query $D/class_consensus.fa -db $R/satlib/satlib_x2 $BO -max_target_seqs 5 -outfmt "$B" | half_slen > $D/class_vs_satlib.tsv
    python3 -B $SC/famnew.py assign $G $D $D/class_vs_satlib.tsv $D/famnew_set.tsv
  done
  python3 -B $SC/famnew.py apply $G $O $O/famnew_set.tsv
  # both sets in the files 59 / 59d read from the new03 dir
  { cat $N/famnew_set.tsv; tail -n +2 $O/famnew_set.tsv; } > $N/famnew.tsv
  cat $N/class_consensus.fa $O/class_consensus.fa > $N/new_consensus.fa
  python3 -B $R/code/double_fa.py $N/new_consensus.fa $N/new_consensus_x2.fa
  makeblastdb -in $N/new_consensus_x2.fa -dbtype nucl -out $N/newcons_x2 > /dev/null
  echo "== all-vs-all $G $(date '+%F %T')"
  blastn -task blastn -query $N/new_consensus.fa -db $N/newcons_x2 $BO -max_target_seqs 50 -outfmt "$B" | half_slen > $N/new_allvsall.tsv
  awk -F'\t' 'NR>1{print ($3 ~ /^new:/ ? "new" : "family")}' $N/famnew.tsv | sort | uniq -c
done
echo WSL_FAMNEW_DONE

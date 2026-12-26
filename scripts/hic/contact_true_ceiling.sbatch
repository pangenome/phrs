#!/bin/bash
#SBATCH -p workers,tux
#SBATCH -c 16
#SBATCH -t 1:00:00
#SBATCH --mem=30G
#SBATCH --exclude=octopus02,octopus07
# largest share of true contacts between PHRs of two arms (Methods, "Density of contacts between similar arms"). DIR: folder of the programs, OUT: folder of the results, NPZ: folder of the tables of contact_certain_ratio.py, edlib in PYTHONPATH
#   sbatch contact_true_ceiling.sbatch DIR OUT MAP                 MAP = hg002hic, chm13, porec, cifi or MAP_true (simulated map of only true contacts): distances, and for the real maps the places of the contacts that no single chromosome explains
#   sbatch contact_true_ceiling.sbatch DIR OUT summary             ceiling.tsv
#   sbatch -c 32 contact_true_ceiling.sbatch DIR OUT blind NPZ     blind.tsv, blind spot of the model
set -euxo pipefail
PY="/moosefs/guarracino/condatools/porec/1.0-rebuilt/bin/python3 -B"; DIR=$1; OUT=$2; X=/moosefs/guarracino/HPRCv2/PHR_III/simhic_final33; C=$X/realdist/contact_reads; G=$X/realdist/genome_split; A=$X/certain/in; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; date; hostname; md5sum $DIR/contact_{replaced_distance,true_places,true_ceiling,model_blind}.py; mkdir -p $OUT
if [ $3 = summary ]; then $PY $DIR/contact_true_ceiling.py $OUT $OUT/ceiling.tsv hg002hic=$G/hg002hic.wgh.tsv chm13=$G/chm13.wgh.tsv porec=$G/porec.wgh.tsv cifi=$G/cifi.wgh.tsv; cat $OUT/ceiling.tsv; exit; fi
if [ $3 = blind ]; then $PY -W ignore $DIR/contact_model_blind.py $OUT/blind.tsv 32 0.02,0.1,0.3 1,3,10,30,100,1000 $4/{porec,cifi,hg002hic,chm13}.npz; cat $OUT/blind.tsv; exit; fi
g=hg002; parts() { printf "$C/%s.tsv.gz," "$@" | sed 's/,$//'; }
case $3 in
hg002hic) r=$(parts hg002hic); k=$G/hg002hic.wgh.tsv; a=hg002_hic_wprof;;
chm13) g=chm13; r=$(parts chm13); k=$G/chm13.wgh.tsv; a=chm13_hic_wprof;;
porec) r=$(parts porec1.part0 porec2.part0 porec1.part{1..9} porec2.part{1..9}); k=$G/porec.wgh.tsv; a=hg002_porec_mq0_v2_wprof;;
cifi) r=$(parts cifi.part{0..6}); k=$G/cifi.wgh.tsv; a=cifi;;
hg002hic_true) r=$(parts hg002hictrue36); k=$C/hg002hictrue36.wg.tsv;;
chm13_true) g=chm13; r=$(parts chm13true36); k=$C/chm13true36.wg.tsv;;
porec_true) r=$(parts ptrue127); k=$C/ptrue127.wg.tsv;;
cifi_true) r=$(parts true116); k=$C/true116.check.tsv;;
esac
$PY $DIR/contact_replaced_distance.py $3 $r $k $X/${g}_null.domains.tsv $X/${g}_null.ext.fa.gz $OUT/$3.npz
case $3 in *_true) ;; *) $PY $DIR/contact_true_places.py $3 $r $k $X/${g}_null.domains.tsv $X/${g}_null.ext.fa.gz $A/$a.arms.tsv $OUT/$3.npz $OUT/$3.places.tsv;; esac
date; echo done

#!/bin/bash
# HG002, otozomlar (chr1-22): PanGenie ile SNP / indel / SV.  Kullanim: pipeline.sh <adim>
set -euo pipefail
W=${W:-/arf/scratch/$USER/antik_wg}
ENV=${ENV:-/arf/scratch/$USER/envs/antik}        # pangenie, gargammel, rtg, bcftools
ENV2=${ENV2:-/arf/scratch/$USER/envs/truvari}    # truvari, matplotlib, python-pptx
CHRS=${CHRS:-"$(echo chr{1..22})"}
KISALT=${KISALT:-$HOME/antik/kisalt.py}
KOD=${KOD:-$PWD}
export PATH=$ENV/bin:$PATH
COVS="0.5 1 2 5 10"; ARMS="g nd d"
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab
REL=$G/release/AshkenazimTrio/HG002_NA24385_son/v5.0q
BAM=$G/data/AshkenazimTrio/HG002_NA24385_son/Element_AVITI_20231018/HG002_CHM13v2.0_Element-StdInsert_2X150_81x_20231018.bam
REG=$(echo $CHRS | tr ' ' ',')
mkdir -p $W/{in,reads,sim,pg,eval,results,log}; cd $W
get(){ [ -s "$2" ] || { wget -c -nv -O "$2.part" "$1" && mv "$2.part" "$2"; }; }
bases(){ zcat "$1" | awk 'NR%4==2{b+=length($0)}END{printf "%.0f\n",b}' > "$1.bases"; }

hazirlik(){
  get "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chm13v2.0.fa.gz" in/chm13.fa.gz
  Z=https://zenodo.org/records/7839719/files
  get "$Z/chm13_cactus_filtered_ids.vcf.gz?download=1" in/panel.vcf.gz
  get "$Z/chm13_cactus_filtered_ids_biallelic.vcf.gz?download=1" in/callset.vcf.gz
  for k in smvar stvar; do
    get $REL/HG002_CHM13v2.0_v5.0q_$k.vcf.gz in/$k.vcf.gz
    get $REL/HG002_CHM13v2.0_v5.0q_$k.benchmark.bed in/$k.bed
  done
  get https://raw.githubusercontent.com/eblerjana/pangenie/master/pipelines/run-from-callset/scripts/convert-to-biallelic.py in/convert.py
  get https://raw.githubusercontent.com/grenaud/gargammel/master/src/sizefreq.size.gz in/sizefreq.size.gz
  get $BAM.bai in/hg002.bam.bai
  [ -s ref.fa ] || { gzip -dc in/chm13.fa.gz > in/chm13.fa; samtools faidx in/chm13.fa
    samtools faidx in/chm13.fa $CHRS | awk '/^>/{print;next}{print toupper($0)}' > ref.fa.tmp; mv ref.fa.tmp ref.fa; }
  samtools faidx ref.fa
  for f in panel callset smvar stvar; do bcftools index -ft in/$f.vcf.gz; done
  bcftools view -r $REG -Ov -o panel.vcf in/panel.vcf.gz
  [ "$(bcftools query -l panel.vcf | grep -cE 'NA24385|HG002' || true)" = 0 ] || { echo "HATA: HG002 panelde"; exit 1; }
  bcftools view -r $REG -Oz -o callset.vcf.gz in/callset.vcf.gz
  bcftools view -r $REG -Oz -o hg002.vcf.gz in/smvar.vcf.gz; bcftools index -ft hg002.vcf.gz
  bcftools view -i 'abs(ILEN)<50 || TYPE="snp"' -Oz -o truth_small.vcf.gz hg002.vcf.gz; bcftools index -ft truth_small.vcf.gz
  bcftools view -r $REG in/stvar.vcf.gz | bcftools norm -m -any | bcftools view -e 'ALT="*"' -Oz -o truth_sv.vcf.gz; bcftools index -ft truth_sv.vcf.gz
  # Simulasyon smvar'dan kuruluyor: stvar'daki SV'lerin kaci smvar'da yok?
  bcftools view -i 'abs(ILEN)>=50' truth_sv.vcf.gz -Oz -o sv50.vcf.gz; bcftools index -ft sv50.vcf.gz
  bcftools norm -m -any hg002.vcf.gz -Oz -o sm_split.vcf.gz; bcftools index -ft sm_split.vcf.gz
  echo "$(bcftools isec -C -c none sv50.vcf.gz sm_split.vcf.gz | wc -l) / $(bcftools view -H sv50.vcf.gz | wc -l)" > results/sv_smvar_eksik.txt
  echo "stvar SV'lerinden smvar'da olmayan: $(cat results/sv_smvar_eksik.txt)"
  [ -d ref.sdf ] || rtg format -o ref.sdf ref.fa
}

indeks(){
  [ -f pg/indeks.ok ] || { PanGenie-index -v panel.vcf -r ref.fa -t $SLURM_CPUS_PER_TASK -o pg/indeks; touch pg/indeks.ok; }
}

gercek1(){ c=$1; o=reads/g.$c.fq.gz; [ -f $o.bases ] && return 0
  samtools view -u --subsample 0.3 --subsample-seed 11 -X $BAM in/hg002.bam.bai $c \
   | samtools fastq -F 0xD04 - | python3 $KISALT in/sizefreq.size.gz | gzip -1 > $o
  bases $o; }
gercek(){ [ -f "$KISALT" ] || { echo "kisalt.py yok: $KISALT"; exit 1; }
  export -f gercek1 bases; export BAM KISALT
  echo $CHRS | tr ' ' '\n' | xargs -P 8 -I{} bash -c 'set -euo pipefail; gercek1 {}'; }

# Yalniz 10x simule edilir; dusuk kapsamalar bundan seyreltilir (kota tasarrufu)
sim1(){ a=$1; c=$2; o=reads/$a.$c.fq.gz; [ -f $o.bases ] && return 0
  t=sim/$a.$c; rm -rf $t; mkdir -p $t/g/{endo,cont,bact}
  for h in 1 2; do samtools faidx ref.fa $c | bcftools consensus -H $h hg002.vcf.gz > $t/g/endo/hap$h.fa; done
  dmg=""; [ $a = d ] && dmg="-damage 0.024,0.36,0.0097,0.55"
  gargammel -c 10 --comp 0,0,1 -f in/sizefreq.size.gz -ss HS25 -rl 150 $dmg -o $t/s $t/g/
  AdapterRemoval --file1 $t/s_s1.fq.gz --file2 $t/s_s2.fq.gz --basename $t/ar --collapse --minlength 30 --gzip
  cat $t/ar.collapsed.gz $t/ar.collapsed.truncated.gz > $o
  bases $o; rm -rf $t; }
simule(){ export -f sim1 bases
  for c in $CHRS; do echo nd $c; echo d $c; done \
   | xargs -P 44 -n 2 bash -c 'set -euo pipefail; sim1 "$0" "$1"'; }

genotip(){ # dizi gorevi 0..14
  sets=(); for a in $ARMS; do for c in $COVS; do sets+=("$a $c"); done; done
  read a C <<< "${sets[$SLURM_ARRAY_TASK_ID]}"; T=${a}${C}x
  [ -f pg/$T.ok ] && return 0
  L=$(awk '{s+=$2}END{print s}' ref.fa.fai)
  files=(); B=0; for c in $CHRS; do files+=(reads/$a.$c.fq.gz); B=$(awk -v b=$B '{printf "%.0f",b+$1}' reads/$a.$c.fq.gz.bases); done
  p=$(awk -v C=$C -v L=$L -v B=$B 'BEGIN{p=C*L/B; print (p>1?1:p)}')
  zcat "${files[@]}" | awk -v p=$p 'BEGIN{srand(11)} NR%4==1{t=(rand()<p)} t' > pg/$T.fq
  awk -v L=$L -v T=$T 'NR%4==2{n++;b+=length($0)}END{printf "%s\t%d\t%.1f\t%.2f\n",T,n,b/n,b/L}' pg/$T.fq > results/reads_$T.tsv
  PanGenie -f pg/indeks -i pg/$T.fq -s HG002 -j $SLURM_CPUS_PER_TASK -t $SLURM_CPUS_PER_TASK -o pg/$T
  rm pg/$T.fq; touch pg/$T.ok
}

puan1(){ T=$1; [ -f eval/$T.ok ] && return 0; rm -rf eval/$T; mkdir -p eval/$T
  python3 in/convert.py callset.vcf.gz < pg/${T}_genotyping.vcf | awk 'FNR==NR{h=h "##contig=<ID=" $1 ",length=" $2 ">\n";next} /^#CHROM/{printf "%s",h} {print}' ref.fa.fai - | bcftools view -i 'GT="alt"' | bcftools sort -T eval/$T -Oz -o eval/$T/all.vcf.gz
  bcftools index -t eval/$T/all.vcf.gz
  bcftools view -i 'abs(ILEN)<50 || TYPE="snp"' -Oz -o eval/$T/small.vcf.gz eval/$T/all.vcf.gz; bcftools index -t eval/$T/small.vcf.gz
  o="-b truth_small.vcf.gz -c eval/$T/small.vcf.gz -t ref.sdf -e in/smvar.bed -T 14"
  RTG_MEM=24g rtg vcfeval $o -o eval/$T/correct
  RTG_MEM=24g rtg vcfeval $o --squash-ploidy -o eval/$T/found
  PATH=$ENV2/bin:$PATH truvari bench -b truth_sv.vcf.gz -c eval/$T/all.vcf.gz --includebed in/stvar.bed -o eval/$T/sv \
    --pick multi -r 1000 -C 1000 -s 50 -S 15 --sizemax 100000 -p 0.0 -P 0.3 -O 0.0 --passonly
  touch eval/$T.ok; }
puan(){ export -f puan1; export ENV2
  for a in $ARMS; do for c in $COVS; do echo ${a}${c}x; done; done \
   | xargs -P 2 -I{} bash -c 'set -euo pipefail; puan1 {}'
  $ENV2/bin/python $KOD/rapor.py $W; }

"$1"

# HG002 tam otozom: PanGenie ile SNP, indel, SV

## 1. Bir kez: ikinci ortam (giriş düğümünde)
    conda create -p /arf/scratch/$USER/envs/truvari -c conda-forge -c bioconda truvari python-pptx matplotlib

## 2. Dosyaları TRUBA'ya atın (pipeline.sh, gonder.sh, rapor.py aynı klasörde)
kisalt.py'nin yerini gösterin:
    export KISALT=/tam/yol/kisalt.py

## 3. Önce deneme (yalnız chr20)
    CHRS=chr20 W=/arf/scratch/$USER/deneme_chr20 bash gonder.sh

## 4. Deneme bitince tam genom
    bash gonder.sh

İzleme: squeue -u $USER ; günlükler $W/log içinde.
Bir iş yarıda kalırsa günlüğe bakın, sonra aynı komutu tekrar verin: biten parçalar atlanır.
(Önceki zincirden bekleyen iş varsa önce scancel ile iptal edin.)

## Çıktılar ($W/results)
sonuc.csv, grafikler, HG002_pangenie_wg.pptx, sv_smvar_eksik.txt

## Kontrol edin
- sv_smvar_eksik.txt: simülasyona girmeyen truth SV sayısı. Büyükse nd ve d kollarının SV recall'u yapay düşük çıkar.
- reads tablosu: gerçek okumalar 10x'e ulaştı mı?
- k-mer slaytı yoksa PanGenie histogram dosyasının adı farklıdır (ls $W/pg).

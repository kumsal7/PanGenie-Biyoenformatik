#!/usr/bin/env python3
"""FASTQ okumalarini antik DNA parca uzunlugu dagilimina gore kisaltir.
Kullanim: samtools fastq ... | python3 kisalt.py sizefreq.size.gz > kisa.fq
Dagilim dosyasi: 1. sutun uzunluk, 2. sutun siklik (yoksa her satir 1 gozlem)
Her okumanin bas (5') ucu tutulur; okuma cekilen uzunluktan kisaysa degismez.
"""
import sys, gzip, random, bisect, itertools

def yukle(yol):
    ac = gzip.open if yol.endswith('.gz') else open
    uz, ag = [], []
    with ac(yol, 'rt') as f:
        for s in f:
            p = s.split()
            if not p:
                continue
            try:
                L = int(float(p[0]))
                w = float(p[1]) if len(p) > 1 else 1.0
            except ValueError:
                continue
            if L > 0 and w > 0:
                uz.append(L)
                ag.append(w)
    if not uz:
        sys.exit("HATA: dagilim dosyasinda gecerli satir yok")
    return uz, ag

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    if not args:
        sys.exit("Kullanim: kisalt.py dagilim.size.gz [--ozet]")
    uz, ag = yukle(args[0])
    toplam = sum(ag)
    ort = sum(u * a for u, a in zip(uz, ag)) / toplam
    print("dagilim: %d uzunluk, min %d, maks %d, ortalama %.1f"
          % (len(uz), min(uz), max(uz), ort), file=sys.stderr)
    if '--ozet' in sys.argv:
        return
    cum = list(itertools.accumulate(ag))
    rng = random.Random(11)
    out = sys.stdout
    n = 0
    baz = 0
    for a in sys.stdin:
        try:
            b = next(sys.stdin).rstrip('\n')
            c = next(sys.stdin)
            d = next(sys.stdin).rstrip('\n')
        except StopIteration:
            sys.exit("HATA: FASTQ dosyasi yarim kalmis")
        if not a.startswith('@'):
            sys.exit("HATA: FASTQ bicimi bozuk: " + a[:40])
        L = uz[bisect.bisect_right(cum, rng.random() * toplam)]
        if L < len(b):
            b = b[:L]
            d = d[:L]
        out.write(a + b + "\n" + c + d + "\n")
        n += 1
        baz += len(b)
    print("kisaltilan okuma: %d, ortalama uzunluk %.1f" % (n, baz / max(n, 1)),
          file=sys.stderr)

main()

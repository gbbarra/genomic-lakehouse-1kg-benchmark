"""Portão do cache frio (emenda 2): pré-leitura única de joints e Parquets, depois fria/quente/fria em N1000.bcf, N1000.vcf.gz e 1.000 Parquets. Sai 1 se reprovar."""
import os, sys, time
sys.path.insert(0, os.environ["RAIZ"])
from scripts import pipeline_noite as P
from scripts.v3_util import avaliar_cache
arqs = sorted(P.JOINT_VCF.glob("*")) + sorted(P.JOINT_BCF.glob("*")) + sorted(P.LH_NOVO.glob("*.parquet"))
t = time.perf_counter(); tot = 0
for a in arqs:
    with open(a, "rb", buffering=0) as f:
        while (b := f.read(8 << 20)): tot += len(b)
P.esfriar(arqs)
print(f"pré-leitura: {len(arqs)} arquivos, {tot/1e9:.1f} GB em {time.perf_counter()-t:.0f}s")
def vaz(ps):
    t = time.perf_counter(); n = 0
    for p in ps:
        with open(p, "rb", buffering=0) as f:
            while (b := f.read(8 << 20)): n += len(b)
    return n / 1e6 / (time.perf_counter() - t)
grupos = {"N1000.bcf": [P.JOINT_BCF/"N1000.bcf"], "N1000.vcf.gz": [P.JOINT_VCF/"N1000.vcf.gz"],
          "1000 Parquets": sorted(P.LH_NOVO.glob("*.parquet"))[:1000]}
ok_all = True
for nome, ps in grupos.items():
    P.esfriar(ps); f1 = vaz(ps); q = vaz(ps); P.esfriar(ps); f2 = vaz(ps)
    ok, msg = avaliar_cache(f1, q, f2); ok_all &= ok
    print(f"{nome}: frio {f1:.0f} | quente {q:.0f} | frio de novo {f2:.0f} MB/s -> {'APROVADO' if ok else 'REPROVADO'} ({msg})")
sys.exit(0 if ok_all else 1)

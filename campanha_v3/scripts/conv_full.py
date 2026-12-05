#!/usr/bin/env python
"""Converte 1 VCF.gz per-sample para Parquet preservando TODOS os campos INFO+FORMAT.
Mede tamanho e tempo, para estimar a viabilidade da reconversao das 3.202 amostras.
Escreve SOMENTE no disco interno. Nao toca no SSD.
"""
import subprocess, sys, time, os, gzip
import pyarrow as pa, pyarrow.parquet as pq

VCF = sys.argv[1]
OUT = sys.argv[2]
COMPRESSION = sys.argv[3] if len(sys.argv) > 3 else "zstd"
LEVEL = int(sys.argv[4]) if len(sys.argv) > 4 else 3


def header_fields(vcf):
    """Le o header e devolve (info_ids, format_ids) com o Type/Number de cada."""
    h = subprocess.run(["bcftools", "view", "-h", vcf], capture_output=True, text=True).stdout
    info, fmt = [], []
    for line in h.splitlines():
        for tag, acc in (("##INFO=<", info), ("##FORMAT=<", fmt)):
            if line.startswith(tag):
                body = line[len(tag):].rstrip(">")
                d = {}
                for part in body.split(","):
                    if "=" in part:
                        k, v = part.split("=", 1)
                        d[k.strip()] = v.strip()
                    if len(d) >= 3:
                        break
                if "ID" in d:
                    acc.append((d["ID"], d.get("Type", "String"), d.get("Number", "1")))
    return info, fmt


info, fmt = header_fields(VCF)
# GT entra sempre; e tratado a parte pelo bcftools (%GT)
fmt_ids = [f for f in fmt if f[0] != "GT"]

cols = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"]
expr = ["%CHROM", "%POS", "%ID", "%REF", "%ALT", "%QUAL", "%FILTER"]
for iid, ityp, inum in info:
    cols.append(f"INFO_{iid}")
    expr.append(f"%INFO/{iid}")
cols.append("GT")
expr.append("[%GT]")
for fid, ftyp, fnum in fmt_ids:
    cols.append(f"FMT_{fid}")
    expr.append(f"[%{fid}]")

fstr = "\t".join(expr) + "\n"

t0 = time.time()
p = subprocess.run(["bcftools", "query", "-f", fstr, VCF], capture_output=True, text=True)
t_query = time.time() - t0
if p.returncode != 0:
    print("ERRO bcftools query:", p.stderr[:600], file=sys.stderr)
    sys.exit(1)

t1 = time.time()
data = [[] for _ in cols]
nrow = 0
for line in p.stdout.rstrip("\n").split("\n"):
    if not line:
        continue
    parts = line.split("\t")
    if len(parts) != len(cols):
        parts = (parts + ["."] * len(cols))[: len(cols)]
    for i, v in enumerate(parts):
        data[i].append(None if v in (".", "") else v)
    nrow += 1

# tipagem: tenta numerico onde o header declara Integer/Float e o campo e escalar
types = {}
for (iid, ityp, inum) in info:
    types[f"INFO_{iid}"] = (ityp, inum)
for (fid, ftyp, fnum) in fmt_ids:
    types[f"FMT_{fid}"] = (ftyp, fnum)
types.update({"POS": ("Integer", "1"), "QUAL": ("Float", "1")})

arrays, kinds = [], []
for name, vals in zip(cols, data):
    typ, num = types.get(name, ("String", "1"))
    arr = None
    if typ in ("Integer", "Float") and num == "1":
        try:
            if typ == "Integer":
                arr = pa.array([int(v) if v is not None else None for v in vals], type=pa.int32())
            else:
                arr = pa.array([float(v) if v is not None else None for v in vals], type=pa.float32())
        except (ValueError, TypeError, pa.ArrowInvalid):
            arr = None
    if arr is None:
        arr = pa.array(vals, type=pa.string())
    arrays.append(arr)
    kinds.append(str(arr.type))

tbl = pa.Table.from_arrays(arrays, names=cols)
t_build = time.time() - t1

t2 = time.time()
pq.write_table(tbl, OUT, compression=COMPRESSION, compression_level=LEVEL,
               row_group_size=128 * 1024, use_dictionary=True)
t_write = time.time() - t2

sz = os.path.getsize(OUT)
print(f"variantes           : {nrow}")
print(f"colunas no Parquet  : {len(cols)}  (7 core + {len(info)} INFO + 1 GT + {len(fmt_ids)} FORMAT)")
print(f"tempo query bcftools: {t_query:.2f}s")
print(f"tempo build tabela  : {t_build:.2f}s")
print(f"tempo write parquet : {t_write:.2f}s")
print(f"TEMPO TOTAL         : {t_query + t_build + t_write:.2f}s")
print(f"TAMANHO ({COMPRESSION}-{LEVEL}) : {sz/1e6:.3f} MB")

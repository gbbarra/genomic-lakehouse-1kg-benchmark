#!/usr/bin/env python
"""v2: conversao OTIMIZADA. Campos multi-valor viram list<int/float> nativos em vez de string,
que e o que um lakehouse de verdade faria. Mede o limite inferior realista do tamanho.
Escreve SOMENTE no disco interno.
"""
import subprocess, sys, time, os
import pyarrow as pa, pyarrow.parquet as pq

VCF, OUT = sys.argv[1], sys.argv[2]
LEVEL = int(sys.argv[3]) if len(sys.argv) > 3 else 3
DROP_EMPTY = "--drop-empty" in sys.argv


def header_fields(vcf):
    h = subprocess.run(["bcftools", "view", "-h", vcf], capture_output=True, text=True).stdout
    info, fmt = [], []
    for line in h.splitlines():
        for tag, acc in (("##INFO=<", info), ("##FORMAT=<", fmt)):
            if line.startswith(tag):
                body = line[len(tag):].rstrip(">")
                d = {}
                depth = 0
                cur = ""
                parts = []
                for ch in body:  # split respeitando aspas
                    if ch == '"':
                        depth ^= 1
                    if ch == "," and not depth:
                        parts.append(cur); cur = ""
                    else:
                        cur += ch
                parts.append(cur)
                for part in parts:
                    if "=" in part:
                        k, v = part.split("=", 1)
                        d.setdefault(k.strip(), v.strip())
                if "ID" in d:
                    acc.append((d["ID"], d.get("Type", "String"), d.get("Number", "1")))
    return info, fmt


info, fmt = header_fields(VCF)
fmt_ids = [f for f in fmt if f[0] != "GT"]

cols, expr, meta = [], [], {}
for n, e, t, num in (("CHROM", "%CHROM", "String", "1"), ("POS", "%POS", "Integer", "1"),
                     ("ID", "%ID", "String", "1"), ("REF", "%REF", "String", "1"),
                     ("ALT", "%ALT", "String", "1"), ("QUAL", "%QUAL", "Float", "1"),
                     ("FILTER", "%FILTER", "String", "1")):
    cols.append(n); expr.append(e); meta[n] = (t, num)
for iid, ityp, inum in info:
    cols.append(f"INFO_{iid}"); expr.append(f"%INFO/{iid}"); meta[f"INFO_{iid}"] = (ityp, inum)
cols.append("GT"); expr.append("[%GT]"); meta["GT"] = ("String", "1")
for fid, ftyp, fnum in fmt_ids:
    cols.append(f"FMT_{fid}"); expr.append(f"[%{fid}]"); meta[f"FMT_{fid}"] = (ftyp, fnum)

t0 = time.time()
p = subprocess.run(["bcftools", "query", "-f", "\t".join(expr) + "\n", VCF],
                   capture_output=True, text=True)
t_query = time.time() - t0
if p.returncode != 0:
    print("ERRO:", p.stderr[:400], file=sys.stderr); sys.exit(1)

t1 = time.time()
raw = [[] for _ in cols]
nrow = 0
for line in p.stdout.rstrip("\n").split("\n"):
    if not line:
        continue
    parts = line.split("\t")
    if len(parts) != len(cols):
        parts = (parts + ["."] * len(cols))[: len(cols)]
    for i, v in enumerate(parts):
        raw[i].append(v)
    nrow += 1

arrays, names, dropped = [], [], []
for name, vals in zip(cols, raw):
    typ, num = meta[name]
    nonnull = sum(1 for v in vals if v not in (".", "", None))
    if DROP_EMPTY and nonnull == 0:
        dropped.append(name); continue
    multi = num not in ("1", "0", ".") or any("," in (v or "") for v in vals[:500])
    arr = None
    try:
        if typ == "Flag":
            arr = pa.array([v not in (".", "", "0", None) for v in vals], type=pa.bool_())
        elif typ in ("Integer", "Float"):
            cast = int if typ == "Integer" else float
            pt = pa.int32() if typ == "Integer" else pa.float32()
            if multi:
                out = []
                for v in vals:
                    if v in (".", "", None):
                        out.append(None)
                    else:
                        try:
                            out.append([None if x == "." else cast(x) for x in v.split(",")])
                        except ValueError:
                            out.append(None)
                arr = pa.array(out, type=pa.list_(pt))
            else:
                arr = pa.array([None if v in (".", "", None) else cast(v) for v in vals], type=pt)
    except (ValueError, TypeError, pa.ArrowInvalid, OverflowError):
        arr = None
    if arr is None:
        arr = pa.array([None if v in (".", "") else v for v in vals], type=pa.string())
    arrays.append(arr); names.append(name)

tbl = pa.Table.from_arrays(arrays, names=names)
t_build = time.time() - t1

t2 = time.time()
pq.write_table(tbl, OUT, compression="zstd", compression_level=LEVEL,
               row_group_size=128 * 1024, use_dictionary=True)
t_write = time.time() - t2

sz = os.path.getsize(OUT)
print(f"variantes        : {nrow}")
print(f"colunas gravadas : {len(names)}" + (f"  (descartadas {len(dropped)} vazias: {','.join(dropped[:6])}...)" if dropped else ""))
print(f"tempo total      : {t_query + t_build + t_write:.2f}s")
print(f"TAMANHO (zstd-{LEVEL}): {sz/1e6:.3f} MB")

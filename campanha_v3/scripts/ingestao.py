#!/usr/bin/env python
"""Curva de ingestão incremental — quanto custa acrescentar amostras à coorte.

DESFECHO: tempo para levar a base de N para N+25 amostras, em cada representação.

Quatro medições por passo, porque há duas escolhas em jogo e ambas mudam o número:

  Lado columnar
    (a) CONVERSÃO   — converte os 25 VCFs em Parquet. Ambos os lados partem do mesmo
                      artefato de entrada. É a comparação simétrica e o resultado
                      PRINCIPAL (decisão do autor, 2026-08-07).
    (b) DEPÓSITO    — copia 25 Parquets já produzidos. Assume um pipeline primário que
                      emite Parquet nativamente; cenário real, mas o lado VCF não recebe
                      tratamento equivalente. Resultado SECUNDÁRIO.

  Lado VCF
    (1) RE-MERGE    — relê os N+25 VCFs per-sample e reconstrói o joint do zero.
    (2) CASCADE     — mescla o joint existente com o lote novo. É o que um laboratório
                      competente faz, e portanto a comparação honesta.

A campanha anterior mediu (b) contra (1) e publicou o fator resultante. É a combinação
que mais favorece o lado columnar: compara depositar arquivo pronto contra reconstruir
tudo. Medir as quatro células torna explícito quanto de cada fator vem da topologia de
armazenamento e quanto vem da estratégia de atualização escolhida.

O argumento estrutural independe da escolha: o custo do Parquet é constante por lote,
porque escreve 25 arquivos e nada mais; o do joint cresce com N, porque mesmo o cascade
reescreve o arquivo inteiro a cada lote.
"""
from __future__ import annotations

import csv
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

RAIZ = Path(os.environ.get("RAIZ", "/home/genomica/strobe_v2"))   # v3: por ambiente
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from scripts import pipeline_noite as P  # noqa: E402

SAIDA = RAIZ / "resultados"
TRAB = RAIZ / "tmp_ingestao"          # joints intermediários, removidos à medida que avançam
LAKE_A = TRAB / "lake_conversao"      # variante (a)
LAKE_B = TRAB / "lake_deposito"       # variante (b)
LOTE = int(os.environ.get("LOTE", "25"))
N_FINAL = int(os.environ.get("N_FINAL", "1000"))
# v3: MESMO ORÇAMENTO DE NÚCLEOS nos dois lados. A v2 dava --threads 4 ao bcftools e
# convertia em série; aqui o merge recebe --threads 16 e a conversão do lote roda em 16
# processos paralelos (converter 25 arquivos independentes é trivialmente paralelizável).
THREADS_BCF = int(os.environ.get("THREADS_BCF", "16"))
PROCS_CONV = int(os.environ.get("PROCS_CONV", str(THREADS_BCF)))
CAMPANHA = os.environ.get("CAMPANHA", datetime.now().strftime("%Y%m%d_%H%M"))


# --------------------------------------------------------------- funções puras
def plano_passos(n_final: int, lote: int) -> list[tuple[int, int]]:
    """Passos (de, para) da curva. O último passo é truncado se não couber inteiro.

    Passos de tamanho desigual tornariam os tempos não comparáveis entre si, então o
    resto é reportado como um passo próprio, com seu n_added registrado.
    """
    if lote <= 0:
        raise ValueError("o tamanho do lote tem de ser positivo")
    if n_final <= 0:
        raise ValueError("o tamanho final tem de ser positivo")
    passos, atual = [], 0
    while atual < n_final:
        prox = min(atual + lote, n_final)
        passos.append((atual, prox))
        atual = prox
    return passos


def joints_removiveis(passos_feitos: list[int], manter: int = 2) -> list[int]:
    """Quais joints intermediários já podem ser apagados.

    O cascade precisa do joint do passo anterior, então se mantêm os `manter` mais
    recentes. Sem esta poda, a curva até N=1.000 acumularia dezenas de GB de arquivos
    que não serão lidos de novo.
    """
    if manter < 1:
        raise ValueError("é preciso manter ao menos um joint para o cascade")
    return sorted(passos_feitos)[:-manter] if len(passos_feitos) > manter else []


# Bloco vazio de fim de arquivo BGZF, 28 bytes, definido na especificação do formato.
# Todo BGZF completo termina com ele; um arquivo interrompido no meio da escrita, não.
EOF_BGZF = bytes([
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00,
    0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00,
])


def joint_integro(caminho) -> bool:
    """O arquivo BGZF terminou de ser escrito?

    ⚠️ VERIFICAR A EXISTÊNCIA NÃO BASTA, e verificar o cabeçalho também não.
    Um `bcftools merge` encerrado por falta de memória deixa um arquivo com cabeçalho
    perfeitamente legível — `bcftools query -l` lista as 900 amostras sem reclamar —
    e conteúdo truncado. Aceitá-lo numa retomada produziria medições sobre dados
    incompletos, sem qualquer sinal de erro. Foi o que aconteceu em 2026-08-08:
    o processo morreu com 0,69 GB de um arquivo que deveria ter ~1,7 GB.

    O que distingue os dois é o bloco vazio de fim de arquivo, que o BGZF exige e que
    só é escrito quando a serialização conclui.
    """
    caminho = Path(caminho)
    try:
        if caminho.stat().st_size < len(EOF_BGZF):
            return False
        with caminho.open("rb") as f:
            f.seek(-len(EOF_BGZF), os.SEEK_END)
            return f.read(len(EOF_BGZF)) == EOF_BGZF
    except OSError:
        return False


def passos_pendentes(caminho_csv, n_final: int, lote: int) -> list[tuple[int, int]]:
    """Passos que ainda faltam, dado o que já foi gravado.

    Toma o MAIOR `n_para` já registrado, e não o da última linha: a ordem das linhas
    não deve determinar o ponto de retomada. Linhas sem `n_para` — resquício de
    interrupção no meio da escrita — não contam como passo concluído.
    """
    caminho_csv = Path(caminho_csv)
    alcancado = 0
    if caminho_csv.exists():
        with caminho_csv.open() as f:
            for r in csv.DictReader(f):
                try:
                    alcancado = max(alcancado, int(r["n_para"]))
                except (ValueError, TypeError, KeyError):
                    continue
    return [(a, b) for a, b in plano_passos(n_final, lote) if a >= alcancado]


def taxa_por_amostra(segundos: float, n_amostras: int) -> float:
    """Custo por amostra do lote. Torna passos de tamanho distinto comparáveis."""
    if n_amostras <= 0:
        raise ValueError("o lote não pode ser vazio")
    return segundos / n_amostras


# --------------------------------------------------------------- execução
def log(msg, nivel="INFO"):
    linha = f"[{datetime.now():%Y-%m-%d %H:%M:%S}] [{nivel}] {msg}"
    print(linha, flush=True)
    with open(RAIZ / "logs" / "ingestao.log", "a") as f:
        f.write(linha + "\n")


def _seguro(p: Path):
    p = Path(p).resolve()
    if not str(p).startswith(str(RAIZ)):
        raise RuntimeError(f"BLOQUEADO: escrita fora de {RAIZ}: {p}")


def cronometrar(fn):
    """(tempo de relógio, sucesso, CPU dos processos filhos em segundos).

    v3: a CPU vem de getrusage(RUSAGE_CHILDREN) — soma usuário + sistema de todos os
    processos lançados e esperados durante o passo (bcftools, conversores). O relógio é
    o contador monotônico, imune aos saltos do relógio do WSL.
    """
    import resource
    P.matar_orfaos()
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    t0 = time.perf_counter()
    ok = fn()
    dt = time.perf_counter() - t0
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime)
    return dt, ok, cpu


def sh(cmd: str) -> bool:
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd],
                       capture_output=True, text=True, start_new_session=True)
    if r.returncode != 0:
        log(f"  comando falhou (rc={r.returncode}): {r.stderr.strip()[:200]}", "ERRO")
    return r.returncode == 0


def semear(ids, alcancado: int):
    """Reconstrói o estado necessário para retomar a curva em `alcancado`.

    O diretório de trabalho foi removido após a interrupção de 2026-08-07 e o cascade
    precisa do *joint* do passo anterior para continuar. Três providências:

    1. Os dois lakehouses são semeados por cópia a partir de `parquet_full`. O conteúdo
       é idêntico ao que a conversão produziria — é a mesma conversão, já executada —
       e a MEDIÇÃO dos passos novos não é afetada, pois o que se cronometra é converter
       as 25 amostras seguintes, não as anteriores.
    2. O *joint* âncora é reconstruído por um único `merge` das `alcancado` amostras.
       O original veio de uma cadeia de cascades sucessivos; o conteúdo e a ordem das
       amostras são os mesmos (os lotes seguem a ordem da lista), mas os arquivos podem
       não ser byte-idênticos por diferenças de blocagem da compressão.
    3. O tempo desta reconstrução NÃO é medido nem gravado: é preparação, não medição.
    """
    log(f"semeando estado para retomar em N={alcancado}")
    for lake, rot in ((LAKE_A, "conversão"), (LAKE_B, "depósito")):
        ja = len(list(lake.glob("*.parquet")))
        if ja >= alcancado:
            log(f"  lake de {rot}: {ja} parquets, suficiente")
            continue
        for sid in ids[:alcancado]:
            alvo = lake / f"{sid}.parquet"
            if not alvo.exists():
                shutil.copy2(P.LH_NOVO / f"{sid}.parquet", alvo)
        log(f"  lake de {rot}: semeado com {alcancado} parquets")

    ancora = TRAB / f"cascade_N{alcancado}.vcf.gz"
    if joint_integro(ancora):
        log(f"  joint âncora já existe e está íntegro: {ancora.name}")
        return
    if ancora.exists():
        log(f"  âncora existente está TRUNCADA ({ancora.stat().st_size/1e9:.2f} GB) — "
            f"descartada e refeita", "AVISO")
        _seguro(ancora)
        ancora.unlink()
        idx = Path(str(ancora) + ".tbi")
        if idx.exists():
            idx.unlink()

    # ⚠️ RECONSTRUÇÃO POR CASCADE, NÃO POR MERGE ÚNICO.
    #
    # A primeira tentativa mesclou os 900 arquivos de uma vez — o caminho "re-merge".
    # O bcftools chegou a 7,07 GB residentes e foi encerrado pelo sistema por falta de
    # memória (2026-08-08 14:43:39), justamente num passo que nem é medido. O custo de
    # memória do merge cresce com o NÚMERO DE ENTRADAS abertas simultaneamente.
    #
    # O cascade mescla duas entradas por vez: memória baixa e constante. É mais lento em
    # relógio, mas reproduz exatamente como a âncora original foi construída — o que
    # elimina de quebra a ressalva de fidelidade que a reconstrução por merge único tinha.
    log(f"  reconstruindo âncora por cascade em lotes de {LOTE} (não medido, memória baixa)")
    t0 = time.perf_counter()
    acum = None
    for de in range(0, alcancado, LOTE):
        ate = min(de + LOTE, alcancado)
        lote_ids = ids[de:ate]
        lst = TRAB / f"anc_lista_{ate}.txt"
        peca = TRAB / f"anc_lote_{ate}.vcf.gz"
        prox = TRAB / f"anc_acum_{ate}.vcf.gz"
        for p in (lst, peca, prox):
            _seguro(p)
        lst.write_text("\n".join(str(P.VCF_DIR / f"{s}.exome.vcf.gz")
                                 for s in lote_ids) + "\n")
        if not sh(f"bcftools merge -l {lst} -O z -o {peca} --threads {THREADS_BCF} 2>/dev/null "
                  f"&& bcftools index -t -f {peca} 2>/dev/null"):
            raise RuntimeError(f"falha ao montar o lote {de}-{ate} da âncora")
        if acum is None:
            ok = sh(f"cp {peca} {prox} && cp {peca}.tbi {prox}.tbi")
        else:
            ok = sh(f"bcftools merge {acum} {peca} -O z -o {prox} --threads {THREADS_BCF} "
                    f"2>/dev/null && bcftools index -t -f {prox} 2>/dev/null")
        if not ok or not joint_integro(prox):
            raise RuntimeError(f"falha ou truncamento ao acumular até {ate}")
        for p in (lst, peca, Path(str(peca) + ".tbi")):
            p.unlink(missing_ok=True)
        if acum is not None:
            acum.unlink(missing_ok=True)
            Path(str(acum) + ".tbi").unlink(missing_ok=True)
        acum = prox
        if ate % 250 == 0 or ate == alcancado:
            log(f"    acumulado até {ate} ({time.perf_counter()-t0:.0f}s)")
    acum.rename(ancora)
    Path(str(acum) + ".tbi").rename(Path(str(ancora) + ".tbi"))
    if not joint_integro(ancora):
        raise RuntimeError("âncora final não passou na verificação de integridade")
    log(f"  âncora reconstruída em {time.perf_counter()-t0:.0f}s "
        f"({ancora.stat().st_size/1e9:.2f} GB, íntegra)")


def main() -> int:
    ids = P.amostras()
    for d in (TRAB, LAKE_A, LAKE_B, SAIDA, RAIZ / "logs"):
        _seguro(d)
        d.mkdir(parents=True, exist_ok=True)
    passos = passos_pendentes(SAIDA / "ingestao.csv", N_FINAL, LOTE)
    if not passos:
        log(f"curva já completa até N={N_FINAL} — nada a fazer")
        return 0
    if passos[0][0] > 0:
        semear(ids, passos[0][0])

    log("=" * 70)
    log(f"CURVA DE INGESTÃO — até N={N_FINAL} em lotes de {LOTE} ({len(passos)} passos)")
    log(f"campanha={CAMPANHA} · bcftools --threads {THREADS_BCF}")
    log("=" * 70)

    csv_saida = SAIDA / "ingestao.csv"
    _seguro(csv_saida)
    novo = not csv_saida.exists()
    # Numa retomada, o joint âncora entra na contabilidade de poda: sem isso ele
    # nunca seria removido, ficando 1,8 GB órfãos no disco após a curva terminar.
    feitos: list[int] = [passos[0][0]] if passos[0][0] > 0 else []

    with open(csv_saida, "a", newline="") as fh:
        w = csv.writer(fh)
        if novo:
            w.writerow(["campanha", "n_de", "n_para", "n_lote",
                        "parquet_conversao_s", "parquet_deposito_s",
                        "vcfgz_remerge_s", "vcfgz_cascade_s", "bcf_s",
                        "lake_bytes", "joint_vcfgz_bytes", "joint_bcf_bytes",
                        "cpu_conversao_s", "cpu_deposito_s", "cpu_remerge_s",
                        "cpu_cascade_s", "cpu_bcf_s", "threads_bcf", "procs_conv"])

        for n_de, n_para in passos:
            lote_ids = ids[n_de:n_para]
            k = len(lote_ids)
            log(f"passo {n_de} -> {n_para} ({k} amostras)")

            # ---------- (a) conversão a partir do VCF, serial ----------
            def _conv():
                # v3: o lote é convertido em PROCS_CONV processos paralelos
                from concurrent.futures import ThreadPoolExecutor

                def um(sid):
                    vcf = P.VCF_DIR / f"{sid}.exome.vcf.gz"
                    out = LAKE_A / f"{sid}.parquet"
                    r = subprocess.run([P.PY, str(P.CONV), str(vcf), str(out), "3"],
                                       capture_output=True, text=True)
                    return r.returncode == 0
                with ThreadPoolExecutor(max_workers=PROCS_CONV) as ex:
                    return all(ex.map(um, lote_ids))
            t_conv, ok_conv, c_conv = cronometrar(_conv)

            # ---------- (b) depósito de Parquet já pronto ----------
            def _dep():
                for sid in lote_ids:
                    shutil.copy2(P.LH_NOVO / f"{sid}.parquet", LAKE_B / f"{sid}.parquet")
                return True
            t_dep, _, c_dep = cronometrar(_dep)

            # ---------- (1) re-merge completo a partir dos VCFs per-sample ----------
            lista = TRAB / f"lista_{n_para}.txt"
            _seguro(lista)
            lista.write_text("\n".join(str(P.VCF_DIR / f"{s}.exome.vcf.gz")
                                       for s in ids[:n_para]) + "\n")
            gz_re = TRAB / f"remerge_N{n_para}.vcf.gz"
            _seguro(gz_re)
            t_re, ok_re, c_re = cronometrar(lambda: sh(
                f"bcftools merge -l {lista} -O z -o {gz_re} --threads {THREADS_BCF} 2>/dev/null "
                f"&& bcftools index -t -f {gz_re} 2>/dev/null"))

            # ---------- (2) cascade: joint anterior + lote novo ----------
            gz_lote = TRAB / f"lote_{n_para}.vcf.gz"
            gz_casc = TRAB / f"cascade_N{n_para}.vcf.gz"
            gz_ant = TRAB / f"cascade_N{n_de}.vcf.gz"
            for p in (gz_lote, gz_casc):
                _seguro(p)
            lista_lote = TRAB / f"lote_lista_{n_para}.txt"
            _seguro(lista_lote)
            lista_lote.write_text("\n".join(str(P.VCF_DIR / f"{s}.exome.vcf.gz")
                                            for s in lote_ids) + "\n")

            def _cascade():
                # o lote novo vira um joint pequeno, depois mescla com o acumulado
                if k > 1:
                    if not sh(f"bcftools merge -l {lista_lote} -O z -o {gz_lote} "
                              f"--threads {THREADS_BCF} 2>/dev/null "
                              f"&& bcftools index -t -f {gz_lote} 2>/dev/null"):
                        return False
                else:
                    if not sh(f"cp {P.VCF_DIR}/{lote_ids[0]}.exome.vcf.gz {gz_lote} "
                              f"&& bcftools index -t -f {gz_lote} 2>/dev/null"):
                        return False
                if n_de == 0:
                    return sh(f"cp {gz_lote} {gz_casc} && cp {gz_lote}.tbi {gz_casc}.tbi")
                return sh(f"bcftools merge {gz_ant} {gz_lote} -O z -o {gz_casc} "
                          f"--threads {THREADS_BCF} 2>/dev/null "
                          f"&& bcftools index -t -f {gz_casc} 2>/dev/null")
            t_casc, ok_casc, c_casc = cronometrar(_cascade)

            # ---------- BCF derivado ----------
            bcf = TRAB / f"N{n_para}.bcf"
            _seguro(bcf)
            fonte = gz_casc if ok_casc else gz_re
            t_bcf, ok_bcf, c_bcf = cronometrar(lambda: sh(
                f"bcftools view {fonte} -O b -o {bcf} --threads {THREADS_BCF} 2>/dev/null "
                f"&& bcftools index -f {bcf} 2>/dev/null"))

            tam = lambda p: p.stat().st_size if p.exists() else 0  # noqa: E731
            lake_b = sum(f.stat().st_size for f in LAKE_A.glob("*.parquet"))
            w.writerow([CAMPANHA, n_de, n_para, k,
                        f"{t_conv:.3f}" if ok_conv else "",
                        f"{t_dep:.3f}",
                        f"{t_re:.3f}" if ok_re else "",
                        f"{t_casc:.3f}" if ok_casc else "",
                        f"{t_bcf:.3f}" if ok_bcf else "",
                        lake_b, tam(gz_casc), tam(bcf),
                        f"{c_conv:.2f}", f"{c_dep:.2f}", f"{c_re:.2f}",
                        f"{c_casc:.2f}", f"{c_bcf:.2f}", THREADS_BCF, PROCS_CONV])
            fh.flush()
            log(f"  parquet conv {t_conv:6.1f}s | dep {t_dep:5.2f}s || "
                f"vcfgz re-merge {t_re:7.1f}s | cascade {t_casc:7.1f}s | bcf {t_bcf:6.1f}s")

            # ---------- poda: o re-merge não é reutilizado, o cascade precisa de 1 ----------
            for p in (gz_re, Path(str(gz_re) + ".tbi"), gz_lote,
                      Path(str(gz_lote) + ".tbi"), lista, lista_lote, bcf,
                      Path(str(bcf) + ".csi")):
                if p.exists():
                    _seguro(p)
                    p.unlink()
            feitos.append(n_para)
            for velho in joints_removiveis(feitos):
                for p in (TRAB / f"cascade_N{velho}.vcf.gz",
                          TRAB / f"cascade_N{velho}.vcf.gz.tbi"):
                    if p.exists():
                        _seguro(p)
                        p.unlink()

    log(f"CURVA CONCLUÍDA — {len(passos)} passos, saída em {csv_saida}")
    return 0


if __name__ == "__main__":
    rc = main()
    # Emenda 6 (03/12/2026): lotes de 25 em coorte grande, logo depois da curva e antes
    # da latência num núcleo. EMENDA6=0 desliga.
    if rc == 0 and os.environ.get("EMENDA6", "1") == "1":
        from scripts import ingestao_grande
        rc = ingestao_grande.main()
    raise SystemExit(rc)

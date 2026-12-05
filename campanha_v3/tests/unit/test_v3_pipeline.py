"""Testes das mudanças da v3 em scripts/pipeline_noite.py. Escritos antes do código.

- caminhos por variável de ambiente (WSL: nada fixo em /home/genomica nem /run/media);
- orçamento de threads do bcftools (BCF_THREADS);
- CPU medida nas duas pilhas;
- afinidade de CPU (configuração de um núcleo);
- modo de cache quente (controle que substitui a série em outro disco);
- tamanho com e sem índice.
"""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from scripts import pipeline_noite as P
from scripts.v3_util import com_threads_bcftools


# ---------------------------------------------------------------- caminhos
def test_raiz_vem_do_ambiente():
    assert P.RAIZ == Path(os.environ["RAIZ"])


def test_ssd_protegido_vem_do_ambiente():
    assert P.SSD == Path(os.environ["SSD_PATH"])


def test_escrita_no_ssd_configurado_e_bloqueada():
    with pytest.raises(RuntimeError, match="SSD"):
        P._assert_saida_segura(P.SSD / "qualquer.csv")


def test_interpretador_vem_do_ambiente(monkeypatch):
    # PY é lido na importação; o padrão é o python que roda o pipeline
    import sys
    assert P.PY == os.environ.get("PY", sys.executable)


# ---------------------------------------------------------------- threads do bcftools
def test_comando_bcftools_recebe_threads_quando_configurado(monkeypatch):
    monkeypatch.setattr(P, "BCF_THREADS", 16)
    cmd = "bcftools norm -m -any a.vcf.gz -Ou 2>/dev/null | bcftools view -H | wc -l"

    assert P.preparar_cmd_bcftools(cmd) == com_threads_bcftools(cmd, 16)


def test_comando_bcftools_intacto_sem_threads(monkeypatch):
    monkeypatch.setattr(P, "BCF_THREADS", 0)
    cmd = "bcftools view -H a.vcf.gz | wc -l"

    assert P.preparar_cmd_bcftools(cmd) == cmd


# ---------------------------------------------------------------- CPU medida
@pytest.fixture
def raiz_tmp(monkeypatch, tmp_path):
    # a trava de segurança só permite escrita dentro de RAIZ: o teste escreve num RAIZ temporário
    monkeypatch.setattr(P, "RAIZ", tmp_path)
    return tmp_path


def test_medir_comando_recusa_escrever_fora_da_raiz(tmp_path):
    with pytest.raises(RuntimeError, match="BLOQUEADO"):
        P.medir_comando("echo 1", Path("/tmp/fora_da_raiz_v3.txt"), timeout=60)


def test_medir_comando_devolve_contagem_e_cpu(raiz_tmp):
    tmp_path = raiz_tmp
    r = P.medir_comando("echo 5", tmp_path / "t.txt", timeout=60)

    assert (r["rc"], r["saida"]) == (0, "5")
    assert set(r) == {"rc", "saida", "wall_s", "user_s", "sys_s", "maxrss_kb", "cpu_pct",
                      "relogio_saltou"}


def test_medir_comando_tempo_vem_do_relogio_monotonico(raiz_tmp, monkeypatch):
    # O relógio de parede do WSL salta quando é ressincronizado com o Windows (observado:
    # GNU time registrou -68,91 s). O tempo de relógio tem de vir do contador monotônico.
    # Simulamos o salto: o arquivo do time diz 999 s, mas a execução levou ~0,3 s.
    import scripts.pipeline_noite as mod
    original = mod.ler_time
    monkeypatch.setattr(mod, "ler_time",
                        lambda txt: {**original(txt), "wall_s": 999.0})

    r = P.medir_comando("sleep 0.3; echo 1", raiz_tmp / "t.txt", timeout=60)

    assert 0.25 <= r["wall_s"] <= 2.0


def test_medir_comando_registra_salto_do_relogio(raiz_tmp, monkeypatch):
    import scripts.pipeline_noite as mod
    original = mod.ler_time
    monkeypatch.setattr(mod, "ler_time",
                        lambda txt: {**original(txt), "wall_s": 999.0})

    r = P.medir_comando("echo 1", raiz_tmp / "t.txt", timeout=60)

    assert r["relogio_saltou"] is True


def test_medir_comando_registra_falha_do_encadeamento(raiz_tmp):
    tmp_path = raiz_tmp
    r = P.medir_comando("false | echo 3", tmp_path / "t.txt", timeout=60)

    assert r["rc"] == 1   # pipefail: a falha no meio não pode virar resultado válido


def test_medir_comando_ocupado_registra_cpu_proxima_de_um_nucleo(raiz_tmp):
    tmp_path = raiz_tmp
    # laço ocupado de ~1 s num só processo: % de CPU entre 80 e 120
    r = P.medir_comando("timeout 1 sh -c 'while :; do :; done'; echo 0",
                        tmp_path / "t.txt", timeout=60)

    assert 80.0 <= r["cpu_pct"] <= 120.0


def test_medir_duckdb_devolve_resultado_e_cpu():
    import duckdb
    con = duckdb.connect()

    r = P.medir_duckdb(con, "SELECT 42")

    assert r["resultado"] == 42
    assert set(r) == {"resultado", "wall_s", "user_s", "sys_s", "cpu_pct"}


# ---------------------------------------------------------------- afinidade
def test_afinidade_prende_o_processo_ao_nucleo_pedido():
    original = os.sched_getaffinity(0)
    try:
        P.aplicar_afinidade(0)

        assert os.sched_getaffinity(0) == {0}
    finally:
        os.sched_setaffinity(0, original)


def test_afinidade_negativa_nao_altera_nada():
    original = os.sched_getaffinity(0)

    P.aplicar_afinidade(-1)

    assert os.sched_getaffinity(0) == original


# ---------------------------------------------------------------- cache
def test_modo_frio_descarta_o_cache(monkeypatch, tmp_path):
    chamadas = []
    monkeypatch.setattr(P, "CACHE_QUENTE", False)
    monkeypatch.setattr(P, "esfriar", lambda alvos, **kw: chamadas.append(list(alvos)) or 1)

    P.preparar_cache([tmp_path / "a"], "ctx")

    assert chamadas == [[tmp_path / "a"]]


def test_modo_quente_nao_descarta_o_cache(monkeypatch, tmp_path):
    chamadas = []
    monkeypatch.setattr(P, "CACHE_QUENTE", True)
    monkeypatch.setattr(P, "esfriar", lambda alvos, **kw: chamadas.append(list(alvos)) or 1)

    P.preparar_cache([tmp_path / "a"], "ctx")

    assert chamadas == []


# ---------------------------------------------------------------- tamanho com índice
def test_bytes_com_indice_soma_tbi(tmp_path):
    a = tmp_path / "N100.vcf.gz"
    a.write_bytes(b"x" * 100)
    (tmp_path / "N100.vcf.gz.tbi").write_bytes(b"i" * 7)

    assert P.bytes_com_indice(a) == (100, 107)


def test_bytes_com_indice_soma_csi(tmp_path):
    a = tmp_path / "N100.bcf"
    a.write_bytes(b"x" * 50)
    (tmp_path / "N100.bcf.csi").write_bytes(b"i" * 5)

    assert P.bytes_com_indice(a) == (50, 55)


def test_bytes_com_indice_de_arquivo_ausente_e_zero(tmp_path):
    assert P.bytes_com_indice(tmp_path / "nao_existe.bcf") == (0, 0)


# ---------------------------------------------------------------- emenda 1: alelo mínimo nas consultas
QUERIES_DE_ALELO = ("Q1_brca1", "Q2_panel", "Q3_hom_alt", "Q4_carriers", "Q5_singletons",
                    "Q7_pop_join", "Q8_high_vaf", "Q11_pop_freq")


def test_referencia_vem_do_ambiente():
    assert P.REF_FA == Path(os.environ["REF_FA"])


@pytest.mark.parametrize("backend", ["vcfgz", "bcf"])
def test_bcftools_normaliza_com_referencia_nas_consultas_de_alelo(backend):
    cmds = P._cmds_bcftools(100, backend, P.amostras())

    sem_f = [q for q in QUERIES_DE_ALELO if f"norm -m -any -f {P.REF_FA}" not in cmds[q]]

    assert sem_f == []


@pytest.mark.parametrize("q", ["Q6_per_sample", "Q9_sex_check_x", "Q10_idr_baf"])
def test_bcftools_nao_normaliza_consultas_por_amostra(q):
    cmds = P._cmds_bcftools(100, "vcfgz", P.amostras())

    assert "norm" not in cmds[q]


def test_duckdb_conta_uma_vez_o_evento_escrito_de_duas_formas(monkeypatch, tmp_path):
    # amostra A traz a inserção como TG>TGG (REF estendido de um multialélico);
    # amostra B traz a mesma inserção como T>TG. O joint normalizado conta 1 alelo.
    import duckdb
    con = duckdb.connect()
    for nome, ref, alt in (("A", "TG", "T,TGG"), ("B", "T", "TG")):
        gt = "1/2" if nome == "A" else "0/1"
        con.execute(f"COPY (SELECT 'chr1' AS CHROM, 1312198 AS POS, '{ref}' AS REF, "
                    f"'{alt}' AS ALT, '{gt}' AS GT) TO '{tmp_path}/{nome}.parquet' (FORMAT parquet)")
    monkeypatch.setattr(P, "LH_NOVO", tmp_path)
    q4 = dict(P._queries_duckdb(["A", "B"]))["Q4_carriers"]

    n = con.execute(q4(2)).fetchone()[0]

    # alelos mínimos: (TG,T) da amostra A e (T,TG) das duas -> 2 alelos distintos
    assert n == 2


# ---------------------------------------------------------------- emenda 1b: alelo repetido no joint
# O merge guarda às vezes duas representações no mesmo ponto (chr11:108280980 em N=100:
# T>TA,A e T>A). Depois de `norm -m -any -f`, o alelo T>A sai em DOIS registros, com
# portadores diferentes. Contar linhas conta o alelo duas vezes, e um singleton aparente
# pode ter dois portadores. Todas as consultas de alelo contam alelos DISTINTOS; só Q5
# reúne os registros (`norm -m +any`), porque a junção apaga o AD de referência (Q8).
@pytest.mark.parametrize("backend", ["vcfgz", "bcf"])
def test_bcftools_conta_alelos_distintos_nas_consultas_de_alelo(backend):
    cmds = P._cmds_bcftools(100, backend, P.amostras())

    por_linha = [q for q in QUERIES_DE_ALELO if P.CONTA_ALELOS not in cmds[q] or "wc -l" in cmds[q]]

    assert por_linha == []


@pytest.mark.parametrize("backend", ["vcfgz", "bcf"])
def test_bcftools_reune_registros_so_em_q5(backend):
    cmds = P._cmds_bcftools(100, backend, P.amostras())

    com_juncao = sorted(q for q in cmds if "norm -m +any" in cmds[q])

    assert com_juncao == ["Q5_singletons"]


VCF_DUP = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=40>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t10\t.\tT\tTA,A\t.\t.\t.\tGT\t0/1\t0/0\t0/2
chr1\t10\t.\tT\tA\t.\t.\t.\tGT\t0/0\t0/1\t0/0
chr1\t20\t.\tG\tC\t.\t.\t.\tGT\t0/1\t0/0\t0/0
"""


def _rodar_cadeia(tmp_path, filtro, juntar=False):
    import subprocess
    seq = "ACGTACGTATACGTACGTAGACGTACGTACGTACGTACGT"
    (tmp_path / "ref.fa").write_text(">chr1\n" + seq + "\n")
    (tmp_path / "ref.fa.fai").write_text(f"chr1\t{len(seq)}\t6\t{len(seq)}\t{len(seq)+1}\n")
    (tmp_path / "j.vcf").write_text(VCF_DUP)
    cadeia = P.cadeia_norm(str(tmp_path / "j.vcf"), ref=tmp_path / "ref.fa", juntar=juntar)
    cmd = f"{cadeia} | bcftools view -H -G -i '{filtro}' | {P.CONTA_ALELOS}"
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return int(r.stdout)


def test_cadeia_norm_conta_uma_vez_o_alelo_repetido(tmp_path):
    # carregados: T>TA (A), T>A (C no 1o registro, B no 2o), G>C (A) -> 3 alelos, não 4 linhas
    assert _rodar_cadeia(tmp_path, 'N_PASS(GT="alt")>=1') == 3


def test_cadeia_norm_nao_toma_alelo_de_dois_portadores_por_singleton(tmp_path):
    # T>A tem dois portadores (B e C) em registros diferentes: não é singleton.
    # Singletons: T>TA (A) e G>C (A) -> 2, não 4
    assert _rodar_cadeia(tmp_path, 'N_PASS(GT="alt")=1', juntar=True) == 2


def test_contar_distintos_sem_juncao_ainda_erra_singleton(tmp_path):
    # documenta por que Q5 precisa da junção: sem ela, T>A conta como singleton (via C)
    assert _rodar_cadeia(tmp_path, 'N_PASS(GT="alt")=1', juntar=False) == 3


def test_cadeia_norm_devolve_alelos_na_forma_minima_depois_da_juncao(tmp_path):
    # Duas deleções no mesmo ponto: `norm -m +any` as reúne em ACG>A,AG; sem `-f` no
    # último passo, a decomposição devolve GAAAAAA>GA em vez de GAAAAA>G (Q8, N=100).
    import subprocess
    seq = "ACGTACGTATACGTACGTAGACGTACGTACGTACGTACGT"
    (tmp_path / "ref.fa").write_text(">chr1\n" + seq + "\n")
    (tmp_path / "ref.fa.fai").write_text(f"chr1\t{len(seq)}\t6\t{len(seq)}\t{len(seq)+1}\n")
    (tmp_path / "j.vcf").write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=40>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
        "chr1\t1\t.\tACG\tA\t.\t.\t.\tGT\t0/1\t0/0\n"
        "chr1\t1\t.\tAC\tA\t.\t.\t.\tGT\t0/0\t0/1\n")
    cmd = (f"{P.cadeia_norm(str(tmp_path / 'j.vcf'), ref=tmp_path / 'ref.fa', juntar=True)} | "
           f"bcftools query -f '%POS\\t%REF\\t%ALT\\n'")
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)

    assert r.returncode == 0, r.stderr
    assert set(r.stdout.split("\n")) - {""} == {"1\tACG\tA", "1\tAC\tA"}

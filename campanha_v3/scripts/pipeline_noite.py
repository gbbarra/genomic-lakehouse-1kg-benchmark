#!/usr/bin/env python
"""
PIPELINE NOTURNO — Benchmark STROBE v2
Execução autônoma. Projetado para rodar sem supervisão e ser retomável.

GARANTIAS DE SEGURANÇA (Regras Invioláveis do projeto):
  * NUNCA escreve no SSD. Toda escrita vai para /home/genomica/strobe_v2/.
    Há uma asserção explícita (_assert_saida_segura) em cada gravação.
  * NUNCA apaga nem move dado de entrada nem resultado, em lugar nenhum.
    ÚNICA exceção, adicionada em 2026-08-05: limpar_spill() remove arquivos
    "*.tmp" DENTRO de RAIZ/tmp_duckdb — temporários do próprio motor analítico,
    que ele não limpa quando o processo é encerrado abruptamente e que degradam
    as medições seguintes (ver APRENDIZADOS.md, C5). Protegido pela mesma
    asserção _assert_saida_segura, e restrito ao padrão de nome do motor.
  * Verifica a saúde do SSD antes de cada fase e antes de cada medição cara.
    O SSD já caiu por falha UAS em 2026-08-03; se sumir, o pipeline PARA e
    registra, em vez de gravar lixo ou girar em falso.
  * Checkpoint a cada unidade concluída -> reexecutar retoma de onde parou.

ORDEM DAS FASES: barato e de alto valor primeiro, para que uma interrupção
deixe o máximo de resultado utilizável. O bcftools (gargalo, ~12 h) roda por
RODADA DE REPETIÇÃO, não por escala: assim, uma parada no meio deixa n=1 ou
n=2 completos em TODAS as escalas, em vez de n=3 em algumas e nada em outras.
"""
import csv
import json
import os
import statistics as st
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from scripts.queries import sql_q8_por_alelo, sql_q9, sql_q10  # noqa: E402
from scripts.v3_util import (  # noqa: E402
    com_threads_bcftools, cpu_pct, envolver_time, ler_time, sql_alelo_minimo)

# ------------------------------------------------------------------ caminhos
# v3 (2026-11-30): RAIZ e SSD por variável de ambiente. A campanha v3 roda no WSL2 de
# outra máquina; os padrões continuam os da estação Linux da v2.
RAIZ = Path(os.environ.get("RAIZ", "/home/genomica/strobe_v2"))
SAIDA = RAIZ / "resultados"
LH_NOVO = RAIZ / "parquet_full"          # Parquets reconvertidos (48 campos)
LOGS = RAIZ / "logs"
CKPT = RAIZ / "logs" / "checkpoint.json"   # sufixado em main() por série

SSD = Path(os.environ.get("SSD_PATH", "/run/media/genomica/SSDLPGBB"))
ESPELHO = RAIZ / "espelho_ssd"
# BASE_DADOS aponta para o espelho local (padrão desde 2026-08-05, quando o SSD passou
# a viajar com o autor) ou para o SSD externo. O espelho replica a MESMA estrutura de
# diretórios, verificada byte a byte, e serve tanto para medir sem o SSD conectado
# quanto como backup dos dados da campanha. O padrão é o espelho porque um padrão que
# aponta para mídia removível transforma "esqueci de exportar a variável" em falha.
# 2026-10-16: espelho apagado para liberar 90 GB (era idêntico ao SSD por checksum,
# 11.735 arquivos). O padrão passou a ser o SSD; sem ele conectado, falha na hora com
# mensagem clara, em vez de no meio de uma campanha. Tempos medidos a partir daqui
# leem do SSD via USB, não do NVMe: registrar isso no artigo.
BASE_DADOS = Path(os.environ.get("BASE_DADOS", str(SSD)))
if not (BASE_DADOS / "1kg_3202_benchmark").is_dir():
    raise SystemExit(f"BASE_DADOS ausente: {BASE_DADOS} (o SSD SSDLPGBB está conectado?)")
SUFIXO = os.environ.get("SUFIXO_RESULTADO", "")   # ex.: "_hd" para a série local
# Identificador desta campanha, gravado em TODA linha de resultado. Sem ele, os CSVs
# são append-only e indistinguíveis entre execuções: a mediana do relatório passou a
# ser calculada sobre repetições de campanhas diferentes — uma contaminada por
# concorrência (515,2 s) e uma limpa (325,4 s) da MESMA chave produziram a mediana
# 420,3 s, valor que nunca foi medido, e um speedup publicável de 465,8x contra os
# 360,6x reais. Herdável por variável de ambiente para que uma retomada continue a
# mesma campanha em vez de abrir outra.
CAMPANHA = os.environ.get("CAMPANHA", datetime.now().strftime("%Y%m%d_%H%M"))

# Lista canônica das queries. Serve de denominador nos relatórios de completude, que
# usavam o literal 8 quando já existiam 11 — e por isso declaravam ✅ com um quarto
# das medições faltando.
# Divergências CARACTERIZADAS entre os backends, com o teto medido em 2026-08-06.
# Todas têm a mesma causa raiz — `norm -m -any` sem `-f <fasta>` não realinha indels, de
# modo que o mesmo evento aparece com ancoragens distintas nas duas representações. A
# verificação de 22 alelos divergentes em chr1:1-10Mb encontrou 0 SNV e 22 indels, em 5
# posições, 11 delas num único homopolímero (chr1:1312198).
#
# O teto existe para que a isenção não vire cheque em branco: divergência ACIMA dele
# volta a ser tratada como defeito. Foi uma isenção sem teto — e obsoleta — que deixou a
# Q5 branqueada na campanha anterior depois que sua semântica mudou.
#
# Q8 tem o teto mais alto porque seu conjunto-resposta é ENRIQUECIDO na classe
# problemática: o filtro de fração alélica > 0,9 seleciona preferencialmente indels em
# homopolímero, que são os que têm desequilíbrio alélico por erro de mapeamento.
DIVERGENCIA_CARACTERIZADA = {
    "Q2_panel": 1.0, "Q3_hom_alt": 1.0, "Q4_carriers": 2.5,
    "Q5_singletons": 3.0, "Q7_pop_join": 2.5, "Q8_high_vaf": 9.0,
    "Q11_pop_freq": 1.0,
}

NOMES_QUERIES = ("Q1_brca1", "Q2_panel", "Q3_hom_alt", "Q4_carriers", "Q5_singletons",
                 "Q6_per_sample", "Q7_pop_join", "Q8_high_vaf", "Q9_sex_check_x",
                 "Q10_idr_baf", "Q11_pop_freq")
RAW = BASE_DADOS / "1kg_3202_benchmark"
VCF_DIR = RAW / "dragen_v44_exome"
JOINT_VCF = RAW / "incremental_25" / "joint_vcfgz"
JOINT_BCF = RAW / "incremental_25" / "joint_bcf"
LH_V1 = RAW / "per_sample_exome_parquet_dragen"
SAMPLES = RAW / "samples_3202.txt"
POP = RAW / "populations.tsv"
DISPLACE_FILE = JOINT_BCF / "N3202.bcf"

PY = os.environ.get("PY", sys.executable)
# v3, emenda 1: referência usada pelo `norm -m -any -f` do lado VCF (representação mínima
# do alelo, a mesma que o lado colunar calcula em SQL).
REF_FA = Path(os.environ.get("REF_FA", str(BASE_DADOS / "ref" / "hg38_alt_masked_graph_v2.fa")))
CONV = RAIZ / "scripts" / "conv_full2.py"

# ------------------------------------------------------------------ desenho
ESCALAS = [int(x) for x in os.environ.get("ESCALAS", "100,500,1000,3202").split(",")]
LIMITE_AMOSTRAS = int(os.environ.get("LIMITE_AMOSTRAS", "0"))  # >0 = smoke test
# --------------------------------------------------------------------------
# DESENHO DE REPETIÇÕES — dimensionado pelo RUÍDO MEDIDO, não por convenção.
# CV mediano observado na campanha anterior (N=3.202):
#     bcftools I/O-bound (Q6/vcfgz): 0,19%   | mediana geral bcftools: 0,63%
#     DuckDB:                        4,1-13,2% | mediana: 7,30%  -> 12x mais ruidoso
# Precisão da mediana ~ CV/sqrt(n). Logo: n grande onde o CV é grande e a
# medição é barata; n=3 (piso para haver mediana real e detectar outlier)
# onde a medição custa dezenas de minutos e o CV é <1%.
# EXCEÇÃO: as queries sub-segundo do bcftools (Q1/Q2/Q11) têm CV 5-6,5% —
# dominadas por overhead de processo, não por I/O — e custam ~0. Recebem n=5.
# --------------------------------------------------------------------------
# DECISÃO DO AUTOR (2026-08-05): n=3 UNIFORME em toda a campanha. Um n que varia por
# família de query obriga o texto a qualificar cada número com o seu próprio n e torna a
# dispersão não comparável entre linhas da mesma tabela. O ganho de precisão nas queries
# baratas não compensa a perda de legibilidade do relato.
REPS_DUCKDB = int(os.environ.get("REPS_DUCKDB", "3"))
REPS_BCFTOOLS = int(os.environ.get("REPS_BCFTOOLS", "3"))
REPS_BCFTOOLS_RAPIDAS = int(os.environ.get("REPS_BCFTOOLS_RAPIDAS", "3"))
QUERIES_RAPIDAS_BCF: set[str] = set()   # vazio: n uniforme, sem exceção por query
# permite reexecutar apenas um subconjunto (ex.: QUERIES=Q7_pop_join,Q11_pop_freq)
QUERIES_FILTRO = {q for q in os.environ.get("QUERIES", "").split(",") if q}
NPROC = int(os.environ.get("NPROC", "8"))
MEM = "4GB"
THREADS = int(os.environ.get("THREADS", "0"))   # 0 = default do DuckDB
# v3: orçamento de núcleos do lado VCF (0 = como na v2, sem --threads), núcleo fixo para a
# configuração de um núcleo (-1 = sem afinidade) e modo de cache quente (controle).
BCF_THREADS = int(os.environ.get("BCF_THREADS", "0"))
PIN_CORE = int(os.environ.get("PIN_CORE", "-1"))
CACHE_QUENTE = os.environ.get("CACHE", "frio") == "quente"
# pós-campanha (04/12/2026): remedição de células isoladas e Emenda 8
BACKENDS = tuple(b for b in os.environ.get("BACKENDS", "vcfgz,bcf").split(",") if b)
Q5_CORRIGIDA = os.environ.get("Q5_CORRIGIDA", "") == "1"   # Emenda 8: Q5 sem a junção
Q5_AWK = Path(os.environ.get("Q5_AWK", str(Path.home() / "strobe_v3" / "q5_singletons.awk")))

# --------------------------------------------------------------------------
# VOCABULÁRIO DE GENÓTIPOS
# A campanha v1 usava a lista fixa ('0/1','1/0','0|1','1|0','1/1','1|1'), que
# IGNORA hemizigotos ("1", 747 por amostra, sendo 744 em chrX) e multialélicos
# ("1/2": 340, "0/2": 26, "0/3", "0/5"). O viés é sistemático: o chrX inteiro
# dos indivíduos masculinos sairia da contagem, e a Q9 (sex check) seria
# fundamentalmente inválida.
# Predicado correto: existe algum alelo >= 1 na chamada.
#   captura  0/1 1/1 1 1/2 0/2 2/2 0|1 1|2 ...
#   exclui   0/0 0|0 ./. . 0
# --------------------------------------------------------------------------
GT_NAOREF_SQL = r"regexp_matches(GT, '(^|[/|])[1-9]')"
# mesma regra, qualificada pelo alias da tabela (usada em Q7/Q11, que fazem JOIN)
GT_NAOREF_SQL_V = r"regexp_matches(v.GT, '(^|[/|])[1-9]')"
# homozigoto alternativo: mesmo alelo >=1 dos dois lados (1/1, 2/2, 3|3, ...)
# NB: DuckDB usa RE2 — SEM suporte a backreference. Homozigoto alt é expresso
# comparando os dois alelos após normalizar o separador de fase.
GT_HOMALT_SQL = (
    "split_part(replace(GT,'|','/'),'/',1) = split_part(replace(GT,'|','/'),'/',2) "
    "AND split_part(replace(GT,'|','/'),'/',1) NOT IN ('0','.') "
    "AND (GT LIKE '%/%' OR GT LIKE '%|%')")
# equivalente para awk (Q6 no bcftools)
GT_NAOREF_AWK = r'$2 ~ /(^|[\/|])[1-9]/'
PANEL_BED = RAW / "incremental_25" / "panel_cancer.bed"

# --------------------------------------------------------------------------
# LIMIARES CLÍNICOS — o resultado de Q9 e Q10 é uma CONTAGEM DE AMOSTRAS que
# excedem o limiar, não o número de amostras processadas. A diferença importa:
# contar amostras processadas produz um número insensível ao cálculo, de modo
# que as duas implementações concordam mesmo calculando coisas diferentes — foi
# exatamente o que mascarou os defeitos de Q9 e Q10 até 2026-08-05.
# --------------------------------------------------------------------------
LIMIAR_XY = float(os.environ.get("LIMIAR_XY", "0.2"))    # razão het:hom abaixo => cariótipo XY
LIMIAR_IDR = float(os.environ.get("LIMIAR_IDR", "0.15"))  # IDR da BAF acima => suspeita de contaminação
VAF_ALTA = float(os.environ.get("VAF_ALTA", "0.9"))       # Q8


def _ler_bed(caminho):
    """Lê o BED e converte para coordenadas 1-based inclusivas.

    ⚠️ BED é 0-based SEMIABERTO: a linha "chr17 43044295 43125483" cobre as posições
    1-based 43.044.296 a 43.125.483. O `-R` do bcftools respeita essa convenção; o SQL
    escrito à mão usava `POS BETWEEN 43044295 AND 43125483` e incluía UMA POSIÇÃO A MAIS
    no início de cada um dos cinco genes. Os dois lados respondiam perguntas ligeiramente
    diferentes, e a diferença entrava na contagem sem aparecer em lugar nenhum.

    Derivar as coordenadas do próprio BED elimina a classe inteira de erro: existe uma
    única fonte da verdade, e ela é o arquivo que o bcftools de fato lê.
    """
    regioes = []
    for linha in caminho.read_text().splitlines():
        if not linha.strip() or linha.startswith(("#", "track", "browser")):
            continue
        p = linha.split("\t")
        if len(p) < 3:
            continue
        regioes.append((p[0], int(p[1]) + 1, int(p[2]), p[3] if len(p) > 3 else ""))
    if not regioes:
        raise ValueError(f"BED do painel vazio ou ilegível: {caminho}")
    return regioes


if PANEL_BED.exists():
    _REGIOES = _ler_bed(PANEL_BED)
    PANEL = " OR ".join(f"(CHROM='{c}' AND POS BETWEEN {a} AND {b})" for c, a, b, _ in _REGIOES)
    # Q1 — lookup posicional de gene único. Vem da MESMA fonte que o painel, para que
    # Q1 seja estritamente subconjunto de Q2 (invariante verificada em tempo de execução).
    _brca = [r for r in _REGIOES if r[3].upper() == "BRCA1"] or [_REGIOES[0]]
    BRCA1 = (_brca[0][0], _brca[0][1], _brca[0][2])
    PANEL_BRCA1 = f"(CHROM='{BRCA1[0]}' AND POS BETWEEN {BRCA1[1]} AND {BRCA1[2]})"
else:   # sem o BED não há painel: falha na primeira medição, com mensagem clara
    _REGIOES, PANEL, BRCA1, PANEL_BRCA1 = [], "false", ("chr17", 0, 0), "false"


# ------------------------------------------------------------------ infra
def log(msg, nivel="INFO"):
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    linha = f"[{ts}] [{nivel}] {msg}"
    print(linha, flush=True)
    with open(LOGS / "pipeline_noite.log", "a") as f:
        f.write(linha + "\n")


def _assert_saida_segura(p: Path):
    """Aborta se algum caminho de ESCRITA apontar para o SSD."""
    p = Path(p).resolve()
    if str(p).startswith(str(SSD)):
        raise RuntimeError(f"BLOQUEADO: tentativa de escrita no SSD: {p}")
    if not str(p).startswith(str(RAIZ)):
        raise RuntimeError(f"BLOQUEADO: escrita fora de {RAIZ}: {p}")


def ssd_ok():
    """A base de dados em uso está acessível?

    Valida BASE_DADOS, não o SSD fixo: quando se mede a partir do espelho local,
    o SSD pode estar desconectado sem que isso impeça a medição.
    """
    try:
        return BASE_DADOS.is_dir() and DISPLACE_FILE.exists() and os.access(DISPLACE_FILE, os.R_OK)
    except OSError:
        return False


def exigir_ssd(contexto=""):
    if not ssd_ok():
        log(f"SSD INDISPONÍVEL {contexto} — pipeline interrompido para não gravar lixo. "
            f"Religue o SSD e reexecute: o checkpoint retoma daqui.", "ERRO")
        sys.exit(2)


def ckpt_load():
    if CKPT.exists():
        try:
            return json.loads(CKPT.read_text())
        except json.JSONDecodeError:
            log("checkpoint corrompido; recomeçando do zero", "AVISO")
    return {"feito": []}


def ckpt_save(c):
    _assert_saida_segura(CKPT)
    CKPT.write_text(json.dumps(c, indent=2))


def ja_feito(c, chave):
    return chave in c["feito"]


def marcar(c, chave):
    c["feito"].append(chave)
    ckpt_save(c)


def append_csv(caminho, cabecalho, linhas):
    _assert_saida_segura(caminho)
    novo = not Path(caminho).exists()
    with open(caminho, "a", newline="") as f:
        w = csv.writer(f)
        if novo:
            w.writerow(cabecalho)
        w.writerows(linhas)


# Executáveis que o pipeline lança e que podem sobreviver a uma interrupção.
# Casados por nome EXATO do executável (pgrep -x). Deliberadamente NÃO inclui
# "python": o próprio pipeline é python e se mataria — foi assim que dois shells
# morreram (APRENDIZADOS D4). O agregador da Q10 é python e por isso é casado
# separadamente, pela linha de comando, que é inequívoca.
_EXECUTAVEIS_ORFAOS = ("bcftools", "awk", "gawk", "mawk")
_CMDLINE_ORFA = "q10_idr.py"


def matar_orfaos(contexto=""):
    """Encerra processos remanescentes de execuções anteriores. ANTES DE CADA CONTAGEM.

    Uma medição interrompida deixa o extrator vivo: ele é reparentado ao init e
    continua consumindo memória. Dez desses acumularam 11 GB numa máquina de
    15 GB, esgotando a memória e levando o sistema a encerrar execuções
    legítimas — que foram descartadas como se tivessem defeito próprio. Em outra
    ocasião, cinco extratores concorrentes inflaram os tempos em 3-4x sem que a
    medição acusasse nada: concluía com resultado numérico correto e latência falsa.

    Por isso a limpeza é por CONTAGEM, não por fase: entre a primeira e a última
    repetição de uma fase de 12 h há tempo de sobra para um órfão aparecer.
    """
    mortos = 0
    eu = os.getpid()
    for nome in _EXECUTAVEIS_ORFAOS:
        try:
            r = subprocess.run(["pgrep", "-x", nome], capture_output=True, text=True)
        except OSError:
            continue
        for pid in r.stdout.split():
            if pid.isdigit() and int(pid) != eu:
                subprocess.run(["kill", "-9", pid], capture_output=True)
                mortos += 1
    # O agregador da Q10 é um python: casá-lo por nome mataria o pipeline. A linha
    # de comando "q10_idr.py" só ocorre no processo-alvo — a do pipeline é
    # "pipeline_noite.py" e não contém a substring.
    try:
        r = subprocess.run(["pgrep", "-f", _CMDLINE_ORFA], capture_output=True, text=True)
        for pid in r.stdout.split():
            if pid.isdigit() and int(pid) != eu:
                subprocess.run(["kill", "-9", pid], capture_output=True)
                mortos += 1
    except OSError:
        pass
    if mortos:
        log(f"encerrados {mortos} processos órfãos antes de medir {contexto}", "AVISO")
    return mortos


def limpar_spill():
    """Remove arquivos de transbordo órfãos antes de medir.

    O motor analítico não limpa seus temporários quando o processo é encerrado
    abruptamente. Arquivos remanescentes de execuções anteriores degradam as
    seguintes: uma consulta que executa em 98 s sobre diretório limpo levou mais
    de 38 min, gerando 12 GB, sobre diretório com resíduo de execuções mortas.

    Remove apenas arquivos .tmp dentro do diretório de transbordo do próprio
    projeto — nunca fora dele, e nunca outro tipo de arquivo.
    """
    d = RAIZ / "tmp_duckdb"
    _assert_saida_segura(d)
    if not d.is_dir():
        d.mkdir(parents=True, exist_ok=True)
        return 0
    n = 0
    for f in d.glob("*.tmp"):
        try:
            f.unlink()
            n += 1
        except OSError:
            pass
    return n


def _com_indices(alvos):
    """Acrescenta os índices dos alvos: .tbi/.csi do joint, se existirem.

    Descartar o joint e deixar o índice quente vicia justamente as queries
    posicionais (Q1, Q2, Q11), que são as que mais dependem do índice — e são
    exatamente aquelas em que a pilha VCF deveria ganhar. Um índice quente
    favoreceria o lado VCF de forma invisível.
    """
    saida = []
    for a in alvos:
        a = Path(a)
        saida.append(a)
        for suf in (".tbi", ".csi"):
            i = Path(str(a) + suf)
            if i.exists():
                saida.append(i)
    return saida


def esfriar(alvos, exigir=True, contexto=""):
    """Cold-clean por posix_fadvise(POSIX_FADV_DONTNEED).

    A campanha v1 "esfriava" lendo N3202.bcf (6,75 GB) com dd. Isso é
    INSUFICIENTE numa máquina de 16 GB de RAM: para deslocar o page cache seria
    preciso ler >= ~1,5x a RAM (24 GB), de modo que as medições ditas
    cold-clean estavam parcialmente warm, e de forma não-reprodutível (dependia
    do que já estava em cache).

    fadvise(DONTNEED) descarta do cache exatamente as páginas dos arquivos que
    a query vai ler — é mais preciso que o displacement por volume, e ~500x
    mais rápido (milissegundos contra vários segundos de dd).

    `exigir=True` faz o descarte parcial ser RUIDOSO. A versão anterior engolia
    OSError em silêncio: se o descarte não ocorresse, a medição sairia quente e
    ninguém saberia — a latência viria menor, sem que nada indicasse o problema.
    Numa campanha em que se comparam dois backends, uma medição quente de um lado
    é pior que uma medição ausente.
    """
    alvos = _com_indices(alvos)
    n, falhas = 0, []
    for a in alvos:
        try:
            fd = os.open(str(a), os.O_RDONLY)
            try:
                os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
                n += 1
            finally:
                os.close(fd)
        except OSError as e:
            falhas.append(f"{Path(a).name}:{e.errno}")
    if falhas and exigir:
        log(f"✗ CACHE NÃO DESCARTADO em {len(falhas)}/{len(alvos)} arquivos {contexto} — "
            f"a medição seguinte sai QUENTE: {falhas[:5]}", "ERRO")
    return n


# ------------------------------------------------------------------ v3: threads, CPU, cache
def preparar_cmd_bcftools(cmd):
    """Aplica o orçamento de núcleos do lado VCF (BCF_THREADS; 0 = comando da v2)."""
    return com_threads_bcftools(cmd, BCF_THREADS)


def medir_comando(cmd, arq_time, timeout):
    """Roda o encadeamento sob /usr/bin/time e devolve saída, rc, tempo e CPU medidos.

    A CPU (usuário + sistema) e o pico de memória vêm do GNU time e cobrem todos os
    processos do encadeamento. O TEMPO DE RELÓGIO vem do contador monotônico do Python:
    o GNU time usa o relógio de parede, que no WSL salta quando é ressincronizado com o
    Windows (observado em 2026-11-30: duração de -68,91 s). Um salto maior que 1 s entre
    os dois relógios é registrado em `relogio_saltou`.
    """
    _assert_saida_segura(arq_time)
    t0 = time.perf_counter()
    r = subprocess.run(envolver_time(cmd, arq_time), capture_output=True, text=True,
                       timeout=timeout, start_new_session=True)
    dt = time.perf_counter() - t0
    t = ler_time(Path(arq_time).read_text())
    saltou = abs(t["wall_s"] - dt) > 1.0
    saida = r.stdout.strip().split("\n")[-1] if r.stdout.strip() else ""
    return {"rc": r.returncode, "saida": saida, "wall_s": dt, "user_s": t["user_s"],
            "sys_s": t["sys_s"], "maxrss_kb": t["maxrss_kb"],
            "cpu_pct": cpu_pct(t["user_s"], t["sys_s"], max(dt, 0.01)),
            "relogio_saltou": saltou}


def medir_duckdb(con, sql):
    """Executa a consulta e devolve o primeiro valor, o tempo e a CPU do processo.

    getrusage(RUSAGE_SELF) soma todas as threads do DuckDB; a diferença antes/depois é a
    CPU gasta pela consulta.
    """
    import resource
    r0 = resource.getrusage(resource.RUSAGE_SELF)
    t0 = time.perf_counter()
    valor = con.execute(sql).fetchone()[0]
    dt = time.perf_counter() - t0
    r1 = resource.getrusage(resource.RUSAGE_SELF)
    u, s = r1.ru_utime - r0.ru_utime, r1.ru_stime - r0.ru_stime
    return {"resultado": valor, "wall_s": dt, "user_s": u, "sys_s": s,
            "cpu_pct": cpu_pct(u, s, max(dt, 1e-6))}


def aplicar_afinidade(nucleo):
    """Prende o processo (e todos os filhos que ele lançar) a um núcleo. -1 = não altera."""
    if nucleo < 0:
        return
    os.sched_setaffinity(0, {nucleo})


def preparar_cache(alvos, contexto):
    """Cache frio (padrão): descarta as páginas dos alvos. Cache quente: não descarta."""
    if CACHE_QUENTE:
        return 0
    return esfriar(alvos, contexto=contexto)


def bytes_com_indice(caminho):
    """(bytes do arquivo, bytes do arquivo + índice .tbi/.csi). Ausente = (0, 0)."""
    caminho = Path(caminho)
    if not caminho.exists():
        return 0, 0
    base = caminho.stat().st_size
    return base, base + sum(p.stat().st_size for p in _com_indices([caminho])[1:])


def amostras():
    if SAMPLES.exists():
        ids = [s.strip() for s in SAMPLES.read_text().splitlines() if s.strip()]
    else:
        ids = sorted(p.name.replace(".exome.vcf.gz", "")
                     for p in VCF_DIR.glob("*.exome.vcf.gz") if not p.name.startswith("._"))
    return ids[:LIMITE_AMOSTRAS] if LIMITE_AMOSTRAS else ids


# ------------------------------------------------------------------ FASE 1
def _conv_um(args):
    sid, vcf, out = args
    if Path(out).exists() and Path(out).stat().st_size > 0:
        return sid, 0.0, Path(out).stat().st_size, "cache"
    t0 = time.time()
    r = subprocess.run([PY, str(CONV), str(vcf), str(out), "3"],
                       capture_output=True, text=True)
    if r.returncode != 0:
        return sid, 0.0, 0, f"ERRO:{r.stderr.strip()[:120]}"
    return sid, time.time() - t0, Path(out).stat().st_size, "ok"


def fase1_converter(c):
    if ja_feito(c, "fase1"):
        log("FASE 1 (conversão) já concluída — pulando")
        return
    exigir_ssd("na fase 1")
    _assert_saida_segura(LH_NOVO)
    LH_NOVO.mkdir(parents=True, exist_ok=True)
    ids = amostras()
    log(f"FASE 1 — convertendo {len(ids)} amostras para Parquet completo, {NPROC} processos")
    tarefas = [(s, VCF_DIR / f"{s}.exome.vcf.gz", LH_NOVO / f"{s}.parquet")
               for s in ids if (VCF_DIR / f"{s}.exome.vcf.gz").exists()]
    faltando = len(ids) - len(tarefas)
    if faltando:
        log(f"{faltando} amostras sem VCF de origem — registradas e ignoradas", "AVISO")
    t0, okc, erros, tam = time.time(), 0, [], 0
    with ProcessPoolExecutor(max_workers=NPROC) as ex:
        futs = {ex.submit(_conv_um, t): t[0] for t in tarefas}
        for i, fut in enumerate(as_completed(futs), 1):
            sid, dt, sz, status = fut.result()
            if status.startswith("ERRO"):
                erros.append((sid, status))
            else:
                okc += 1
                tam += sz
            if i % 250 == 0:
                log(f"  {i}/{len(tarefas)} convertidas ({time.time()-t0:.0f}s)")
    log(f"FASE 1 concluída: {okc} ok, {len(erros)} erros, {tam/1e9:.2f} GB, {time.time()-t0:.0f}s")
    if erros:
        append_csv(SAIDA / f"erros_conversao{SUFIXO}.csv", ["campanha", "sample", "erro"],
                   [[CAMPANHA, sid, e] for sid, e in erros])
        log(f"primeiros erros: {erros[:3]}", "AVISO")
    marcar(c, "fase1")


# ------------------------------------------------------------------ FASE 2
def fase2_testes(c):
    if ja_feito(c, "fase2"):
        log("FASE 2 (testes) já concluída — pulando")
        return
    exigir_ssd("na fase 2")
    log("FASE 2 — suíte de validação")
    r = subprocess.run([PY, str(RAIZ / "tests" / "test_paridade.py")],
                       capture_output=True, text=True)
    log(r.stdout.rstrip())
    if r.returncode != 0:
        log("TESTES DE VALIDAÇÃO FALHARAM — medições seriam inválidas. Pipeline PARADO.", "ERRO")
        log(r.stderr[:800], "ERRO")
        sys.exit(3)
    marcar(c, "fase2")


# ------------------------------------------------------------------ FASE 3
def fase3_tamanho(c):
    if ja_feito(c, "fase3"):
        log("FASE 3 (tamanho) já concluída — pulando")
        return
    exigir_ssd("na fase 3")
    log("FASE 3 — desfecho de tamanho em disco")
    ids = amostras()
    linhas = []
    for n in ESCALAS:
        sub = ids[:n]
        pq_novo = sum((LH_NOVO / f"{s}.parquet").stat().st_size
                      for s in sub if (LH_NOVO / f"{s}.parquet").exists())
        pq_v1 = sum((LH_V1 / f"{s}.parquet").stat().st_size
                    for s in sub if (LH_V1 / f"{s}.parquet").exists())
        vcf = sum((VCF_DIR / f"{s}.exome.vcf.gz").stat().st_size
                  for s in sub if (VCF_DIR / f"{s}.exome.vcf.gz").exists())
        jv = JOINT_VCF / f"N{n}.vcf.gz"
        jb = JOINT_BCF / f"N{n}.bcf"
        # v3: tamanho com índice relatado em separado (o leitor perguntará se os índices
        # entram na conta). Per-sample: soma dos .tbi de cada amostra.
        vcf_idx = sum(bytes_com_indice(VCF_DIR / f"{s}.exome.vcf.gz")[1] for s in sub)
        jv_b, jv_i = bytes_com_indice(jv)
        jb_b, jb_i = bytes_com_indice(jb)
        linhas.append([CAMPANHA, n, pq_novo, pq_v1, vcf, jv_b or "", jb_b or "",
                       vcf_idx, jv_i or "", jb_i or ""])
        log(f"  N={n}: parquet_full={pq_novo/1e9:.3f}GB  joint_vcfgz={jv_b/1e9:.3f}GB  "
            f"joint_bcf={jb_b/1e9:.3f}GB  vcfgz_persample={vcf/1e9:.3f}GB")
    append_csv(SAIDA / f"tamanho{SUFIXO}.csv",
               ["campanha", "N", "parquet_full_bytes", "parquet_v1_bytes", "vcfgz_persample_bytes",
                "joint_vcfgz_bytes", "joint_bcf_bytes", "vcfgz_persample_com_indice_bytes",
                "joint_vcfgz_com_indice_bytes", "joint_bcf_com_indice_bytes"], linhas)
    marcar(c, "fase3")


# ------------------------------------------------------------------ FASE 4
def _plist(ids, n):
    return "[" + ",".join(f"'{LH_NOVO}/{s}.parquet'" for s in ids[:n]) + "]"


def _alelos_sub(ids, n, filtro_extra=""):
    """Subconsulta de alelos carregados, com origem, opcionalmente restrita."""
    lista = "[" + ",".join(f"'{LH_NOVO}/{s}.parquet'" for s in ids[:n]) + "]"
    onde = f" AND ({filtro_extra})" if filtro_extra else ""
    bruto = (
        "SELECT CHROM, POS, REF, string_split(ALT, ',')[idx] AS alelo, filename "
        "FROM (SELECT CHROM, POS, REF, ALT, filename, unnest(list_distinct(list_filter("
        "list_transform(string_split(replace(GT, '|', '/'), '/'), x -> TRY_CAST(x AS INTEGER)), "
        "i -> i IS NOT NULL AND i >= 1))) AS idx "
        f"FROM read_parquet({lista}, filename=true) WHERE true{onde}) "
        "WHERE idx <= len(string_split(ALT, ','))"
    )
    # v3, emenda 1: cada alelo na representação mínima, como o `norm -m -any -f` do joint.
    return sql_alelo_minimo(bruto, ["filename"])


def _queries_duckdb(ids):
    def q1(n):
        # Conta ALELO, como todas as demais. A formulação anterior era
        # COUNT(DISTINCT CHROM||':'||POS||':'||REF||':'||ALT) sobre a coluna ALT bruta,
        # cuja unidade não é nem sítio nem alelo: é "string de ALT distinta". Num sítio
        # em que a amostra A tem ALT='T', a B tem ALT='T,A' e a C tem ALT='A', aquilo
        # gerava três chaves e contava 3, enquanto o joint decomposto conta 2. Efeito
        # medido: 242 contra 235 em N=3.202 (3,0 %), creditado por engano a indels.
        return f"SELECT COUNT(DISTINCT (CHROM,POS,REF,alelo)) FROM ({_alelos_sub(ids, n, PANEL_BRCA1)})"

    def q2(n):
        return f"SELECT COUNT(DISTINCT (CHROM,POS,REF,alelo)) FROM ({_alelos_sub(ids, n, PANEL)})"

    def q3(n):
        return f"SELECT COUNT(DISTINCT (CHROM,POS,REF,alelo)) FROM ({_alelos_sub(ids, n, GT_HOMALT_SQL)})"

    def q4(n):
        return f"SELECT COUNT(DISTINCT (CHROM,POS,REF,alelo)) FROM ({_alelos_sub(ids,n)})"

    def q5(n):
        # COUNT(*) e nao COUNT(DISTINCT filename): cada amostra contribui uma linha
        # por (variante, alelo), salvo raras duplicatas de representacao na propria
        # amostra (0,002% dos alelos). COUNT(DISTINCT) exige um conjunto por grupo e
        # custa >27 min em N=3.202, contra 12,5s do contador — ver APRENDIZADOS D7.
        return (f"SELECT COUNT(*) FROM (SELECT CHROM,POS,REF,alelo FROM ({_alelos_sub(ids,n)}) "
                f"GROUP BY 1,2,3,4 HAVING COUNT(*)=1)")

    def q6(n):
        return (f"SELECT COUNT(*) FROM (SELECT filename, COUNT(*) m FROM "
                f"read_parquet({_plist(ids,n)}, filename=true) WHERE {GT_NAOREF_SQL} GROUP BY filename)")

    def q7(n):
        return (f"SELECT COUNT(*) FROM (SELECT DISTINCT v.CHROM,v.POS,v.REF,v.alelo,p.superpopulation "
                f"FROM ({_alelos_sub(ids,n)}) v JOIN read_csv('{POP}',delim='	',header=true) p "
                f"ON regexp_extract(v.filename,'/([^/]+)[.]parquet$',1)=p.sample_id)")

    def q11(n):
        return (f"SELECT COUNT(*) FROM (SELECT DISTINCT v.CHROM,v.POS,v.REF,v.alelo,p.superpopulation "
                f"FROM ({_alelos_sub(ids,n,PANEL)}) v JOIN read_csv('{POP}',delim='	',header=true) p "
                f"ON regexp_extract(v.filename,'/([^/]+)[.]parquet$',1)=p.sample_id)")

    def q8(n):
        q8 = sql_q8_por_alelo([f'{LH_NOVO}/{s}.parquet' for s in ids[:n]])
        return (f"SELECT COUNT(*) FROM (SELECT DISTINCT CHROM, POS, REF, alelo FROM "
                f"({sql_alelo_minimo(q8, [])}))")

    def q9(n):
        # Contar as LINHAS devolvidas media apenas "quantas amostras têm chrX", número
        # insensível à razão het:hom que a query calcula — os dois lados podiam concordar
        # calculando coisas diferentes. Contar as amostras abaixo do limiar torna a
        # verificação de equivalência capaz de detectar erro no cálculo em si.
        return (f"SELECT COUNT(*) FROM ({sql_q9([f'{LH_NOVO}/{s}.parquet' for s in ids[:n]])}) "
                f"WHERE razao_het_hom IS NOT NULL AND razao_het_hom < {LIMIAR_XY}")

    def q10(n):
        # Contar linhas media "quantas amostras têm heterozigotos" — insensível ao IDR.
        # Contar amostras acima do limiar clínico TAMBÉM não serve como verificação: a
        # coorte é limpa e o IDR observado vai de 0,189 a 0,254, de modo que todas as
        # amostras excedem 0,15 e a contagem é sempre N, qualquer que seja o cálculo.
        #
        # O valor emitido é, então, a SOMA DOS IDR QUANTIZADOS a 10^-3, em inteiro.
        # Muda se o IDR de qualquer amostra mudar em 0,001 — o defeito multialélico
        # corrigido hoje deslocava valores em ~0,1, e seria detectado de imediato.
        # Inteiro e independente da ordem de somatório, portanto comparável entre um
        # motor SQL e um agregador em numpy sem tolerância de ponto flutuante.
        #
        # O desfecho CLÍNICO da query (quantas amostras excedem 0,15) é reportado à
        # parte, no texto; aqui o que se quer é uma impressão digital do cálculo.
        return (f"SELECT CAST(SUM(CAST(ROUND(idr_baf, 3) * 1000 AS BIGINT)) AS BIGINT) "
                f"FROM ({sql_q10([f'{LH_NOVO}/{s}.parquet' for s in ids[:n]])}) "
                f"WHERE idr_baf IS NOT NULL")

    return [("Q1_brca1", q1), ("Q2_panel", q2), ("Q3_hom_alt", q3), ("Q4_carriers", q4),
            ("Q5_singletons", q5), ("Q6_per_sample", q6), ("Q7_pop_join", q7),
            ("Q8_high_vaf", q8), ("Q9_sex_check_x", q9), ("Q10_idr_baf", q10),
            ("Q11_pop_freq", q11)]


def fase4_duckdb(c):
    import duckdb
    exigir_ssd("na fase 4")
    ids = amostras()
    qs = _queries_duckdb(ids)
    matar_orfaos()
    limpar_spill()
    _ultimo = {}
    log(f"FASE 4 — DuckDB: {len(qs)} queries x {len(ESCALAS)} escalas x {REPS_DUCKDB} reps")
    for n in ESCALAS:
        for qn, qf in qs:
            if QUERIES_FILTRO and qn not in QUERIES_FILTRO:
                continue
            chave = f"duckdb:{qn}:{n}"
            if ja_feito(c, chave):
                continue
            exigir_ssd(f"antes de {chave}")
            alvos = [LH_NOVO / f"{sid}.parquet" for sid in ids[:n]]
            ts, cnt, brutos = [], None, []

            def _conectar():
                con = duckdb.connect()
                con.execute(f"SET memory_limit='{MEM}'")
                if THREADS > 0:
                    con.execute(f"SET threads={THREADS}")
                con.execute(f"SET temp_directory='{RAIZ}/tmp_duckdb'")
                con.execute("SET preserve_insertion_order=false")
                return con

            if CACHE_QUENTE:
                # v3, controle de cache quente: uma execução NÃO MEDIDA carrega os arquivos
                # no cache; as repetições medidas leem da memória.
                con = _conectar()
                try:
                    con.execute(qf(n)).fetchone()
                finally:
                    con.close()
            for rep in range(1, REPS_DUCKDB + 1):
                # HIGIENE ANTES DE CADA CONTAGEM, sem exceção (decisão do autor,
                # 2026-08-05). Ordem obrigatória: matar primeiro, porque um órfão vivo
                # continua lendo o arquivo e reaquece o cache que acabamos de descartar.
                matar_orfaos(f"{chave} rep{rep}")
                limpar_spill()   # ver APRENDIZADOS C5/C6: acumula DENTRO da fase
                preparar_cache(alvos + [POP], contexto=f"{chave} rep{rep}")
                con = None
                try:
                    con = _conectar()
                    m = medir_duckdb(con, qf(n))
                    cnt, dt = m["resultado"], m["wall_s"]
                    ts.append(dt)
                    brutos.append([n, qn, rep, f"{dt:.4f}", cnt, f"{m['user_s']:.3f}",
                                   f"{m['sys_s']:.3f}", f"{m['cpu_pct']:.1f}"])
                except Exception as e:
                    log(f"  {chave} rep{rep} ERRO {type(e).__name__}: {str(e)[:160]}", "AVISO")
                    brutos.append([n, qn, rep, "", f"ERRO:{type(e).__name__}", "", "", ""])
                finally:
                    if con is not None:
                        con.close()
            # invariantes lógicas: se violadas, a medição está errada por construção
            if cnt is not None and isinstance(cnt, int):
                if qn == "Q6_per_sample" and cnt != n:
                    log(f"  ✗ INVARIANTE VIOLADA: Q6 N={n} devolveu {cnt}, esperado {n} "
                        f"(count por amostra tem de ser igual ao tamanho da coorte)", "ERRO")
                if qn == "Q5_singletons" and _ultimo.get((n, "Q4_carriers")) is not None \
                        and cnt > _ultimo[(n, "Q4_carriers")]:
                    log(f"  ✗ INVARIANTE VIOLADA: Q5({cnt}) > Q4({_ultimo[(n,'Q4_carriers')]}) "
                        f"em N={n} — singletons não podem exceder portadores", "ERRO")
                _ultimo[(n, qn)] = cnt
            if ts:
                med = st.median(ts)
                # CV DE VERDADE: desvio-padrão amostral sobre a média. A coluna anterior
                # chamava-se cv_pct mas continha (máximo − mínimo)/mediana, que é a
                # amplitude relativa — sempre maior, e sem relação com o erro-padrão que
                # justificou a escolha de n. O texto do artigo chegou a DEFINIR
                # coeficiente de variação por aquela fórmula.
                cv = (st.stdev(ts) / st.fmean(ts) * 100) if len(ts) > 1 else 0.0
                ampl = (max(ts) - min(ts)) / med * 100 if med else 0.0
                append_csv(SAIDA / f"duckdb{SUFIXO}.csv",
                           ["campanha", "N", "query", "tempo_mediana_s", "reps",
                            "cv_pct", "amplitude_rel_pct", "result_count"],
                           [[CAMPANHA, n, qn, f"{med:.4f}", len(ts),
                             f"{cv:.2f}", f"{ampl:.2f}", cnt]])
                log(f"  {qn} N={n}: {med:.3f}s (n={len(ts)}, CV {cv:.2f}%) -> {cnt}")
            append_csv(SAIDA / f"duckdb_raw{SUFIXO}.csv",
                       ["campanha", "N", "query", "rep", "tempo_s", "result_count",
                        "cpu_user_s", "cpu_sys_s", "cpu_pct"],
                       [[CAMPANHA] + b for b in brutos])
            # ⚠️ SÓ MARCA COMO CONCLUÍDA SE TIVER O n COMPLETO. Marcar incondicionalmente
            # fazia uma unidade com 1 de 3 repetições válidas ficar gravada como pronta:
            # a retomada a pulava, e a mediana ia para o artigo com n menor que o
            # declarado, em silêncio. É a origem exata do defeito da campanha v1 —
            # "Métodos dizem 3 repetições, medições têm n=1, n=2 e n=5".
            if len(ts) == REPS_DUCKDB:
                marcar(c, chave)
            else:
                log(f"  ✗ {chave}: {len(ts)}/{REPS_DUCKDB} repetições válidas — unidade NÃO "
                    f"marcada; a próxima execução a repete", "ERRO")


# ------------------------------------------------------------------ FASE 5
def _listas_superpop(ids_da_escala=None):
    """Gera, no disco interno, uma lista de amostras por superpopulação.
    Necessário para Q7 no bcftools, que exige um laço de N_superpop passagens —
    é justamente essa assimetria de expressividade que a query documenta."""
    # ⚠️ FALHA ALTO, NÃO BAIXO, E ANTES DE CRIAR NADA. Devolver {} aqui fazia
    # _passes_superpop() emitir "echo 0": a medição concluía em ~0 s com contagem 0,
    # indistinguível de um resultado legítimo, e Q7/Q11 entrariam no artigo como
    # latência nula. É o pior modo de falha possível num benchmark — o número errado
    # não parece errado. A validação da entrada vem antes do mkdir: não se cria
    # diretório para um trabalho que não pode ser feito.
    if not POP.exists():
        raise FileNotFoundError(
            f"tabela de populações ausente: {POP}. Q7 e Q11 dependem dela e produziriam "
            f"medição falsa de 0 s. Verifique BASE_DADOS={BASE_DADOS}.")
    d = SAIDA / "superpop"
    _assert_saida_segura(d)
    d.mkdir(parents=True, exist_ok=True)
    grupos = {}
    linhas = POP.read_text().splitlines()
    for l in linhas[1:]:
        p = l.split("\t")
        if len(p) >= 3:
            grupos.setdefault(p[2].strip(), []).append(p[0].strip())
    if not grupos:
        raise ValueError(
            f"nenhuma superpopulação lida de {POP} — arquivo com {len(linhas)} linhas. "
            f"Q7/Q11 produziriam medição vazia. Verifique o separador e o cabeçalho.")
    # RESTRIÇÃO À ESCALA. Antes, as listas continham SEMPRE as 3.202 amostras, e o
    # `view -S` sobre um joint de 100 amostras removia todas as de 4 das 5
    # superpopulações — N=100 é 100 % EUR. Com nenhuma amostra restante o filtro
    # falhava, e o `|| echo 0` traduzia isso para "zero portadores", mascarando
    # indistintamente o caso legítimo (superpopulação ausente) e a falha real
    # (bcftools morto por falta de memória, arquivo corrompido, disco cheio).
    #
    # Restringindo as listas às amostras da escala, superpopulações vazias somem do
    # laço em vez de virarem passagens que falham. O `|| echo 0` deixa de ser
    # necessário, e qualquer rc≠0 volta a significar defeito.
    if ids_da_escala is not None:
        na_escala = set(ids_da_escala)
        grupos = {sp: [i for i in ids if i in na_escala] for sp, ids in grupos.items()}
        grupos = {sp: ids for sp, ids in grupos.items() if ids}
        sufixo = f".N{len(na_escala)}"
    else:
        sufixo = ""
    out = {}
    for sp, ids in grupos.items():
        f = d / f"{sp}{sufixo}.txt"
        conteudo = "\n".join(ids) + "\n"
        if not f.exists() or f.read_text() != conteudo:
            _assert_saida_segura(f)
            f.write_text(conteudo)
        out[sp] = f
    return out


# Conta alelos DISTINTOS (CHROM, POS, REF, ALT) numa saída de `bcftools view -H`, como o
# COUNT(DISTINCT ...) do lado colunar. O joint às vezes guarda o mesmo alelo em dois
# registros no mesmo ponto (o merge manteve duas representações: chr11:108280980 em N=100
# traz T>TA,A e T>A); depois do `norm`, T>A sai em duas linhas e `wc -l` o contaria duas
# vezes (304 linhas a mais em Q4, N=100).
CONTA_ALELOS = "LC_ALL=C awk -F'\\t' '!s[$1 FS $2 FS $4 FS $5]++{c++} END{print c+0}'"


def cadeia_norm(entrada="", ref=None, juntar=False):
    """Normalização do lado VCF (emenda 1): decompõe e alinha contra a referência.

    `juntar=True` (emenda 1b, só Q5) reúne depois os registros do mesmo ponto
    (`norm -m +any`) e decompõe de novo (`norm -m -any -f`): um singleton aparente pode
    ter um segundo portador no outro registro do mesmo alelo. A junção serve para GT,
    mas apaga a profundidade de referência dos registros reunidos (AD vira ".,19"),
    por isso nunca entra em consulta que lê AD (Q8). O `-f` final devolve a forma
    mínima: sem ele, a junção deixa GAAAAAA>GA no lugar de GAAAAA>G.
    `entrada` vazia lê da entrada padrão.
    """
    ref = REF_FA if ref is None else ref
    fonte = f" {entrada}" if entrada else ""
    cadeia = f"bcftools norm -m -any -f {ref}{fonte} -Ou 2>/dev/null"
    if juntar:
        cadeia += (f" | bcftools norm -m +any -Ou 2>/dev/null"
                   f" | bcftools norm -m -any -f {ref} -Ou 2>/dev/null")
    return cadeia


def _cmds_bcftools(n, backend, ids=None):
    alvo = (JOINT_VCF / f"N{n}.vcf.gz") if backend == "vcfgz" else (JOINT_BCF / f"N{n}.bcf")
    ch, a, b = BRCA1
    sps = _listas_superpop(ids[:n] if ids else None)
    # A unidade de contagem clínica é o ALELO (ClinVar, gnomAD, HGVS e ACMG indexam
    # por alteração específica, não por coordenada). O joint mantém multialélicos numa
    # única linha, de modo que o bcftools contaria SÍTIOS. `norm -m -any` decompõe em
    # um alelo por linha — é o mesmo passo que um pipeline clínico executa antes de
    # anotar. Aplicado só onde muda o resultado: queries que agregam por AMOSTRA
    # (Q6, Q9, Q10) não são afetadas, e incluí-lo ali só somaria custo artificial.
    norm = f"{cadeia_norm(alvo)} | bcftools"
    # Q8: filtro aritmético sobre AD, expresso nativamente.
    #
    # ⚠️ CORREÇÃO 2026-08-05: a forma anterior não exigia que a amostra CARREGASSE o
    # alelo cuja fração testava. Em REF=G ALT='A,T' com uma amostra 2/2 (carrega T) e
    # AD=[0,3,40], o split produz para o alelo A a linha AD=[0,3] com GT=0/0, e
    # 3/(0+3) = 1,0 > 0,9 conta o alelo A — que a amostra não tem. Como amostras
    # homozigotas alternativas costumam ter AD_ref=0, bastava UMA leitura espúria em
    # outro alelo para contar. Sobrecontagem sistemática em multialélicos, até aqui
    # creditada ao resíduo de "representação de indels".
    #
    # `N_PASS(cond1 & cond2)` amarra as duas condições DENTRO DA MESMA amostra. O
    # operador `&&` não serve: satisfaz as condições em amostras distintas.
    # NB: a forma `AD[i]` é rejeitada — "AD can have multiple subfields, run as
    # AD[sample:subfield]". Índices de FORMAT exigem os dois eixos: `AD[:0]` é o
    # subcampo 0 de qualquer amostra.
    q8 = (f"{norm} view -H -G -i "
          f"'N_PASS(GT=\"alt\" & FORMAT/AD[:1] / (FORMAT/AD[:0] + FORMAT/AD[:1]) > {VAF_ALTA})>=1' "
          f"| {CONTA_ALELOS}")
    # Q9: razão het:hom por amostra em chrX — uma linha por amostra
    # ⚠️ CORREÇÃO 2026-08-05: `vis[$1]=1` estava no bloco de ação INCONDICIONAL, de modo
    # que toda amostra era marcada em toda linha impressa — inclusive 0/0 e ./. . O
    # resultado era `length(vis)` = N, o tamanho da coorte, qualquer que fosse o conteúdo
    # do chrX. Os arrays het[] e hom[] eram calculados e descartados: a query media a
    # latência de um cálculo cujo resultado não era usado, e a verificação de
    # equivalência registrava "ok" para uma comparação que não testava nada.
    #
    # Agora o resultado é o número de amostras com razão het:hom ABAIXO DE 0,2 — um
    # proxy de cariótipo XY, que é o que o sex check de fato responde. É sensível ao
    # cálculo: se a contagem de het ou de hom estiver errada, o número muda. O lado
    # columnar aplica o mesmo limiar sobre a mesma razão.
    q9 = (f"bcftools query -r chrX -f '[%SAMPLE\\t%GT\\n]' {alvo} 2>/dev/null | "
          f"LC_ALL=C awk -F'\\t' '{{a=$2; gsub(/\\|/,\"/\",a); n=split(a,p,\"/\"); "
          f"if(n==2 && p[1]!=p[2]) {{het[$1]++; vis[$1]=1}} "
          f"else if(p[1]!=\"0\" && p[1]!=\".\" && (n==1 || p[1]==p[2])) {{hom[$1]++; vis[$1]=1}}}} "
          f"END{{c=0; for(s in vis) if(hom[s]>0 && het[s]/hom[s]<{LIMIAR_XY}) c++; print c}}'")
    # Q10: IDR da BAF dos heterozigotos por amostra.
    #
    # O filtro de genótipo vai para o `-i` NATIVO, não para o awk: sem `-F`, as
    # amostras que falham no predicado simplesmente não são impressas, o que
    # suprime ~98% das linhas na origem. Validado byte a byte contra o caminho
    # em awk no chr21 inteiro (1.397.420 valores), 2,99 s contra 19,47 s.
    #
    # `%AD{0}` e `%AD{1}` imprimem só as duas profundidades usadas; `%AD` sozinho
    # emite todos os R valores — até 306 números por amostra nos sítios extremos.
    #
    # ⚠️ O filtro de PROFUNDIDADE fica no awk, deliberadamente. Escrevê-lo como
    # `FMT/AD[:0]+FMT/AD[:1]>=10` DESLIGA a supressão por amostra e faz o bcftools
    # imprimir TODAS as amostras do sítio — 9.822 linhas onde o correto eram 597,
    # silenciosamente e sem erro. `SUM(FMT/AD)` também não serve: soma todos os
    # alelos, não AD[0]+AD[1], e diverge em multialélicos.
    # ⚠️ RESTRIÇÃO A SÍTIOS BIALÉLICOS (`N_ALT=1`), 2026-08-05.
    #
    # No joint, a ordem de ALT é a da mescla, não a do VCF per-sample. Uma amostra que
    # é 0/1 no seu arquivo (ALT='T', AD=[20,22]) vira, num sítio em que outra amostra
    # trouxe 'A', o registro ALT='A,T' com GT=0/2 e AD=[20,0,22]: `%AD{1}` imprimiria 0,
    # a profundidade do alelo ERRADO.
    #
    # A saída óbvia — decompor com `norm -m -any` antes de ler AD — não resolve, e foi
    # medida: um genótipo `1/2` vira DUAS linhas heterozigotas (1/0 e 0/1), cada uma com
    # AD_ref≈0, contra UMA no lado columnar. Divergência residual de 1,33 % na soma dos
    # IDR, com os dois lados produzindo valores espúrios em número diferente.
    #
    # A raiz é que a BAF de um genótipo SEM alelo de referência não é uma fração alélica
    # desequilibrada: é indefinida. São 0,84 % dos heterozigotos (25.054 chamadas, 24.868
    # delas `1/2`). Excluir sítios multialélicos é o que a detecção de contaminação por
    # fração alélica faz de praxe, e torna as duas implementações idênticas por
    # construção — sem `norm`, que aqui seria custo artificial e não correção.
    #
    # O defeito era invisível antes porque o valor comparado era o NÚMERO DE AMOSTRAS:
    # os dois lados devolviam 3.202 e "concordavam", calculando coisas diferentes.
    # `GT="RA"` (heterozigoto referência/alternativo) exclui nativamente o `Aa` (1/2).
    # O AD é indexado pelo alelo CITADO NO GENÓTIPO, não pelo primeiro alternativo:
    # é isso que torna o cálculo independente da representação e faz os dois backends
    # coincidirem sem `norm`. Imprimir %GT e %AD custa mais texto que %AD{0}/%AD{1},
    # mas o filtro nativo já suprime ~99 % das chamadas antes da serialização.
    q10 = (f"bcftools query -i 'GT=\"RA\"' -f '[%SAMPLE\\t%GT\\t%AD\\n]' {alvo} 2>/dev/null | "
           f"LC_ALL=C awk -F'\\t' '{{"
           f"split($2, g, /[\\/|]/); i = (g[1]==\"0\") ? g[2] : g[1]; "
           f"n = split($3, d, \",\"); if (i+1 > n) next; "
           f"r = d[1]; a = d[i+1]; if (r==\".\" || a==\".\") next; "
           f"t = r + a; if (t < 10) next; "
           f"printf \"%s\\t%.6f\\n\", $1, a/t}}' | "
           f"{PY} {RAIZ}/scripts/q10_idr.py")
    # Q7/Q11 no bcftools: UMA PASSAGEM POR SUPERPOPULAÇÃO, com as contagens somadas
    # NO PRÓPRIO SHELL. A versão anterior encadeava os sub-comandos com ";" e a captura
    # guardava apenas a última linha do stdout — ou seja, a contagem de uma única
    # superpopulação, e não a soma. O tempo medido estava correto; o result_count, não.
    def _passes_superpop(regiao):
        if not sps:
            raise ValueError(
                f"nenhuma superpopulação com amostras em N={n} — Q7/Q11 mediriam nada")
        r = f"-R {PANEL_BED} " if regiao else ""
        # SEM `|| echo 0`: as listas já vêm restritas às amostras da escala, de modo que
        # não há passagem com zero amostras. O supressor mascarava indistintamente a
        # superpopulação legitimamente ausente e a falha real — extrator morto por falta
        # de memória, arquivo corrompido, disco cheio — todas viravam "0 portadores",
        # e o pipefail do shell nunca chegava a ver o erro.
        partes = " ".join(
            f"bcftools view -S {f} --force-samples {r}{alvo} -Ou | "
            f"{cadeia_norm()} | "
            f"bcftools view -H -G -i 'N_PASS(GT=\"alt\")>=1' | {CONTA_ALELOS};"
            for sp, f in sorted(sps.items()))
        return "{ " + partes + " } | awk '{s+=$1} END{print s+0}'"
    q7 = _passes_superpop(regiao=False)
    q11 = _passes_superpop(regiao=True)
    return {
        "Q1_brca1":     f"bcftools view -r {ch}:{a}-{b} {alvo} -Ou 2>/dev/null | "
                        f"{cadeia_norm()} | bcftools view -H | {CONTA_ALELOS}",
        "Q2_panel":     f"bcftools view -R {PANEL_BED} {alvo} -Ou 2>/dev/null | "
                        f"{cadeia_norm()} | bcftools view -H | {CONTA_ALELOS}",
        "Q3_hom_alt":   f"{norm} view -H -G -i 'N_PASS(GT=\"AA\")>=1' | {CONTA_ALELOS}",
        "Q4_carriers":  f"{norm} view -H -G -i 'N_PASS(GT=\"alt\")>=1' | {CONTA_ALELOS}",
        "Q5_singletons": (
            # Emenda 8: sem a junção (que transformava o haploide `1` em `1/.`); os portadores
            # de registros repetidos do mesmo alelo são reunidos no awk.
            f"{cadeia_norm(alvo)} | bcftools query -i 'GT=\"alt\"' "
            f"-f '%CHROM:%POS:%REF:%ALT\\t[%SAMPLE,]\\n' | LC_ALL=C awk -f {Q5_AWK}"
            if Q5_CORRIGIDA else
            f"{cadeia_norm(alvo, juntar=True)} | bcftools view -H -G -i 'N_PASS(GT=\"alt\")=1' | {CONTA_ALELOS}"),
        "Q6_per_sample": f"bcftools query -f '[%SAMPLE\\t%GT\\n]' {alvo} | "
                         f"awk -F'\\t' '$2 ~ /(^|[\\/|])[1-9]/{{c[$1]++}} END{{print length(c)}}'",
        "Q7_pop_join": q7,
        "Q8_high_vaf": q8,
        "Q9_sex_check_x": q9,
        "Q10_idr_baf": q10,
        "Q11_pop_freq": q11,
    }


def fase5_bcftools(c):
    exigir_ssd("na fase 5")
    ids = amostras()   # necessário para restringir as listas de superpopulação à escala
    matar_orfaos()
    limpar_spill()
    log(f"FASE 5 — bcftools: {REPS_BCFTOOLS} rodadas x {len(ESCALAS)} escalas x 2 backends")
    log("  ordem = por RODADA de repetição (parada no meio deixa n completo em todas as escalas)")
    maxrep = max(REPS_BCFTOOLS, REPS_BCFTOOLS_RAPIDAS)
    for rep in range(1, maxrep + 1):
        for n in ESCALAS:
            for backend in BACKENDS:
                alvo = (JOINT_VCF / f"N{n}.vcf.gz") if backend == "vcfgz" else (JOINT_BCF / f"N{n}.bcf")
                for qn, cmd in _cmds_bcftools(n, backend, ids).items():
                    if QUERIES_FILTRO and qn not in QUERIES_FILTRO:
                        continue
                    lim = REPS_BCFTOOLS_RAPIDAS if qn in QUERIES_RAPIDAS_BCF else REPS_BCFTOOLS
                    if rep > lim:
                        continue
                    chave = f"bcftools:{qn}:{n}:{backend}:r{rep}"
                    if ja_feito(c, chave):
                        continue
                    exigir_ssd(f"antes de {chave}")
                    # HIGIENE ANTES DE CADA CONTAGEM, sem exceção. Matar primeiro:
                    # um extrator órfão da repetição anterior continua lendo o joint e
                    # reaqueceria o cache logo após o descarte, além de disputar E/S.
                    matar_orfaos(chave)
                    limpar_spill()
                    cmd = preparar_cmd_bcftools(cmd)   # v3: orçamento de núcleos
                    arq_time = LOGS / f"time_ultima{SUFIXO}.txt"
                    if CACHE_QUENTE and rep == 1:
                        # v3, controle de cache quente: execução NÃO MEDIDA que carrega o
                        # joint e os índices no cache antes da primeira repetição.
                        subprocess.run(["bash", "-o", "pipefail", "-c", cmd],
                                       capture_output=True, text=True, timeout=21600,
                                       start_new_session=True)
                    preparar_cache([alvo, PANEL_BED, POP], contexto=chave)
                    t0 = time.perf_counter()
                    cpu = {"user_s": "", "sys_s": "", "cpu_pct": "", "maxrss_kb": "",
                           "relogio_saltou": ""}
                    try:
                        m = medir_comando(cmd, arq_time, timeout=21600)
                        dt, out = m["wall_s"], m["saida"]
                        cpu = {k: m[k] for k in cpu}
                        # Saída tem de ser um NÚMERO. Um encadeamento que morre no meio
                        # pode devolver rc=0 com stdout vazio, ou uma mensagem no lugar
                        # da contagem; sem esta verificação, "" entrava no CSV como
                        # resultado válido e a mediana era calculada sobre um tempo que
                        # media uma execução abortada.
                        if m["rc"] != 0:
                            cnt = f"ERRO:rc={m['rc']}"
                        elif not out.lstrip("-").isdigit():
                            cnt = f"ERRO:saida_nao_numerica:{out[:40]!r}"
                        else:
                            cnt = out
                    except subprocess.TimeoutExpired:
                        dt, cnt = time.perf_counter() - t0, "TIMEOUT"
                    valida = str(cnt).lstrip("-").isdigit()
                    append_csv(SAIDA / f"bcftools_raw{SUFIXO}.csv",
                               ["campanha", "N", "query", "backend", "rep", "tempo_s",
                                "result_count", "valida", "cpu_user_s", "cpu_sys_s",
                                "cpu_pct", "maxrss_kb", "relogio_saltou"],
                               [[CAMPANHA, n, qn, backend, rep, f"{dt:.4f}", cnt,
                                 "1" if valida else "0",
                                 f"{cpu['user_s']:.3f}" if cpu["user_s"] != "" else "",
                                 f"{cpu['sys_s']:.3f}" if cpu["sys_s"] != "" else "",
                                 f"{cpu['cpu_pct']:.1f}" if cpu["cpu_pct"] != "" else "",
                                 cpu["maxrss_kb"], cpu["relogio_saltou"]]])
                    log(f"  r{rep} {qn} N={n} {backend}: {dt:.1f}s -> {cnt}",
                        "INFO" if valida else "ERRO")
                    # SÓ MARCA SE A MEDIÇÃO VALEU. Marcar incondicionalmente fazia a
                    # retomada pular uma repetição que falhou: o n declarado nunca era
                    # alcançado, e ninguém percebia porque o checkpoint dizia "feito".
                    if valida:
                        marcar(c, chave)
        log(f"RODADA {rep}/{maxrep} COMPLETA — há n={rep} em todas as escalas "
            f"(queries caras param em n={REPS_BCFTOOLS})")


# ------------------------------------------------------------------ FASE 6
def _linhas_da_campanha(caminho):
    """Lê um CSV de resultados filtrando pela campanha corrente.

    Sem este filtro, uma retomada — ou simplesmente um arquivo não arquivado — faz a
    mediana ser calculada sobre repetições de campanhas diferentes. Já ocorreu: a mesma
    chave tinha 515,2 s (medida com cinco extratores concorrentes) e 325,4 s (medida
    limpa); a mediana das duas, 420,3 s, foi para o relatório como se fosse uma medição.

    Linhas sem a coluna `campanha` são de formato anterior e são ignoradas com aviso —
    não se descarta em silêncio, nem se mistura.
    """
    if not caminho.exists():
        return []
    linhas, antigas = [], 0
    for r in csv.DictReader(caminho.open()):
        if "campanha" not in r or r.get("campanha") in (None, ""):
            antigas += 1
        elif r["campanha"] == CAMPANHA:
            linhas.append(r)
    if antigas:
        log(f"  {antigas} linhas sem identificador de campanha em {caminho.name} — "
            f"ignoradas (formato anterior)", "AVISO")
    return linhas


def fase6_equivalencia(c):
    """Validação PÓS-medição: DuckDB e bcftools chegaram à mesma resposta?
    Uma divergência aqui invalida o speedup correspondente — comparar latências de
    duas queries que respondem coisas diferentes não mede nada."""
    log("FASE 6 — equivalência semântica entre backends")
    fd, fb = SAIDA / f"duckdb{SUFIXO}.csv", SAIDA / f"bcftools_raw{SUFIXO}.csv"
    if not fd.exists() or not fb.exists():
        log("  medições ausentes; nada a comparar", "AVISO")
        return
    dk = {}
    for r in _linhas_da_campanha(fd):
        try:
            dk[(int(r["N"]), r["query"])] = int(r["result_count"])
        except (ValueError, TypeError):
            pass
    # Guarda TODAS as repetições, não só a última: repetições da mesma chave têm de
    # devolver o MESMO resultado. Uma query cujo resultado varia entre repetições é
    # não-determinística, e comparar a última com o outro backend esconderia isso.
    bc = {}
    for r in _linhas_da_campanha(fb):
        if r.get("valida") == "0":
            continue
        try:
            bc.setdefault((int(r["N"]), r["query"]), {}).setdefault(r["backend"], set()).add(
                int(r["result_count"]))
        except (ValueError, TypeError):
            pass
    linhas, div, caract = [], 0, 0
    for chave in sorted(set(dk) | set(bc), key=lambda x: (x[0], x[1])):
        n, q = chave
        d = dk.get(chave)
        b = bc.get(chave, {})
        problemas = []
        for backend, valores in sorted(b.items()):
            if len(valores) > 1:
                problemas.append(f"{backend} NÃO-DETERMINÍSTICO {sorted(valores)}")
                log(f"  ✗ {q} N={n} {backend}: repetições devolveram {sorted(valores)} — "
                    f"a query não é determinística", "ERRO")
                div += 1
        v = next(iter(b.get("vcfgz", [])), None) if len(b.get("vcfgz", set())) == 1 else None
        bb = next(iter(b.get("bcf", [])), None) if len(b.get("bcf", set())) == 1 else None
        # vcfgz vs bcf: devem ser SEMPRE idênticos (mesmo dado, formatos distintos)
        if v is not None and bb is not None and v != bb:
            log(f"  ✗ {q} N={n}: vcfgz={v} != bcf={bb} — os dois joints discordam", "ERRO")
            problemas.append("VCFGZ≠BCF")
            div += 1
        # A isenção anterior era textual e cega: qualquer status contendo "esperado" saía
        # da contagem, e a justificativa da Q5 ("DuckDB conta indivíduos, bcftools conta
        # alelos") sobreviveu à mudança que fez os dois lados contarem ALELO. Agora a
        # isenção é NOMEADA e LIMITADA: só vale para divergência caracterizada, dentro da
        # faixa medida, e o número fora da faixa volta a ser tratado como defeito.
        if d is not None and v is not None and d != v:
            delta = abs(d - v) / max(v, 1) * 100
            teto = DIVERGENCIA_CARACTERIZADA.get(q)
            if teto is not None and delta <= teto:
                problemas.append(f"DIVERGE {delta:.1f}% (caracterizada: indels)")
                caract += 1
            else:
                problemas.append(f"DIVERGE {delta:.1f}%")
                div += 1
                log(f"  ✗ {q} N={n}: duckdb={d} vs bcftools={v} ({delta:.1f}%)"
                    + (f" — ACIMA do teto caracterizado de {teto:.1f}%" if teto else ""),
                    "ERRO")
        linhas.append([CAMPANHA, n, q, d, v, bb, "; ".join(problemas) or "ok"])
    # Reescreve em vez de acrescentar: a fase 6 é derivada, não medida. Acrescentar
    # duplicava a tabela inteira a cada retomada.
    alvo = SAIDA / f"equivalencia{SUFIXO}.csv"
    _assert_saida_segura(alvo)
    with open(alvo, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["campanha", "N", "query", "duckdb_count", "bcftools_vcfgz",
                    "bcftools_bcf", "status"])
        w.writerows(linhas)
    log(f"FASE 6: {len(linhas)} comparações — {len(linhas)-div-caract} exatas, "
        f"{caract} com divergência CARACTERIZADA (representação de indels), "
        f"{div} NÃO EXPLICADAS", "INFO" if div == 0 else "ERRO")


# ------------------------------------------------------------------ FASE 7
def fase7_relatorio(c):
    """Consolida os CSVs num relatório legível + números prontos para o texto.
    Roda ao fim de cada execução; se o pipeline parou no meio, reporta o que há."""
    log("FASE 7 — consolidando relatório")
    L = ["# Resultados da execução noturna — STROBE v2",
         f"\n> Gerado em {datetime.now():%Y-%m-%d %H:%M}. "
         f"Escalas: {ESCALAS}. Reps: DuckDB {REPS_DUCKDB}, bcftools {REPS_BCFTOOLS}.\n"]

    # --- tamanho
    ft = SAIDA / f"tamanho{SUFIXO}.csv"
    if ft.exists():
        L.append("\n## Desfecho de tamanho em disco\n")
        L.append("| N | Parquet completo | Parquet v1 (12 col) | VCF.gz per-sample | joint VCF.gz | razão full vs VCF.gz |")
        L.append("|---|---|---|---|---|---|")
        for r in csv.DictReader(ft.open()):
            pf = int(r["parquet_full_bytes"] or 0)
            pv = int(r["parquet_v1_bytes"] or 0)
            vc = int(r["vcfgz_persample_bytes"] or 0)
            jv = int(r["joint_vcfgz_bytes"] or 0)
            razao = f"{vc/pf:.2f}x" if pf else "—"
            L.append(f"| {r['N']} | {pf/1e9:.3f} GB | {pv/1e9:.3f} GB | {vc/1e9:.3f} GB | "
                     f"{jv/1e9:.3f} GB | **{razao}** |")

    # --- latências + speedups
    fd, fb = SAIDA / f"duckdb{SUFIXO}.csv", SAIDA / f"bcftools_raw{SUFIXO}.csv"
    if fd.exists() and fb.exists():
        dk = {}
        for r in _linhas_da_campanha(fd):
            try:
                dk[(int(r["N"]), r["query"])] = (float(r["tempo_mediana_s"]), r["reps"], r["cv_pct"])
            except (ValueError, TypeError):
                pass
        # SÓ REPETIÇÕES VÁLIDAS entram na mediana. Antes, float(r["tempo_s"]) tinha
        # sucesso para linhas cujo result_count era "ERRO:rc=137" ou "TIMEOUT" — o tempo
        # existia, então entrava. Uma execução morta por falta de memória aos 40 min
        # contribuía "40 min" para a mediana de uma query que nunca terminou, e um
        # timeout de 6 h contribuía "6 h". Ambos puxavam a latência do bcftools para
        # cima, ou seja, INFLAVAM o speedup publicado.
        bc, descartadas = {}, 0
        for r in _linhas_da_campanha(fb):
            if r.get("valida") == "0" or not str(r.get("result_count", "")).lstrip("-").isdigit():
                descartadas += 1
                continue
            try:
                bc.setdefault((int(r["N"]), r["query"], r["backend"]), []).append(float(r["tempo_s"]))
            except (ValueError, TypeError):
                descartadas += 1
        if descartadas:
            L.append(f"\n> ⚠️ {descartadas} repetições descartadas por erro, timeout ou "
                     f"saída não numérica — não entram em nenhuma mediana.\n")
        L.append("\n## Latência e speedup (DuckDB vs bcftools)\n")
        L.append("| N | query | DuckDB (s) | n | CV% | vcfgz (s) | n | bcf (s) | n | spd vcfgz | spd bcf |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|")
        for (n, q), (d, reps, cv) in sorted(dk.items()):
            v = bc.get((n, q, "vcfgz"), [])
            b = bc.get((n, q, "bcf"), [])
            mv = st.median(v) if v else None
            mb = st.median(b) if b else None
            # marca o n incompleto: uma mediana de 2 num desenho de 3 não é comparável
            def _n(k):
                return f"{k}" if k == REPS_BCFTOOLS else f"**{k}**⚠"
            L.append(f"| {n} | {q} | {d:.3f} | {reps} | {cv} | "
                     f"{f'{mv:.2f}' if mv else '—'} | {_n(len(v))} | "
                     f"{f'{mb:.2f}' if mb else '—'} | {_n(len(b))} | "
                     f"{f'**{mv/d:.1f}x**' if mv and d else '—'} | "
                     f"{f'{mb/d:.1f}x' if mb and d else '—'} |")

    # --- equivalência
    fe = SAIDA / f"equivalencia{SUFIXO}.csv"
    if fe.exists():
        linhas = list(csv.DictReader(fe.open()))
        # O filtro anterior isentava qualquer status contendo "esperado", texto que só
        # existia por causa da isenção da Q5 — já removida. Agora tudo que não é "ok"
        # é problema, sem exceção textual.
        prob = [r for r in linhas if r["status"] != "ok"]
        L.append(f"\n## Equivalência semântica\n\n{len(linhas)} comparações, "
                 f"**{len(prob)} divergências não explicadas**.\n")
        if prob:
            L.append("| N | query | DuckDB | bcftools | status |")
            L.append("|---|---|---|---|---|")
            for r in prob[:20]:
                L.append(f"| {r['N']} | {r['query']} | {r['duckdb_count']} | "
                         f"{r['bcftools_vcfgz']} | {r['status']} |")

    # --- estado
    L.append("\n## Estado da execução\n")
    feitos = c.get("feito", [])
    for fase, nome in [("fase1", "1 conversão"), ("fase2", "2 testes"), ("fase3", "3 tamanho")]:
        L.append(f"- Fase {nome}: {'✅ concluída' if fase in feitos else '❌ não concluída'}")
    # ⚠️ O denominador tem de ser o NÚMERO REAL DE QUERIES. Estava fixo em 8 quando já
    # existiam 11: a fase 4 mostrava 44/32 e a fase 5 marcava ✅ com 24 % das medições
    # faltando, porque nb >= alvo era satisfeito cedo demais. Um relatório que declara
    # completude falsa é pior que não ter relatório.
    nq = len(NOMES_QUERIES)
    nd = len([k for k in feitos if k.startswith("duckdb:")])
    alvo_d = len(ESCALAS) * nq
    L.append(f"- Fase 4 DuckDB: {nd}/{alvo_d} unidades "
             f"{'✅' if nd >= alvo_d else '⏳ incompleta'}")
    for rep in range(1, REPS_BCFTOOLS + 1):
        nb = len([k for k in feitos if k.startswith("bcftools:") and k.endswith(f":r{rep}")])
        alvo = len(ESCALAS) * 2 * nq
        L.append(f"- Fase 5 bcftools rodada {rep}: {nb}/{alvo} "
                 f"{'✅' if nb >= alvo else '⏳ incompleta'}")

    rel = SAIDA / f"RELATORIO{SUFIXO}.md"
    _assert_saida_segura(rel)
    rel.write_text("\n".join(L))
    log(f"FASE 7: relatório em {rel}")


# ------------------------------------------------------------------ main
FASES = {"1": fase1_converter, "2": fase2_testes, "3": fase3_tamanho,
         "4": fase4_duckdb, "5": fase5_bcftools, "6": fase6_equivalencia,
         "7": fase7_relatorio}


def main():
    global CKPT
    if SUFIXO:
        CKPT = LOGS / f"checkpoint{SUFIXO}.json"
    for d in (SAIDA, LOGS, LH_NOVO):
        _assert_saida_segura(d)
        d.mkdir(parents=True, exist_ok=True)
    log("=" * 70)
    log(f"PIPELINE NOTURNO STROBE v3 — início | campanha={CAMPANHA} escalas={ESCALAS} "
        f"reps_duckdb={REPS_DUCKDB} reps_bcftools={REPS_BCFTOOLS}")
    aplicar_afinidade(PIN_CORE)
    log(f"configuração: duckdb_threads={THREADS or 'padrão'} bcftools_threads={BCF_THREADS} "
        f"nucleo_fixo={PIN_CORE if PIN_CORE >= 0 else 'não'} cache={'quente' if CACHE_QUENTE else 'frio'} "
        f"afinidade={sorted(os.sched_getaffinity(0))}")
    log("=" * 70)
    exigir_ssd("no início")
    c = ckpt_load()
    if c["feito"]:
        log(f"retomando: {len(c['feito'])} unidades já concluídas")
    quais = sys.argv[1].split(",") if len(sys.argv) > 1 else list(FASES)
    t0 = time.time()
    for f in quais:
        if f in FASES:
            try:
                FASES[f](c)
            except SystemExit:
                raise
            except Exception as e:
                log(f"FASE {f} falhou: {type(e).__name__}: {e}", "ERRO")
                import traceback
                log(traceback.format_exc()[:1500], "ERRO")
    log(f"PIPELINE ENCERRADO — {(time.time()-t0)/3600:.2f} h")


if __name__ == "__main__":
    main()

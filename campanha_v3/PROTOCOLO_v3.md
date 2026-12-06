# Protocolo da campanha v3 — benchmark lakehouse (GMKtec, WSL)

> Versão 1, 30/11/2026. Especificação para aprovação do autor, como pede o `CLAUDE.md` do projeto (§2, etapa 2). Nenhum teste nem código da v3 foi escrito ainda.
>
> **Objetivo:** refazer todas as medições numa máquina dedicada, eliminando as limitações declaradas no rascunho atual:
> - resíduo de indels de até 7%;
> - threads não medidas e desiguais;
> - subcoortes sem balanço de ancestralidade;
> - só 4 escalas, sem intervalo de confiança;
> - ingestão até 900;
> - estação compartilhada.

## Emenda 1 (30/11/2026, aprovada pelo autor): normalização do alelo nas consultas

**Teste.** chr1:1–10 Mb, 100 amostras:
- Normalizar os VCFs por amostra com `bcftools norm -f` **não mudou nada**: as mesmas 26 e 17 divergências da v2. O DRAGEN já entrega as amostras alinhadas (exemplo: 3 registros realinhados em 49.846 na HG00099).
- O resíduo nasce em dois lugares:
  - o `bcftools merge` estende o REF ao juntar alelos de um mesmo sítio, e o `norm -m -any` sem a referência não o corta de volta;
  - registros multialélicos dentro de uma amostra também carregam REF estendido.
- Com `norm -m -any -f` no joint e o corte da representação mínima no lado colunar, os dois lados deram os mesmos 1.953 alelos, com **0 divergência**.

**O que mudou no protocolo:**
- A §2.1 (normalizar as amostras) foi **retirada**.
- Nas consultas que contam alelos (Q1–Q5, Q7, Q8, Q11), os dois lados usam a **representação mínima do alelo**:
  - bcftools com `norm -m -any -f hg38_alt_masked_graph_v2.fa`;
  - DuckDB com o corte das bases finais comuns entre REF e ALT, seguido do das bases iniciais comuns (com ajuste da posição), sempre mantendo ao menos uma base.
- A expectativa de concordância passa a ser 0%. Qualquer resíduo é investigado.

## Emenda 1b (01/12/2026): o bcftools conta alelos distintos

O teste curto em N = 100 (1 repetição) mostrou divergência em 7 das 11 consultas, mesmo com a emenda 1. O conteúdo batia; a causa era a forma de contar:
- **Alelo em dois registros.** O merge às vezes guarda duas representações no mesmo ponto. Exemplo: chr11:108280980, com T>TA,A e T>A.
  - Depois do `norm`, o T>A sai em duas linhas, cada uma com portadores diferentes.
  - `wc -l` contava o alelo duas vezes: 304 linhas a mais em Q4.
- **O que mudou:**
  1. Todas as consultas de alelo do bcftools passam a contar alelos distintos (CHROM, POS, REF, ALT) com awk, como o `COUNT(DISTINCT)` do DuckDB.
  2. Q5 (singletons) reúne os registros do mesmo ponto antes de contar, com `norm -m +any` e depois `norm -m -any -f`, porque um singleton aparente pode ter outro portador no registro irmão.
  3. A junção não entra em Q8, porque apaga a profundidade de referência (AD) dos registros reunidos.
- **Resultado em N = 100:** 8 de 11 consultas idênticas.
  - Q4 e Q7 diferem em 1 alelo: uma inserção que o `norm -f` alinha à esquerda (chr22:42128936). O corte em SQL não alinha.
  - Q5 difere em 3 alelos de 166 mil.

## Emenda 2 (01/12/2026, aprovada pelo autor): portão do cache frio

O que foi observado em 30/11/2026, depois da fase 0:
- **Primeira leitura lenta.** Todo arquivo recém-gravado é lento só na primeira leitura da vida: 300–900 MB/s. As leituras frias seguintes ficam em 1,1–3,2 GB/s.
  - Isso vale mesmo depois de ler 13 GB de outros arquivos no meio.
  - O cache do Windows tinha cerca de 2 GB e não explica o efeito.
- **Ruído nos Parquets.** Mesmo depois disso, a leitura fria dos 3.202 Parquets oscila entre 600 e 1.070 MB/s sem tendência. A leitura quente fica perto de 10 vezes mais rápida em todos os ciclos.

O que muda:
1. **Pré-leitura única.** Antes da campanha, todos os joints e Parquets são lidos uma vez e descartados do cache. O script é `scripts/portao_cache.py`.
2. **Critério do portão.** A leitura quente precisa ser ao menos 2 vezes a fria (sem mudança). A releitura fria depois do descarte precisa ficar abaixo de metade da vazão quente. A regra antiga era até 1,2 vez a primeira leitura fria.
3. **Relato no artigo.** O Métodos relata a pré-leitura e a oscilação da leitura fria.

Resultado em 30/11/2026, depois da pré-leitura (MB/s, fria / quente / fria de novo):

| Arquivos | Fria | Quente | Fria de novo |
|---|---|---|---|
| N1000.bcf | 2.793 | 10.803 | 3.246 |
| N1000.vcf.gz | 3.131 | 11.038 | 2.709 |
| 1.000 Parquets | 967 | 9.438 | 1.287 |

**Ordem de execução ajustada:** latência multinúcleo, cache quente, concordância, depois ingestão e, por último, latência num núcleo. A configuração de um núcleo é a mais longa (22–30 h) e não deve atrasar as demais.

## 1. Máquina e ambiente

| Item | Valor |
|---|---|
| Máquina | GMKtec NucBox K12, AMD Ryzen 7 H 255 (8 núcleos/16 threads), 32 GB, NVMe interno |
| Sistema | Windows 11 Pro + WSL2, Ubuntu 24.04, kernel 6.18.58.1-microsoft-standard-WSL2 |
| Recursos do WSL | 16 threads, 24 GB de RAM, 8 GB de swap, rede espelhada (`.wslconfig` criado em 30/11/2026) |
| Ferramentas | bcftools 1.22 / htslib 1.22.1, DuckDB 1.5.3, PyArrow 24.0.0, Python 3.12.16, numpy 2.5.5, pytest 9.2.0 (ambiente micromamba `strobe3`) |
| Dados | dentro do disco ext4 do WSL (`~/strobe_v3`), nunca em `/mnt/c` ou `/mnt/d` |

**Higiene da máquina durante as medições:**
- pausar o Google Drive e o OneDrive, fechar o Chrome e as outras sessões do Claude, não usar o Ollama;
- energia na tomada, computador sem suspender;
- registrar no log, no início de cada fase, a carga da CPU e a memória livre do Windows.

## 2. Preparação dos dados (fase 0, código novo)

1. **Normalização dos indels.** Cada um dos 3.202 VCFs por amostra passa por `bcftools norm -f hg38_alt_masked_graph_v2.fa -c e` antes de qualquer conversão.
   - Isso alinha à esquerda e confere o REF contra a referência; uma divergência é erro e para a fase.
   - Os multialélicos continuam juntos, como na v2, porque a contagem por alelo continua sendo feita na consulta.
   - Registra quantos registros cada amostra teve realinhados.
2. **Subcoortes balanceadas e aninhadas.** São 6 escalas: 100, 250, 500, 1.000, 2.000 e 3.202.
   - Sorteio estratificado por superpopulação, com semente fixa e alocação proporcional pelo método dos maiores restos.
   - Cada subcoorte contém a menor, então a escala de 250 inclui as 100 da escala anterior.
   - A mesma ordem define os lotes da ingestão.
3. **Parquet.** É gerado pelo mesmo `conv_full2.py` da v2, sem mudança, sobre os VCFs normalizados: 55 colunas, zstd-3.
4. **Joints.** Para cada escala, `bcftools merge` dos VCFs normalizados → joint VCF.gz indexado, e a partir dele o joint BCF.

## 3. Validação antes de medir (fase 1)

- **Suíte da v2 contra os dados normalizados:** paridade de campos e de linhas, conferência de 200 variantes por amostra, integridade da coorte.
- **Teste novo de cache frio no WSL.** Ler um joint de 3.202 amostras a frio, rodar o descarte do cache, ler de novo.
  - O descarte só é válido se a segunda leitura tiver vazão de no máximo 1,2 vez a da primeira.
  - Se o Windows estiver segurando o arquivo em cache fora do WSL, a campanha não começa até isso ser resolvido.
- **Teste novo de composição:** confere que cada subcoorte tem a proporção de superpopulações prevista e que as subcoortes são aninhadas.

## 4. Desfechos

### 4.1 Tamanho em disco
Para cada escala, mede Parquet, VCF.gz por amostra (normalizado), joint VCF.gz e joint BCF, com e sem índices, relatados separadamente.

### 4.2 Latência, em duas configurações de threads

| Configuração | DuckDB | bcftools | Para que serve |
|---|---|---|---|
| **Multinúcleo** | 16 threads | `--threads 16` em todo `view` e `norm` do encadeamento (descompressão em paralelo) | cada lado usando a máquina inteira |
| **Um núcleo** | `SET threads=1` | sem `--threads` | os dois lados presos ao mesmo núcleo com `taskset -c 2`, incluindo todas as etapas do encadeamento e o awk |

- As 11 consultas da v2 ficam idênticas.
- São 3 repetições por célula, cache frio antes de cada uma e a mesma higiene da v2: órfãos, transbordo, `posix_fadvise` nos dados e nos índices.
- **A CPU passa a ser medida em toda execução.**
  - bcftools: o encadeamento inteiro roda sob `/usr/bin/time -f`, que dá o tempo de relógio, a CPU de usuário e de sistema somada de todos os processos, o % de CPU e o pico de memória.
  - DuckDB: cada execução roda num processo próprio, que mede internamente o tempo da consulta (sem a partida do Python) e a CPU por `getrusage`, e devolve o pico de memória.
- O artigo passa a dizer quantos núcleos cada lado de fato usou, em vez de supor.

### 4.3 Controle de cache quente (substitui a série em outro disco)
- Em N = 3.202, na configuração multinúcleo, cada consulta roda duas vezes seguidas sem descartar o cache, e vale o tempo da segunda.
- Se a vantagem do DuckDB se mantiver com tudo em memória, o disco não explica o resultado.
- No WSL, um SSD externo só é acessível por uma ponte com o Windows (`/mnt/d`), que mediria a ponte e não o disco. Por isso a série em outro disco foi substituída.

### 4.4 Concordância das respostas
É a fase 6 da v2, sem mudança. Com os indels normalizados, a expectativa é 0% de diferença em todas as consultas. Qualquer resíduo é investigado e caracterizado antes de virar número.

### 4.5 Ingestão incremental
- Lotes de 25 amostras, de 0 a **1.000**, na ordem estratificada.
- As 4 estratégias da v2 (conversão, depósito, merge no joint, reconstrução) mais a recodificação em BCF.
- Orçamento de paralelismo igual: `bcftools --threads 16`, e a conversão de cada lote em 16 processos.
- CPU medida em cada passo, como em 4.2.

## 5. O que fica igual à v2
- As 11 consultas, as convenções (contagem por alelo, vocabulário de genótipos, Q9/Q10 sensíveis ao cálculo, BED como fonte única das coordenadas) e o critério de validade de cada repetição.
- O identificador de campanha em toda linha e a ordem por rodada de repetição.
- O código continua com as regras do `CLAUDE.md`: teste antes do código, nenhum teste afrouxado.

## 6. Tempo estimado

| Fase | Estimativa |
|---|---|
| Preparação (normalizar, converter, 6 joints) | 4–6 h |
| Validação | < 1 h |
| Latência multinúcleo (6 escalas × 3 reps) | 8–12 h |
| Latência um núcleo (6 escalas × 3 reps) | 22–30 h |
| Cache quente (N = 3.202) | 1–2 h |
| Ingestão 0 → 1.000 | 5–8 h |
| **Total** | **cerca de 2 a 2,5 dias de máquina** |

A estimativa parte dos tempos da v2. O Ryzen daqui pode ser até 30% mais rápido ou mais lento que o i5 do trabalho.

## 7. O que continua como limitação (não há como eliminar num só estudo)
- Uma única máquina, e Windows com WSL2 em vez de Linux nativo; isso é declarado no Métodos.
- Só regiões de exoma; genomas completos não são medidos.

## 8. Ordem de execução
1. Testes vermelhos da fase 0 e do cache frio, mostrados falhando.
2. Implementação, com a suíte verde.
3. Fase 0 → fase 1, que inclui o teste de cache frio e é um **portão**.
4. Latência multinúcleo, depois um núcleo, depois cache quente.
5. Concordância → ingestão → relatório.
6. Atualização do artigo: `figuras_artigo.py` lendo os CSVs da v3, conferência dos números e republicação.

## Emenda 3 — carga concorrente no host e etapa B (01/12/2026, 11h15)

**Motivo.** Durante a etapa A, o mesmo computador rodou outra sessão de trabalho: uma análise
de esferocitose hereditária com agentic-clinical-genomics, ativa até cerca de 10h25. Às 11h10
não havia carga externa (fora do WSL < 0,2 núcleo), mas não havia registro de carga
entre 10h04 e 10h37.

**Medidas.**
1. Registro contínuo da carga do Windows fora do WSL (`carga_host.ps1`): a cada 15 s grava
   núcleos totais, núcleos do WSL e núcleos de fora, e lista os processos quando a carga de fora
   passa de 1 núcleo. O arquivo é `codigo/logs/carga_host.csv`, a partir de 11h15.
2. Remedição (sufixo `_multi_rep`, mesmas condições) de tudo o que rodou entre 10h04 e 10h37:
   DuckDB em todas as escalas e bcftools em N = 100, 250 e 500. No artigo, a remedição substitui
   essas células, decidido antes de ver os números.
3. Regra para o resto da campanha: a célula cuja janela de medição tiver média de carga de fora
   acima de 1 núcleo é remedida e substitui a original. O número de células trocadas é relatado.

**Ingestão.** O merge do bcftools usa `--threads 4` e a conversão Parquet usa 16 processos. Em
250 entradas, 4 threads levaram 39 s e 16 threads levaram 178 s. Dar 16 por simetria
penalizaria o lado VCF, então cada lado usa a configuração mais rápida medida dentro do mesmo
teto de 16 núcleos. Os Métodos relatam isso.

**Ordem da etapa B** (`campanha_v3_B.sh`, começa sozinha quando a etapa A termina):
remedição → ingestão 0→1.000 → latência num núcleo (núcleo 2).

**Janela de carga anunciada (01/12 11h29).** O autor avisou que vai calcular a cobertura de
BAMs no projeto HE, um BAM por vez, por cerca de 80 min. Isso pesa sobretudo no disco, que
o registro de CPU não capta, e talvez rode dentro do próprio WSL. Por isso a regra vale pelo
relógio: toda célula medida entre o aviso e o aviso de término, mais 5 min de folga, é remedida
depois da etapa B e substitui a original.
**Atualização (11h29).** Em vez de dividir a máquina, a etapa A foi congelada (SIGSTOP) às
11h29:47, no meio de `r1 Q3_hom_alt N=2000 vcfgz`, para o autor usar a máquina toda. Ao retomar
(SIGCONT), essa célula inclui o tempo parado e é descartada e remedida. As células medidas
depois de retomar contam normalmente, desde que nada mais pesado esteja rodando.

## Emenda 4 — campanha refeita do zero e varredura de threads (01/12/2026, noite)

**Motivo.** A campanha da manhã dividiu a máquina com outra análise e ficou congelada durante a
tarde. A pedido do autor, ela é refeita inteira numa só noite, sem outro trabalho na máquina. Os
resultados da manhã vão para `resultados/piloto_20261201_manha/` e não entram no artigo.

**Varredura de threads** (`scripts/varredura_threads.py`, antes das medidas). Objetivo: confirmar
em que configuração cada ferramenta roda mais rápido, em vez de supor que 16 é o melhor.

| Ferramenta | Valores testados | Carga de teste | Repetições |
|---|---|---|---|
| DuckDB | `SET threads` = 1, 2, 4, 8, 16 | Q4 + Q5 + Q7, N = 1.000 | 3 |
| bcftools (consultas) | `--threads` = 0 (sem a opção), 1, 2, 4, 8, 16 | Q4 + Q5, VCF.gz e BCF, N = 500 | 2, intercaladas |
| bcftools merge (ingestão) | `--threads` = 0, 2, 4, 8, 16 | passo 500→525: re-merge de 525 VCFs + cascade | 2, intercaladas |
| Conversão Parquet | 4, 8, 16 processos | 25 VCFs | 2, intercaladas |

**Regra de escolha** (fixada antes de medir, com teste unitário): menor soma das medianas. Se
outro k ficar até 5% do mínimo, vence o menor deles. As escolhas vão para
`logs/escolha_threads.env`. A latência "multinúcleo" passa a ser a latência na **configuração
mais rápida de cada ferramenta**, com teto de 16 threads. O artigo relata a varredura inteira.
A configuração de um núcleo não muda.

**Início automático.** A campanha espera 10 min seguidos com menos de 1 núcleo de carga fora do
WSL e loadavg do WSL abaixo de 0,5. Durante a campanha, a regra de remedição da Emenda 3 continua
valendo.

**Ordem:** portão → tamanho → varredura → latência na melhor configuração + concordância → cache
quente → ingestão → um núcleo.

**Duração estimada:** 1 h de varredura, 8–12 h de latência, 1–2 h de cache quente, 2–4 h de
ingestão e 22–30 h com um núcleo. A configuração de um núcleo termina, na melhor hipótese,
na quinta-feira.

**Economia de 30–40% citada antes.** Ela valia para a montagem dos joints (reaproveitar as
junções intermediárias entre escalas), não para as medidas. Os joints das 6 escalas já estão
prontos e são reaproveitados como estão, então ela não se aplica a esta campanha.

## Emenda 5 — repetições do bcftools (02/12/2026, 12h)

**Motivo.** A rodada 1 da latência do bcftools mediu o custo real de cada rodada: 70 min para
N = 100 a 1.000, 136 min para N = 2.000 e, por extrapolação, cerca de 3,5 h para N = 3.202
(Q7 no VCF.gz levou 28 min em N = 2.000). São cerca de 7 h por rodada. A estimativa da
Emenda 4 (8–12 h de latência) estava subestimada.

**Cogitado e descartado antes de entrar em vigor.** Foi cogitado reduzir o bcftools a n = 2 e
depois a n = 1, mantendo o DuckDB em n = 3. A varredura de threads mostra que o bcftools varia
pouco entre repetições: em 24 pares intercalados com cache frio (Q4 e Q5, VCF.gz e BCF, 6
configurações, N = 500), a diferença teve mediana de 0,7% e máximo de 8,1%. Mesmo assim, o
autor rejeitou a assimetria: um n diferente entre as ferramentas na comparação principal
convida o revisor a pedir o desenho simétrico. A campanha não chegou a ser interrompida.

**Decisão.** A comparação principal (latência na configuração mais rápida de cada ferramenta,
6 escalas) fica com n = 3 para as duas ferramentas, como no desenho original. Ela termina por
volta das 6h–8h de quinta-feira (03/12). Qualquer redução nas etapas secundárias (cache
quente e um núcleo) vale igualmente para as duas ferramentas.

## Emenda 6 — lotes de 25 em coorte grande (03/12/2026, 01h40, aprovada pelo autor)

**Motivo.** A curva de 4.5 vai de 0 a 1.000 amostras. O custo de acrescentar um lote ao joint
cresce com a coorte, e o artigo trata de bases de laboratório que passam de mil exomas. Sem medir
o lote em coorte grande, o custo em 2.000 e 3.202 amostras seria só extrapolação.

**O que se mede.** O mesmo passo de 25 amostras em duas coortes, **1.975 → 2.000** e
**3.177 → 3.202**, com **3 repetições**, nas quatro estratégias da curva (conversão em Parquet,
depósito de Parquet pronto, reconstrução do joint, merge do lote no joint) mais a recodificação
em BCF. Mesmo orçamento de threads da curva (`THREADS_BCF_MERGE`, `PROCS_CONV` da varredura).

**Como.** `scripts/ingestao_grande.py` (commit `7178a9f`), chamado ao fim de
`scripts/ingestao.py`, logo depois da curva 0 → 1.000 e antes da latência num núcleo. Saída em
`resultados/ingestao_grande.csv`.
- **Joint âncora (não medido):** um merge dos blocos de 50 amostras do preparo mais as amostras
  avulsas até N_de (39 blocos + 25 VCFs; 63 blocos + 27 VCFs), conferido contra a ordem
  estratificada. O tempo da montagem fica registrado (`ancora_s`), fora das medições.
- **Cache frio:** antes de cada operação medida, os arquivos que ela lê saem do page cache
  (`posix_fadvise`), como na varredura de threads.
- **Reconstrução:** tenta-se o comando da curva (um `bcftools merge -l` com todos os VCFs
  per-sample), com teto de 18 GB de memória virtual. Se falhar, a reconstrução daquele passo passa
  a ser feita em dois níveis (blocos de 50, depois um merge dos blocos), com os dois tempos
  somados; a coluna `remerge_metodo` registra qual foi usado, e o artigo relata.

**Custo.** Cerca de 4–6 h a mais, entre a ingestão e a latência num núcleo.

**Risco controlado.** Uma falha do script novo não para a campanha: o roteiro em execução segue
para a latência num núcleo, e os lotes podem ser refeitos depois (a retomada pula as repetições
já gravadas).

## Emenda 7 — cache quente do bcftools com n = 1 (03/12/2026, 13h20, aprovada pelo autor)

**Motivo.** A estimativa de 1–2 h para o controle de cache quente (4.3) estava errada para o
bcftools. Com cache quente ele leva o mesmo tempo que com cache frio (Q3 no VCF.gz, N = 3.202:
1.180 s quente, 1.224 s frio), porque o custo é decodificar o joint, não ler o disco. As 3 rodadas
levariam cerca de 15 h e empurrariam a ingestão para sexta de madrugada.

**Decisão.** O controle de cache quente do bcftools para ao fim da rodada 1 (n = 1, VCF.gz e
BCF, N = 3.202); o DuckDB já tinha concluído n = 3. A comparação principal continua simétrica
(n = 3 nas duas ferramentas). A assimetria fica só neste controle secundário e é declarada no
artigo. A parada é feita por `parar_quente.sh` na fronteira entre medições: mata apenas o
`pipeline_noite.py` do cache quente, e o roteiro segue para a ingestão, a Emenda 6 e a latência
num núcleo.

## Emenda 8 — Q5 do bcftools sem a junção (03/12/2026, 14h30, aprovada pelo autor; roda depois da campanha)

**Motivo.** O diagnóstico alelo por alelo em N = 100 (`~/strobe_v3/diag_conc.py`) mostrou que a
junção da Emenda 1b (`norm -m +any` seguido de `norm -m -any -f`) transforma o genótipo haploide
`1` (chrX dos homens, chrM) em `1/.`, que o filtro `GT="alt"` deixa de contar. Em N = 100, 18 dos
28 alelos que mudam de status de singleton vêm daí; 9 vêm do `COUNT(*)` do DuckDB (alelo em dois
registros da mesma amostra) e 1 da inserção de chr22:42128936. A junção também acrescenta duas
passagens de `norm` sobre o joint inteiro, que pesam no tempo do bcftools.

**Comando corrigido.** Sem junção; os portadores dos registros repetidos de um mesmo alelo são
reunidos no awk, guardando só a posição corrente (memória constante):

```bash
bcftools norm -m -any -f hg38_alt_masked_graph_v2.fa <joint> -Ou \
  | bcftools query -i 'GT="alt"' -f '%CHROM:%POS:%REF:%ALT\t[%SAMPLE,]\n' \
  | LC_ALL=C awk -f q5_singletons.awk
```

Teste em N = 100 (VCF.gz, um núcleo): 166.132 singletons, contra 166.133 do DuckDB com
`COUNT(DISTINCT amostra)`; a diferença de 1 é a inserção de chr22, que o corte em SQL não alinha.
Pico de memória 25 MB.

**O que se mede, depois da campanha.** Q5 do bcftools com o comando corrigido nas 6 escalas, nos
2 formatos, 3 repetições, cache frio, mesma configuração de threads da comparação principal. Antes,
o diagnóstico alelo por alelo em N = 3.202. O resultado corrigido substitui a Q5 do bcftools nas
tabelas e figuras; a medição original continua no CSV e é citada no Métodos. O `COUNT(*)` do
DuckDB continua como limitação declarada.

### Registro de execução da Emenda 6 (04/12/2026, 06:23)

O merge único de 2.000 VCFs (passo 1975 → 2000, repetição 1) não falhou: travou. Em 4 h 13 min usou 15 s de CPU, com a memória virtual parada no teto de `ulimit -v` (18 GB), 503 threads em espera e só 489 dos 2.000 arquivos abertos. A memória residente era de 3,4 GB. O processo foi encerrado manualmente e o script caiu para a reconstrução em dois níveis, como a emenda prevê para falha. Os 15.285 s do travamento não são medida e não entram em `ingestao_grande.csv`. Para o passo 3177 → 3202, um vigia (`vigia_merge.sh`) encerra qualquer merge único que passe 10 min sem gastar CPU, com o mesmo efeito. A coluna `remerge_metodo` registra `dois_niveis` nesses passos.

## Emenda 9 — limites locais de controle de qualidade por amostra (04/12/2026, aprovada pelo autor; roda depois da campanha)

**Motivo.** Reescrita do artigo para a Clinica Chimica Acta: mostrar a coorte como referência local
para o controle de qualidade de cada amostra, no espírito dos intervalos de referência (CLSI EP28).
É uma análise acrescentada depois da campanha cronometrada, não um desfecho pré-registrado, e o
texto diz isso.

**O que se mede.** `scripts/qc_por_amostra.py`, uma vez, nas 3.202 amostras, sobre os Parquet, com
as regras de genótipo das queries: variantes por amostra (regra da Q6), razão het/hom autossômica,
Ti/Tv dos SNVs, IDR da fração alélica dos heterozigotos ref/alt com profundidade >= 10 (Q10) e razão
het/hom do chrX (Q9). Saída: `resultados/qc_por_amostra.csv` e o tempo total
(`qc_por_amostra_tempo.csv`). Testado em 3 Parquet sintéticos (04/12/2026; valores conferidos à mão).

**Análise.** `codigo/figuras_artigo.py`: percentis 2,5 e 97,5 não paramétricos (posto p(n+1)),
IC 90% por bootstrap (2.000 reamostragens, semente fixa), na coorte inteira e por superpopulação
(490 a 893 amostras, acima do mínimo de 120 por partição); amostras fora dos limites da própria
superpopulação e fora dos limites da coorte inteira. Figura 4.

**Quando.** Só depois de terminada a fase em um núcleo, com a máquina sem outra medição.

### Registro pós-campanha (04/12/2026, 17h40, decisões do autor)

- **Fase em um núcleo:** o bcftools num núcleo fica com n = 1 (só a rodada 1), como no controle de
  cache quente (Emenda 7). O DuckDB num núcleo tem as 3 repetições. A primeira versão do script de
  parada (`~/strobe_v3/pos_um.sh`) interrompeu a fase às 17h40, no meio da rodada 1 em N = 3.202
  (Q4 VCF.gz em andamento, descartada; nada parcial entrou no CSV). A rodada 1 é completada pela
  retomada do `checkpoint_um.json` (`REPS_BCFTOOLS=1`), que mede só as 19 células r1 que faltam.
- **Ordem do que roda em seguida (`pos_um.sh`):** Emenda 9 (cache frio) → Emenda 8 (diagnóstico da
  Q5 em N = 3.202, depois Q5 corrigida, 6 escalas × 2 formatos × 3 repetições) → remedição das células
  com carga do hospedeiro acima de 1 núcleo, cada uma em arquivo próprio
  (`*_rem_multi*`, `*_rem_quente`, `*_rem_um*`): 10 DuckDB e 6 bcftools da comparação principal,
  4 DuckDB do cache quente, 6 DuckDB e 1 bcftools da fase em um núcleo (lista de
  `carga_por_medida2.py` em 04/12/2026).
- **Código:** `pipeline_noite.py` ganhou `BACKENDS` (filtro de formato) e `Q5_CORRIGIDA=1` (comando
  da Emenda 8); `qc_por_amostra.py` ganhou `--frio`.
- **18h (decisão do autor):** a fase em um núcleo fica encerrada como está, sem completar a rodada 1
  nem remedir as suas células: DuckDB com 3 repetições nas 6 escalas; bcftools com a rodada 1 até
  N = 2.000 e, em N = 3.202, só Q1 a Q3 no VCF.gz. Uma retomada iniciada às 17h56 foi interrompida
  na primeira célula, sem nada gravado. Nova ordem: Emenda 9 → Emenda 8 → remedição da comparação
  principal e do cache quente.
- **18h10 (decisão do autor):** ordem final do `pos_um.sh`: Emenda 9 → remedição (comparação
  principal e cache quente) → Emenda 8 → para e aguarda o autor.

## Análises suplementares por superpopulação (04/12/2026, exploratórias — não são desfecho do benchmark)

**O que são.** Perguntas do autor sobre o espectro de variação por grupo, respondidas com
`scripts/analises_suplementares.py` sobre os Parquet, sem anotação externa. Rodaram depois da
campanha, com a máquina parada; não alteram nenhum número medido. Testado antes em 5 Parquet
sintéticos (04/12/2026, cada valor conferido à mão).

**Itens respondidos** (numeração da lista do autor): A1 (proporção de SNV/inserção/deleção e Ti/Tv
por grupo), A2 (distribuição do tamanho de indel e fração com tamanho múltiplo de 3) e A4
(alelos carregados por uma só amostra, bruto e com todos os grupos reduzidos a 490 amostras).
Unidade = alelo em representação mínima, com portador definido como na campanha. 3.202 amostras,
65 s, 16 threads. Saída: `resultados/supl_*.csv`.

**Limites declarados.** "Múltiplo de 3" é propriedade do COMPRIMENTO, não leitura de frameshift:
não há modelo de transcrito no projeto. "Singleton" é alelo em uma só AMOSTRA (regra da Q5), não
contagem alélica 1, e é contado DENTRO do grupo.

**Itens não respondidos e o que cada um exige.** A3 e A6 (consequência, gene, LOEUF); B7 a B11
(ClinVar, painéis do laboratório, classificações internas); C12 a C15 (definições de alelo-estrela
do PharmVar/CPIC; além disso, variantes intrônicas e de promotor estão fora do alvo de exoma por
construção, e CYP2D6 tem variação estrutural que leitura curta de exoma não resolve); D16 a D18
(ClinVar mais coordenadas dos genes; SMN1 depende de parálogo e número de cópias). A5
(homopolímeros) precisa do FASTA de referência: o campo `INFO_STR` do DRAGEN está marcado em
apenas 14 de ~49 mil registros por amostra e não serve como base.

### Bases de anotação localizadas na máquina (04/12/2026)

Copiadas (somente leitura do SSD D:) para `~/strobe_v3/dados_anotacao/`, todas GRCh38 com
cromossomos no formato `chrN`, vindas de `/mnt/d/genomic_lakehouse/03_DATA/` e
`/mnt/d/lakehouse_local/data/`:

| Arquivo | Linhas | O que traz |
|---|---|---|
| `clinvar_anotacao.parquet` | 4.451.343 | gene, classificação, review_status, estrelas, nomenclatura |
| `gnomad_freq.parquet` | 29.638.649 | af, af_grpmax, ac, an, nhomalt e af por grupo (afr/amr/eas/nfe/sas/fin) |
| `gnomad_constraint.parquet` | 18.183 | pLI, lof_oe, **LOEUF**, oe_mis |
| `gtf_gene_intervals.parquet` | 63.086 | intervalos de gene |
| `exon_intervals.parquet` | 305.335 | intervalos de éxon, transcrito e rank |

**Verificação do build (obrigatória antes de usar).** `~/strobe_v3/conferir_anotacao.py`: dos
93.555 SNVs distintos de 3 amostras nossas, 60,0% estão no gnomAD e 33,3% no ClinVar; com a
posição deslocada em 1 pb o gnomAD cai para 5,8%. A razão de ~10x confirma hg38. O gnomAD aqui é
um RECORTE (29,6 M de linhas, mediana de AF 7e-07, não filtrado por frequência): ausência no
arquivo não é AF zero.

**ClinVar P/LP:** 347.412 alelos no total, 335.636 (96,6%) dentro do alvo do exoma IDT v2;
307.725 com >= 1 estrela depois da representação mínima. A coorte de 3.202 carrega 3.494 deles.

**O que ainda falta:** definições de alelo-estrela do PharmVar/CPIC (o
`ClinPGx_AMP_alleles.tsv` tem 78 linhas com gene, PMID, alelo e tier, sem as variantes que
definem cada alelo), painéis do laboratório, classificações internas e a lista do ACMG SF v3.

### Resultados das análises clínicas suplementares (04/12/2026, exploratórias)

`scripts/analises_clinicas.py` (itens B7, B9, D16, D17) e `scripts/faf.py` (FAF95 por
Clopper-Pearson, testado contra os casos analíticos ac==an e ac==1). Contagem alélica verdadeira
(homozigoto conta 2), AN = 2n em autossomos e 2*F+M em chrX.

**B7 — 6 alelos com AF global < 0,05% e FAF95 de grupo > 1%.** Fundadores plausíveis:
TTR c.424G>A p.Val142Ile (AFR, 1,96%), HBB c.19G>A p.Glu7Lys / HbC (AFR, 1,46%),
CD36 c.332_333del (EAS, 1,62%), C6 c.1879del (AFR, 1,57%). Suspeitos de artefato de mapeamento em
região duplicada: CYP21A2 c.92C>T (AMR, 4,08%; módulo RCCX com o pseudogene CYP21A1P) e
GSTT2 c.200+1G>A (EAS, 2,31%, 1 estrela; locus GSTT2/GSTT2B duplicado).

**B9 — de 3.494 alelos P/LP, passam de 1%:** 5 pela AF global, 25 pela AF do grupo de maior
frequência e 14 pelo FAF95 desse grupo.

**D16/D17 — NÃO UTILIZÁVEL sem curadoria.** O cálculo roda, mas o resultado expõe três defeitos:
(1) CYP21A2 dá frequência alélica cumulativa de 0,25 em AMR, ou 6.250 afetados por 100.000, contra
uma prevalência real da forma clássica de hiperplasia adrenal congênita perto de 7 por 100.000 —
artefato de pseudogene; (2) o modelo autossômico recessivo em Hardy-Weinberg não vale para genes
como FLG; (3) o campo de gene do ClinVar traz cadeias com vários genes
("HBB;LOC106099062;LOC107133510") que precisam ser separadas. Para servir, falta uma lista de genes
com modo de herança e a exclusão das regiões de duplicação segmentar.

### Procedência das bases de anotação — defeito encontrado (04/12/2026, 19h30)

Pergunta do autor: por que não usar o lakehouse do próprio estudo. Resposta: todo GENÓTIPO veio
dele (`parquet_full/`, 3.202 arquivos); o que veio de fora foi ANOTAÇÃO, que o lakehouse do estudo
não tem por desenho — ele guarda a coorte e os 48 campos do DRAGEN, e a tese do artigo é sobre
custo de consulta e de atualização, não sobre anotar. Conferida a procedência de cada base:

- **ClinVar — procedência boa.** `setup_anotacao.py` gera o Parquet a partir do
  `variant_summary.txt.gz` oficial do NCBI, sem recorte. Serve.
- **gnomAD — DEFEITO.** `gnomad_to_parquet.py` declara "gnomAD v4.1 **BED-sliced** VCFs": os VCFs
  foram fatiados por um BED de OUTRO projeto antes da conversão, o que explica 29,6 M de linhas em
  vez dos ~183 M do v4.1 e a sobreposição de 60% com os nossos SNVs. O script que gerou o BED
  (`download_gnomad_exomes_bed.sh`) não está no SSD, então **não há como recuperar qual BED foi
  usado**. Não é o alvo IDT xGen Exome v2 do nosso estudo.

**Impacto medido.** Dos 3.494 alelos P/LP que a coorte carrega, 3.145 (90,0%) têm registro no
gnomAD fatiado e 349 (10,0%) não têm; para esses 349 o cálculo caiu na AF global da própria coorte.
Os 6 alelos do B7 têm todos AF do gnomAD, então cada um deles se sustenta — mas a LISTA é um piso,
não o conjunto completo: entre os 349 sem registro, uma variante fundadora teria AF de coorte
elevada e seria excluída pelo corte de 0,05%.

**Correção necessária antes de qualquer uso no artigo.** Refatiar o gnomAD v4.1 com o NOSSO alvo
(`dados/meta/Chamada-IDT_Exome_v2-p50.bed`), ou ao menos com os genes envolvidos, para que a
procedência seja do estudo e a cobertura corresponda à coorte. O B7, o B9 e o D16 devem ser
refeitos depois disso.

### Análises posicionais, sem nenhuma anotação externa (04/12/2026, 20h)

**Decisão do autor:** não usar dado de outro lakehouse. Os resultados clínicos do bloco anterior
(B7, B9, D16, D17 com ClinVar e gnomAD) ficam **RETIRADOS**, por dois motivos somados: a anotação
vinha de fora, e o cálculo de cópias tinha o defeito descrito abaixo.

**Natureza do nosso dado, confirmada no cabeçalho do VCF de origem.** O DRAGEN rodou com
`--cram-input HG00096.final.cram` e `--cnv-enable-self-normalization true`: é chamada de GENOMA
INTEIRO, depois fatiada pelo BED do alvo (`Chamada-IDT_Exome_v2-p50.bed`, 188.329 intervalos,
53,8 Mb). Não é um exoma capturado. Isso importa para qualquer comparação com o gnomAD: o
comparador correto seria o gnomAD de genomas, não o de exomas, porque nas bordas e no padding dos
nossos intervalos um exoma capturado tem cobertura ruim ou nenhuma.

**`scripts/analises_posicionais.py`** usa só: os Parquet da coorte, a referência da campanha
(`hg38_alt_masked_graph_v2.fa`, lida por `scripts/referencia.py`, sem dependências), os dois BEDs
do projeto e `populations.tsv`.

**Dois defeitos encontrados e corrigidos, ambos pegos por trava:**
1. **Cópias somadas entre registros.** O `COUNT(*)` agrupava por (posição, arquivo) sem identificar
   o REGISTRO. O DRAGEN emite um segundo registro nos quatro locos com chamador dedicado
   (`INFO_TargetedCaller`: cyp2d6 em chr22:42.126.578-42.130.778, gba em
   chr1:155.235.002-155.240.671, cyp21a2 em chr6:32.038.482-32.041.092, hba em
   chr16:172.913-177.411), e as cópias dos dois registros eram somadas. Sintoma:
   chr22:42129754 G>A com AF de 114% em EAS. Agora a contagem é feita dentro do registro e os
   registros de chamador dedicado são descartados. **O CYP21A2 c.92C>T que o bloco anterior
   apontou como candidato a fundador está nesse loco: aquele AC de 40 estava inflado.**
2. **Ploidia do chrX.** `chrX:2221159` deu AC acima do AN porque homens são diploides na região
   pseudoautossômica. Os limites foram derivados dos nossos dados (`~/strobe_v3/derivar_par.py`:
   chamadas masculinas diploides até cerca de chrX:2,8 Mb e de novo a partir de cerca de
   chrX:155,7 Mb, o que concorda com os limites padrão). Em vez de carregar o caso especial, as
   análises de frequência ficam só nos autossomos (1.970.882 alelos), e isso é declarado.

Também passou a ser descartado o alelo `*` (marcador de deleção sobreposta), que tem um caractere
e antes entrava como SNV e como transversão. A1, A2 e A4 foram refeitos com as correções: Ti/Tv
mudou no máximo 0,003 e a proporção de singletons 0,02 ponto percentual, então as conclusões
daquele bloco não dependiam disso.

**Travas que o script executa toda vez:** o alelo REF de 20.000 posições tem de bater com o FASTA;
nenhum AC pode passar do AN do grupo; o FAF95 é conferido contra os casos analíticos ac==an e
ac==1 e contra a soma binomial direta.

## Perguntas de rotina do laboratório, com ClinVar próprio (04/12/2026, 20h30)

**Fonte.** ClinVar GRCh38 baixado do FTP do NCBI (`vcf_GRCh38/clinvar.vcf.gz`, fileDate
2026-11-29, 201.641.562 bytes, gzip conferido, 4.621.475 registros) por
`~/strobe_v3/baixar_clinvar.sh` — o TLS desta máquina cai, e o script retoma até bater o tamanho
anunciado. Convertido por `scripts/clinvar_para_parquet.py` para 4.620.133 registros em Parquet,
na MESMA representação mínima da campanha, com `chr` acrescentado ao cromossomo e o esquema de
estrelas escrito por extenso. Nenhum dado de outro projeto.

**Desenho corrigido depois da crítica do autor.** A pergunta "o ClinVar errou?" é fraca: o
submissor já aplicou evidência de frequência com o gnomAD, inclusive por população. E é errada
como regra: variante fundadora de doença recessiva é comum e segue patogênica. Então:
(1) o comparador global passou a ser `AF_EXAC`, que está dentro do próprio arquivo do ClinVar e é
independente da nossa coorte, ao contrário de `AF_TGP`; (2) a saída é FILA DE REVISÃO, não
rebaixamento; (3) entrou homozigose entre adultos presumidamente saudáveis como segunda linha.

**Resultados (`scripts/perguntas_laboratorio.py`, 3.202 amostras, autossomos).**

- **Valor central.** Dos 2.508 alelos P/LP (2+ estrelas) que a coorte carrega, **91,7% aparecem em
  um único grupo de ancestralidade**, 94,1% têm frequência de grupo acima de 10x o resto da
  coorte, e **38,6% (969) não têm frequência global nenhuma no ClinVar** — para esses o
  laboratório não tem número público, só o próprio.
- **Q1, fila de revisão:** 11 variantes P/LP acima de BS1 em algum grupo. A lista contém as três
  categorias de propósito: candidatas reais (GJB2 em EAS a 7,27% com 5 homozigotos; CFTR em AFR a
  5,32% com 6 homozigotos; BCHE; CD36), fundadoras que NÃO devem ser rebaixadas (TTR p.Val142Ile a
  1,96% em AFR; HBB HbC a 1,46%) e artefato técnico (CYP21A2 em AMR a 4,80%, o módulo RCCX, que
  persiste mesmo descartando os registros de chamador dedicado).
- **Q2, VUS:** 433 acima de 1% em algum grupo, 87 acima de 5%. **333 só passam do limiar quando se
  olha por grupo** (304 BS1 e 29 BA1). Ressalva medida: 17 dos 433 estão acima de 30% na coorte
  inteira, sítios de viés de referência em duplicação segmentar, e nenhum deles depende do grupo.
- **Q3, carga:** 1,84 a 2,44 alelos P/LP por amostra conforme o grupo; homozigose de 0 (EUR) a
  18,1 (AFR) por mil amostras. Número de painel de referência, não de coorte clínica.
- **Q4, cobertura:** 99.202 de 99.757 (99,4%) das P/LP autossômicas do ClinVar caem dentro do alvo
  de captura.
- **Tempo:** 46,6 s no total, dos quais 42 s são a montagem da tabela da coorte. Cada pergunta
  clínica, depois da tabela pronta, custa de 0,5 a 2,3 s.

**Varnate.** Correção ao que ficou escrito antes: o PROGRAMA suporta GRCh38 (`sources.rs`, GTF e
FASTA do Ensembl 110). O que está em GRCh37/hg19 são os BANCOS construídos nesta máquina.

### Conferência das análises clínicas e figura suplementar (04/12/2026, 21h30)

**Conferido (`~/strobe_v3/conferir_lab.py` e `conferir_lab2.py`):**

1. **ADGRE2 repetido na lista de VUS NÃO é erro.** São duas variantes distintas, chr19:14767004
   T>A e chr19:14767008 G>A, a 4 pb uma da outra, com AC idêntico — desequilíbrio de ligação
   perfeito, não registro duplicado.
2. **ClinVar não tem chave (chrom,pos,ref,alt) duplicada:** 4.620.133 linhas, 4.620.133 chaves.
3. **Cobertura do alvo = 99,4%**, estável de 0 a 3 estrelas (99,2% a 99,4%). O 96,6% registrado
   antes vinha do ClinVar emprestado e fica **corrigido**.
4. **O filtro P/LP deixa de fora ~130 registros com 2+ estrelas** das classes `low_penetrance`,
   `drug_response`, `risk_allele` e `association`. A exclusão é proposital e agora está escrita
   no código: são justamente as classes que se espera encontrar em frequência alta.

**Corrigido:**

5. **Entrou o teste de Hardy-Weinberg** na fila de revisão (homozigotos observados contra
   esperados no grupo). Separa bem: GJB2/EAS O/E 1,62 e CFTR/AFR O/E 2,37 têm EXCESSO de
   homozigotos entre adultos presumidamente saudáveis, o que reforça o rebaixamento; o HBB/AFR a
   10,02% tem **falta de 9 vezes** (1 observado contra 9,0 esperados), sinal de problema de
   genotipagem ou de seleção, e nos dois casos o curador precisa saber antes de decidir.
6. **A estatística do painel B estava inflada pelo piso de detecção.** Dizer "98% acima da
   diagonal" não vale, porque a menor frequência que a coorte enxerga é 1/AN ≈ 6x10⁻⁴ e o ExAC vai
   a 10⁻⁵. A figura passou a mostrar a linha do piso e a citar a razão mediana medida só nos
   **94 alelos com AC >= 5**, bem acima do piso: **12,8x**, com 100% acima da diagonal.

**Figura.** `codigo/figura_suplementar_clinica.py` gera
`figures/Figure_S2_Clinical_Questions.png`, página inteira (7,4 x 10,2 pol), nas convenções das
figuras do artigo: paleta Okabe-Ito, DejaVu Sans 8 pt, sem borda superior e direita, 300 dpi.
Cinco painéis: (A) em quantos grupos cada alelo P/LP aparece; (B) frequência local contra a global
do ClinVar, com o piso de detecção; (C) a fila de revisão com FAF95 e Hardy-Weinberg, com as duas
fundadoras verdadeiras marcadas com estrela; (D) VUS por grupo, separando os que só aparecem na
visão por grupo; (E) tempo de cada etapa no mini PC. O artigo NÃO foi alterado.

### Material suplementar integrado ao manuscrito (04/12/2026, 22h)

**Correção de leitura da fila de revisão.** Os títulos oficiais do ClinVar, buscados por coordenada
no NCBI (`~/strobe_v3/nomes_clinvar.py` → `lab_q1_nomes.csv` e `lab_q1_rotulos.csv`), mostram que as
ONZE variantes são alelos clássicos de população: HBB p.Glu7Val (HbS), GJB2 p.Val37Ile, CFTR 5T
(c.1210-12T[5]), CYP21A2 p.Val282Leu, TTR p.Val142Ile, GJB2 p.Met34Thr, BCHE p.Asp98Gly,
ABCA4 p.Arg2107His, C6 p.Asp627fs, CD36 p.Thr111fs e HBB p.Glu7Lys (HbC). Ficam **corrigidas** duas
leituras registradas acima: (1) o HBB a 10,02% em AFR não é "problema de genotipagem": é a HbS, e a
falta de homozigotos (1 contra 9,0 esperados) é o esperado para anemia falciforme num painel de
adultos recrutados como saudáveis; (2) o CYP21A2 não é puro artefato: é o alelo da forma não
clássica, embora a frequência continue sob ressalva pelo pseudogene. A fila deixa de ser lida como
"candidatas a rebaixamento" e passa a ser um controle positivo: a triagem por grupo recupera, só
dos genótipos, os alelos conhecidos nos grupos esperados. A Figura S2C foi refeita com os nomes.

**Precisão nos VUS.** Dos 433 com FAF95 de grupo acima de 1%, 333 atingem o próprio limiar só por
grupo: 304 em 1% e 29 em 5% (esses 29 passam de 1% também na coorte inteira).

**Pendências v3 resolvidas.** Contagens do arquivo conjunto v3 (`~/strobe_v3/contar_sitios_joint.sh`,
BCF N3202): 1.963.481 sítios, maior sítio com 305 alelos alternativos, 10 sítios com mais de 100
(a v2 tinha 1.962.399 e 7). Substituídas no texto e no gerador de figuras.

**Texto.** Entraram as seções 2.7 e 3.7, um trecho na Discussão, a seção "Supplementary Material"
(métodos e resultados suplementares, Figuras S1 e S2, lista de dados suplementares) e duas
referências conferidas no PubMed (Lek 2016, PMID 27535533; Whiffin 2017, PMID 28518168).
`conferir_numeros.py` passou a ler `dados_suplementares/` e confere 121 trechos.
Continuam pendentes: diagnóstico da Q5 em N = 3.202 e Emenda 8.

### Emenda 8 lançada (04/12/2026, 22h16)

`~/strobe_v3/emenda8.sh`: espera 10 min de máquina quieta, roda o diagnóstico da Q5 em N = 3.202
(`diag_conc.sh`, saída em `diag_conc_3202.txt`), espera de novo e mede a Q5 corrigida
(`Q5_CORRIGIDA=1`, 6 escalas x 2 formatos x 3 repetições, sufixo `_q5c`). Duas observações do
momento do lançamento: (1) a unidade D: não está conectada ao Windows; a medição não depende dela,
porque `ssd_ok()` valida `BASE_DADOS`, que é o espelho no disco do WSL; (2) há outro trabalho do
autor rodando no hospedeiro (processo Python iniciado às 22h17, cerca de 1 núcleo), então a espera
por máquina quieta só passa quando ele terminar, e qualquer medição feita com carga acima de
1 núcleo fora do WSL terá de ser repetida, pela regra da campanha.

**Início de fato (04/12/2026, 23h25).** O outro trabalho do autor terminou às 23h15 (última linha
de `carga_host.csv` acima de 1 núcleo por causa dele: 23:15:45). Depois de 10 minutos de máquina
quieta, o diagnóstico da Q5 em N = 3.202 começou às 23:25:15. Enquanto isso, `figuras_artigo.py`
ganhou a leitura de `bcftools_raw_q5c.csv` (função `q5c()`): quando o arquivo existir com as 36
medidas válidas, a Q5 do bcftools é trocada nos tempos e nas respostas, a medição original fica em
`V["q5_corrigida"]`, e o controle de cache quente da Q5 continua comparado com o tempo frio do
comando original, que foi o medido nele. Sem o arquivo, `valores.json` sai idêntico ao anterior
(conferido). Nenhuma figura será refeita no Windows durante a fase cronometrada, para não gerar
carga no hospedeiro.

### Emenda 8b — Q5 corrigida com cache quente (04/12/2026, 23h38, aprovada pelo autor)

**Motivo.** O controle de cache quente (Emenda 7) mediu a Q5 do bcftools com o comando original, e
a Emenda 8 só prevê cache frio. Com a troca da Q5 pela versão corrigida, a linha da Q5 nesse
controle ficaria com um comando diferente do resto do artigo. Perguntado, o autor respondeu "Sim"
à medição da Q5 corrigida também com cache quente.

**O que se mede.** Q5 do bcftools com o comando corrigido, N = 3.202, 2 formatos, cache quente:
uma execução não medida carrega os arquivos e uma repetição é medida, como na Emenda 7
(`CACHE=quente Q5_CORRIGIDA=1 QUERIES=Q5_singletons ESCALAS=3202 REPS_BCFTOOLS=1`, sufixo
`_q5c_quente`). Script `~/strobe_v3/q5c_quente.sh` (PID 552552), na fila atrás da Emenda 8, com a
mesma espera de 10 minutos de máquina quieta. Vale a regra de carga do hospedeiro.

**Uso.** `figuras_artigo.py` lê `bcftools_raw_q5c_quente.csv`: se existir, o tempo quente da Q5 do
bcftools passa a ser o do comando corrigido e a razão quente/frio usa o tempo frio corrigido
(`V["cache_quente"]["q5_comando_bcftools"] = "corrected"`); se não existir, a razão continua
calculada contra o tempo frio do comando original. A resposta quente tem de ser igual à fria.

### Emenda 8: primeira tentativa falhou; correção e segunda tentativa (05/12/2026, 00h19)

**O que aconteceu.** A primeira tentativa não produziu nenhuma medida válida.

1. *Diagnóstico em N = 3.202 (23:25 a 00:01).* `diag_conc.py` foi morto pelo sistema por falta de
   memória (20,8 GB de memória residente): ele guardava em Python a lista de portadores de cada
   alelo. `diag_conc_3202.txt` só tem a linha "Killed".
2. *Q5 corrigida (00:12:46 a 00:12:49).* As 36 medidas terminaram em menos de 1 s com `rc=255`
   (`resultados/bcftools_raw_q5c.csv`, 36 linhas com `valida=0`). Causa: defeito meu em
   `scripts/v3_util.py`. `com_threads_bcftools` reescreve todo `bcftools query` como
   `bcftools view --threads k -Ou <arquivo> | bcftools query ... -`, tomando o último argumento por
   arquivo. Na Q5 corrigida o `query` lê da entrada padrão (vem depois do `norm -Ou`), e o
   argumento tomado por arquivo era a cadeia de formato. O teste da Emenda 8 em N = 100
   (`teste_q5_corrigida.sh`) rodava o comando direto, sem passar por essa função, e por isso não
   pegou o defeito.
3. A Emenda 8b, que estava na fila, foi parada antes de medir (00:14), porque rodaria o mesmo
   comando quebrado.

**Correção.** A expressão regular passou a ignorar o `query` que vem depois de um `|`
(`(?<!\| )bcftools query ...`). Verificações (`~/strobe_v3/teste_e8_correcao.sh`):

- testes unitários: 99 passam, com um teste novo para este caso
  (`test_query_que_le_da_entrada_padrao_fica_como_esta`);
- os comandos já medidos na campanha não mudaram: 396 comparados (11 queries x 6 escalas x
  2 formatos x 3 valores de threads), 396 idênticos ao que a função devolvia antes
  (`teste_e8_comandos.py`);
- a Q5 corrigida, passando pelo pipeline em N = 100, devolve 166.132 nos dois formatos, com cache
  frio e com cache quente (o mesmo valor do teste registrado na Emenda 8).

**Diagnóstico que cabe na memória.** `~/strobe_v3/diag_q5_seguro.py` grava em disco só as chaves
dos alelos singleton, em quatro conjuntos (DuckDB com `COUNT(*) = 1`; DuckDB com uma só amostra,
por `MIN(arquivo) = MAX(arquivo)`; bcftools com o comando original, que é o comando medido na
campanha; bcftools com o comando corrigido), compara os conjuntos e grava `resumo.csv`. Em N = 100
ele reproduz as quatro contagens (166.124, 166.133, 166.127, 166.132) e dá esta decomposição da
comparação medida: 25 alelos mudam de status (11 só no DuckDB, 14 só no bcftools, líquido 3):
9 em que o DuckDB conta duas linhas da mesma amostra (todos autossômicos: 8 em chr22:42,12 Mb e
1 em chr1:155,24 Mb, as regiões dos chamadores dedicados do DRAGEN), 10 que o comando original do
bcftools perde (8 em chrM, 2 em chrX), 5 que ele conta a mais (2 em chrM, 3 em chrX) e 1 de
representação (a inserção de chr22:42128936).

**Diferença para o que está no artigo.** O texto atual diz "28 alelos, 9 + 18 + 1", que veio do
`diag_conc.py`. Aquele script imitava a regra do bcftools com `query` e listas; este usa o próprio
comando medido (`view -i 'N_PASS(GT="alt")=1'`). Além disso, 28 alelos com diferença líquida de 3
não fecha a conta (soma e diferença teriam de ter a mesma paridade). O artigo passa a usar a
decomposição nova, lida de `resumo.csv` pelo `conferir_numeros.py`. Nos dois diagnósticos a causa
é a mesma: genótipo haploide em chrX e chrM perdido na junção, e linhas repetidas do lado Parquet.

**Segunda tentativa.** `~/strobe_v3/emenda8_r2.sh` (PID 560345, lançado às 00:19:32), nesta
ordem, com espera de 10 minutos de máquina quieta antes de cada fase cronometrada:

1. Q5 corrigida, cache frio, 6 escalas x 2 formatos x 3 repetições, sufixo `_q5c2`;
2. Emenda 8b: Q5 corrigida, cache quente, N = 3.202, 1 repetição, sufixo `_q5c_quente`;
3. diagnóstico em N = 3.202 com `diag_q5_seguro.py` (não cronometrado), saída em
   `diag_q5_3202.txt` e `diag_q5/N3202/resumo.csv`.

O diagnóstico foi para o fim porque não é cronometrado e não muda o que se mede. Os arquivos da
primeira tentativa (`*_q5c.csv`) ficam como estão. `figuras_artigo.py` passa a ler
`bcftools_raw_q5c2.csv`.

## Emendas 8 e 8b: execução (05/12/2026, 00h30 a 05h15)

**O que rodou.** A segunda tentativa terminou sem erro, na ordem prevista:

| Fase | Início | Fim | Arquivo |
|---|---|---|---|
| Q5 corrigida, cache frio (36 medidas) | 00:30:32 | 03:12:34 | `resultados/bcftools_raw_q5c2.csv` |
| Emenda 8b, cache quente, N = 3.202 (2 medidas) | 03:23:34 | 04:27:14 | `resultados/bcftools_raw_q5c_quente.csv` |
| Diagnóstico em N = 3.202 (não cronometrado) | 04:27:14 | 05:15:34 | `diag_q5/N3202/resumo.csv` |

**Validade.** As 38 medidas terminaram com código zero e resposta numérica. A carga fora do WSL
(`~/strobe_v3/carga_e8r2.py`, mesma janela do `carga_por_medida2.py`) ficou abaixo de 1 núcleo em
todas: média máxima 0,46, picos isolados de até 1,97. Nenhuma medida precisou ser repetida.

**Respostas.** O comando corrigido deu a mesma resposta em VCF.gz e BCF, nas três repetições e
com cache quente: 166.132, 268.361, 396.878, 574.554, 799.591 e 923.592 singletons (N = 100 a
3.202). A diferença para o DuckDB (`COUNT(*)`) passou de −3, +11, +24, +7, +28, +34 (comando
original) para −8, −13, −16, −20, −11, −12.

**Tempo em N = 3.202 (mediana de 3, cache frio).** VCF.gz 1.164,0 s (original 1.696,7 s; 1,46
vez) e BCF 790,6 s (original 1.346,6 s; 1,70 vez). Cache quente: 1.130,8 s e 778,1 s (0,97 e
0,98 do tempo frio).

**Diagnóstico em N = 3.202.** DuckDB `COUNT(*)` 923.580; DuckDB por amostras distintas 923.592;
bcftools original 923.546; bcftools corrigido 923.592. Entre o DuckDB e o comando original, 146
alelos mudam de status (90 só no DuckDB, 56 só no bcftools; líquido +34): 12 que o DuckDB não
conta por ter duas linhas da mesma amostra (todos autossômicos: 6 em chr16:173.548 a 177.069,
*HBA2* e *HBA1*; 1 em chr1:155.238.215, *GBA1*; 5 em chr22:42.126.877 a 42.129.910, *CYP2D6*;
genes conferidos no Ensembl), 90 que o comando original perde (63 em chrM, 27 em chrX) e 44 que
ele conta a mais (35 em chrX, 9 em chrM); nenhum de representação. Depois da correção, o DuckDB
`COUNT(*)` fica 12 abaixo do bcftools, e a contagem por amostras distintas coincide com ele.

**No artigo (versão 42 da página de leitura).** Os valores do comando corrigido substituem os do
original nas Figuras 2, 3A e S1 e no texto; os do original continuam em `bcftools_raw.csv` e
são citados nos Métodos (2.3), nos Resultados (3.3) e nas limitações. Arquivos copiados sem
alteração para `dados_v3_previa/`: `bcftools_raw_q5c2.csv`, `bcftools_raw_q5c_quente.csv`,
`q5_diagnostico_N100.csv` e `q5_diagnostico_N3202.csv` (os dois `resumo.csv`). O
`conferir_numeros.py` passou de 121 para 130 conferências, todas encontradas no texto. Mudaram
com a Q5: faixa de vezes em VCF.gz (136 a 2.068 → 126 a 2.068), expoentes máximos (1,57 → 1,49
em VCF.gz; 1,69 → 1,60 em BCF), tempo das onze consultas (3,0 h → 2,8 h; 2,0 h → 1,8 h) e razão
quente/frio máxima do bcftools (1,04 → 1,03). As 47 comparações idênticas em 66 não mudaram.

**Correções de texto feitas na mesma passada, sem relação com a emenda.** Duas frases não
conferidas traziam valores antigos do DuckDB em 3.202 amostras: "0.5 to 12 s" no resumo (o
correto é 0,6 a 12 s) e "0.5 to 5.1 s" nas três consultas de controle de qualidade (0,6 a
5,3 s). A frase "BCF had a similar or larger exponent" ganhou a exceção da Q10 (1,22 em BCF
contra 1,36 em VCF.gz). As três passaram a ter conferência automática.

## Texto depois da campanha: versões 43 a 45 da página de leitura (05/12/2026)

Nenhuma medida nova. Mudanças só de apresentação e de texto:

- **Marca PREVIEW e nota de revisão.** As seis figuras foram refeitas sem a marca (o `valores.json`
  saiu idêntico ao da versão 42) e a nota de revisão saiu do topo de `fonte_artigo.md`; o texto
  dela está em `campanha_v3/nota_de_revisao_removida_20261205.md`.
- **Tamanho em disco e índices.** A frase dos Métodos dizia que o tamanho incluía os índices, com
  um marcador para o autor confirmar. O `tamanho.csv` mostra que os valores do artigo (7,87; 10,44;
  6,83 e 6,48 GB) são os dos arquivos de dados, sem os índices. A frase foi corrigida: em 3.202
  amostras os índices somam 0,77 GB nos VCF.gz por amostra e menos de 1 MB em cada arquivo joint
  (0,66 MB no VCF.gz e 0,64 MB no BCF). Os valores entraram no `valores.json`
  (`tamanho_indices_N3202`) e ganharam conferência (131 no total).
- **Datas de acesso.** As quatro referências de página web foram abertas e conferidas em
  05/12/2026 e ganharam a data de acesso (`dados/references_extra.bib`). O endereço da IDT do
  rascunho de junho devolvia erro 404 e foi trocado pelo da página atual do produto.
- **Itens para o autor.** De 15 para 10.

**Itens do autor resolvidos em seguida (versões 46 e 47).**

- **Volume de exomas (Introdução).** A frase sem fonte foi trocada por séries publicadas de
  laboratório único, de 500 a 3.040 exomas, conferidas no PubMed em 05/12/2026 (PMID 33258288,
  25326635 e 26633542; entradas em `dados/references_extra.bib`). As referências passaram a 33.
- **Arquivo Suplementar S1.** `suplementar/Supplementary_File_S1_Queries.md` traz o SQL e o
  comando bcftools das onze consultas, extraídos de `scripts/pipeline_noite.py` por
  `codigo/gerar_suplemento_consultas.py` (só leitura na pasta da campanha; o lançador é
  `~/strobe_v3/gerar_s1.sh`). Inclui os dois comandos da Q5 (o da Emenda 8 e o original) e os
  programas `q5_singletons.awk` e `q10_idr.py`, sem os comentários. O
  `codigo/conferir_suplemento_consultas.py` rodou o texto do suplemento, como impresso, na coorte
  de 100 amostras (joint VCF.gz): as 23 respostas (11 do DuckDB, 12 do bcftools) saíram iguais
  às registradas (`suplementar/conferencia_S1_N100.txt`). Não é medida de tempo e não entra em
  nenhuma figura. O `conferir_numeros.py` passou a 132 conferências.
- **Varredura de threads (versão 48).** `resultados/varredura_threads.csv` (Emenda 4) foi copiado
  sem alteração para `dados_suplementares/` (mesmo SHA-256, início `247f272b`) e virou o
  Supplementary Data S4, citado nos Métodos (2.4). Os números da frase (16 threads no DuckDB,
  7,7 s contra 60,1 s; 2 no bcftools, com 4 a 16 a até 4% de 2; 2 no merge; 16 processos na
  conversão) passaram a ser conferidos contra o arquivo, com a mesma regra de escolha da campanha
  (até 5% do mínimo, vence o menor). O `conferir_numeros.py` passou a 137 conferências.
- **Frase dos alelos frequentes (versão 49).** Trocada por exemplos com três referências conferidas
  no PubMed (PMID 16001361, 31160754 e 9017939). As referências passaram a 36.
- **Declaração de autoria (versão 50).** O autor confirmou os papéis (CRediT) e mandou tirar o
  lembrete; a aprovação de cada coautor antes da submissão fica por conta dele.
- **Financiamento (versão 51).** O autor declarou que o financiador não teve papel no estudo; a
  frase padrão da revista foi acrescentada. Nenhum nome ou número de projeto interno foi informado.
- **Repositório (versão 52).** Criado pelo autor como privado em 05/12/2026:
  `github.com/gbbarra/genomic-lakehouse-1kg-benchmark`, commit inicial `199ad61` (135 arquivos:
  resultados, suplementos, scripts das figuras, figuras, código e protocolo da campanha, README em
  inglês). De dentro da pasta, os scripts refizeram `valores.json` e as seis figuras idênticos aos
  do artigo. Ficaram fora o manuscrito e dois scripts com caminho pessoal. Licença e citação em
  aberto. Tornar público (ou dar acesso aos revisores) ao submeter.
- **Declaração de IA (versão 53).** O autor confirmou que a única ferramenta foi o Claude (Anthropic),
  pelo Claude Code.
- **Agradecimentos e conflito de interesse (versões 54 e 55).** A pedido do autor, os agradecimentos
  ficaram sem a lista de contribuições e ganharam dois nomes; ele confirmou que as pessoas citadas
  concordam e que não há outro conflito além do vínculo com o Sabin. Não resta nenhum marcador
  [AUTHOR TO CONFIRM] no texto.
- **Primeira frase da Introdução (versão 57).** A afirmação sem fonte sobre teste de primeira linha
  foi ajustada ao que a diretriz do ACMG de 2021 sustenta (PMID 34211152, conferida no PubMed); o
  trecho de câncer hereditário saiu. As referências passaram a 37.
- **Suplemento enxuto (versão 58).** A pedido do autor, o material suplementar da revista ficou só
  com Métodos e Resultados suplementares e as Figuras S1 e S2. O texto das consultas (antes Arquivo
  Suplementar S1, agora `suplementar/queries.md`, regenerado e conferido de novo, 23 de 23) e os
  quatro arquivos de dados (antes Supplementary Data S1 a S4) passaram a ser citados como arquivos
  do repositório, listados na declaração de dados. Os quatro arquivos ganharam versão em inglês
  (`codigo/traduzir_arquivos.py`; os originais não mudaram). Repositório no commit `71dbb5d`.
- **Arquivos grandes e margem do exoma (versão 59).** Os VCF, joint e Parquet não são depositados:
  o registro da AWS traz a reanálise DRAGEN com licença "TBD". O README do repositório explica a
  reconstrução e declara que o passo de baixar e recortar o exoma não tem script e que o arquivo de
  regiões (`Chamada-IDT_Exome_v2-p50.bed`) não está incluído. O autor confirmou que esse arquivo tem
  margem de 50 bases; os Métodos (2.1) passaram a dizer "padded by 50 bp".
- **Script de recorte do exoma (05/12/2026).** O script original (Mac, 24/05/2026) não foi achado. O
  `campanha_v3/recortar_exoma.sh` do repositório foi reescrito a partir do comando gravado no cabeçalho
  dos VCF (`bcftools view -R Chamada-IDT_Exome_v2-p50.bed -O z`). Teste na amostra HG00096: o arquivo
  baixado do bucket bateu com o md5 publicado e os 49.379 registros recortados saíram idênticos aos
  do arquivo da campanha (bcftools 1.22 aqui, 1.23.1 no original). O laço de download não foi
  rodado de ponta a ponta: dentro do WSL o download falhou por erro de rede (SSL). Os dois arquivos
  de regiões também foram para o repositório, por decisão do autor.
- **Duas frases corrigidas (versão 60).** Na Seção 3.1 saiu "In this preview", resto da campanha em
  andamento. Na Seção 3.7, "All eleven were established population-specific alleles" (afirmação sem
  fonte sobre os onze) virou "They included well-known population-specific alleles…", remetendo aos
  Resultados Suplementares, onde estão as três referências. A versão em português acompanhou.


- 05/12/2026 (versão 61): incluído o autor Daniel C. Cardoso depois de Amanda M. R. Lamas; CRediT: Conceptualization, Methodology, Validation, Investigation, Writing – review & editing (no inglês e no português).
- 06/12/2026 (versão 63): título novo ("A genomic lakehouse for querying and updating a clinical-scale exome cohort locally: benchmarking Parquet and DuckDB against joint VCF/BCF files and bcftools on 3,202 exomes"); Introdução: a justificativa passou de "poucos laboratórios mantêm servidor" para infraestrutura de TI não feita para bioinformática e dependência de outros setores, com Kadri et al. 2022 (J Mol Diagn, PMID 35189355); Discussão: "no dedicated server, cluster, or database administration". 38 referências.
- 06/12/2026 (versão 65): correções rápidas da revisão simulada (submissao/revisao_por_pares_20261206.md): destaque 2 reescrito (concordância por resposta, não por alelo); Discussão "0.6 to 12 s"; "mean ± SD of 40 batches"; "flagged" em vez de "placed outside"/"misclassified"; título da seção de IA conforme o guia; Agradecimentos antes das Referências; revistas abreviadas (LTWA) em montar_artigo.py; notas de rodapé retiradas das Figuras 4, S1 e S2; subtítulo da S2C; legenda no painel 2C; convenção de sinal na legenda da 3A; submissao/highlights.docx e cover_letter.docx.

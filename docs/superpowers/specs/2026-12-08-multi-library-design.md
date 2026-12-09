# Desenho: várias bibliotecas da mesma espécie

Data: 2026-12-08. Estado: **aprovado em 2026-12-08**.

## Por quê

Hoje o `classify` recebe um BAM, e os limites de cada locus saem da cobertura dele. Várias
bibliotecas geram listas com coordenadas diferentes, que não se comparam. Queremos um catálogo
único de loci, em que cada biblioteca é medida, para comprovar presença e ver mudanças. A
ferramenta serve a qualquer pergunta: não presume um desenho experimental.

## Objetivos

- Catálogo de loci comum a todas as bibliotecas.
- Medidas e assinaturas de cada biblioteca em cada locus.
- Estado de presença por biblioteca.
- Matriz de contagens para análise diferencial externa.
- `qc`, `mapping`, `mirna`, `classify` e `report` em lote, a partir da mesma planilha.
- Relatório HTML com todas as bibliotecas, incluindo ping-pong e phasing de cada uma.

## Não objetivos

- Estatística entre tratamentos (DESeq2 ou outra fica fora).
- Mudar o resultado de qualquer comando com uma biblioteca só.

## Anti-objetivos

- A biblioteca mais profunda decidir o catálogo.
- Um locus específico de um tratamento desaparecer por diluição.
- Falta de sinal ser lida como evidência contra a classe.

## Abordagens consideradas

| Caminho | Ganha | Perde |
|---|---|---|
| A. Juntar tudo (como no ShortStack; Axtell, 2013) | simples | locus de um só tratamento se dilui |
| B. Cada biblioteca separada, depois unir | preserva o específico | loci fracos somem; união emenda vizinhos |
| **C. Por grupo, depois unir** | preserva o específico e reduz ruído com réplicas | precisa unir intervalos |

**Escolhido por você: C.**

## Decidido com você

- Entrada por planilha, com grupo opcional. Sem grupo, tudo é um grupo só.
- Cada biblioteca pesa igual dentro do grupo.
- Saídas: catálogo, tabela por biblioteca, matriz de contagens.
- Estatística fora da ferramenta.
- Todas as etapas em lote; `--samples` no `classify` em vez de um comando novo.
- Relatório HTML nesta versão, com ping-pong e phasing desenhados por biblioteca.
- Três estados por locus e biblioteca: **ausente**, **detectado** (≥ 10 reads **e** ≥ 1 RPM),
  **confirmado** (detectado e com a mesma classe). Não confirmado se divide em **discordante**
  e **sem como avaliar**.
- Valores configuráveis e não calibrados.

## Minhas decisões (confira)

### 1. Planilha e comandos

`--samples` em cada comando, alternativo à entrada de uma biblioteca (nunca os dois juntos).

```
srnaprofiler.py qc       --samples amostras.tsv            -p estudo -o qc/
srnaprofiler.py mapping  --samples qc/estudo.samples.tsv   -g genoma.fa --ncrna-db rfam -p estudo -o map/
srnaprofiler.py mirna    --samples map/estudo.samples.tsv  -g genoma.fa --engine ... --species ... -p estudo -o mirna/   # opcional
srnaprofiler.py classify --samples mirna/estudo.samples.tsv -g genoma.fa -p estudo -o res/
srnaprofiler.py report   --catalog res/estudo.catalog.tsv  -o res/
```

**Planilha** (tabulada, com cabeçalho): `sample` (único; vira o prefixo dos arquivos da
amostra) e as colunas que a etapa usa. Cada etapa grava `<prefix>.samples.tsv` no seu `-o`, com
as colunas anteriores mais as que produziu, em caminhos absolutos. Caminhos relativos na
planilha de entrada valem a partir da pasta dela.

| Etapa | Lê | Acrescenta |
|---|---|---|
| (você) | | `sample`, `reads`, opcionais `reads2`, `group` |
| `qc` | `reads`, `reads2` | `raw_reads`/`raw_reads2` (originais); `reads`/`reads2` passam a ser os aparados; `fastp_json` |
| `mapping` | `reads`, `reads2` | `bam`, `ncrna_bam` |
| `mirna` | `reads` | `mirna_bed` |
| `classify` | `bam`, `group`, `ncrna_bam`, `mirna_bed` | nada (grava os caminhos no `run.json`) |

Pode-se entrar em qualquer ponto: quem já tem BAMs escreve só `sample`, `bam` e `group`.

**Execução em `qc`, `mapping` e `mirna`:**
- uma amostra por vez, com todos os threads; índice do genoma construído uma vez;
- mesmos parâmetros para todas; adaptador e `--random-ends` em `auto` são detectados por
  amostra, e o relatório e o log mostram o que foi detectado em cada uma, com aviso se diferirem;
- se uma falhar, as outras continuam; no fim lista as falhas, deixa-as fora da planilha de saída
  e termina com erro;
- `--skip-existing` pula amostras concluídas com os mesmos parâmetros.

**`classify --samples`:** aceita `--config`, `--mincov`, `--pad`, `--organelle-contigs`,
`--annotation`, `--mirna-loci` e `--threads`; `--sam` e `--norm` não se aplicam. Todos os BAMs
precisam ter as mesmas referências (nome e tamanho), senão é erro antes de qualquer cálculo.

### 2. Catálogo

1. Em cada grupo, as bibliotecas viram uma **média**: cada read da biblioteca *i* pesa
   `(1/NH) × M / (n × T_i)`, onde `T_i` é o tamanho ponderado da biblioteca, `M` a média dos
   `T_i` do grupo e `n` o número de bibliotecas.
2. Nessa média roda a mesma chamada de loci do `classify` (ilhas, fusão, aparo, piso).
3. Os intervalos de todos os grupos que se sobrepõem são unidos. A coluna `merged_from` diz
   quantos intervalos formaram cada locus, para achar emendas suspeitas.

**Consequência a aceitar:** com a média, um grupo de uma biblioteca dá exatamente o resultado
de hoje, e o piso de 20 reads significa o mesmo com 2 ou 20 réplicas. Em troca, réplicas
reduzem o ruído, mas **não recuperam locus abaixo do piso**. Somar em vez de fazer a média
recuperaria alguns, ao custo de um piso que muda com o número de réplicas.

### 3. Classe

- **Por grupo:** as regras atuais aplicadas à média do grupo, nos limites do catálogo.
- **No catálogo:** a classe comum aos grupos em que o locus foi detectado (em ao menos uma
  biblioteca do grupo). Se discordam, `variable`, com a classe de cada grupo listada. Mudança de
  classe entre tratamentos é resultado, não erro.
- **Confirmado** compara a biblioteca com a classe do **seu grupo**.
- **Discordante:** a biblioteca tem outra classe, sem marca de revisão.
- **Sem como avaliar:** qualquer outro detectado não confirmado (`ambiguous` ou revisão).
- `ambiguous` nunca confirma.
- **miRNA** vem do BED, não das assinaturas: fica só como ausente ou detectado.
- **Ressalva:** os testes de composição e fita contam sequências distintas, e a média de um
  grupo reúne as de todas as réplicas. Um grupo grande tem mais poder estatístico que uma
  biblioteca sozinha, então parte dos "sem como avaliar" virá disso. Conferir nos dados reais.

### 4. Outras opções

- Os BEDs da coluna `mirna_bed` e de `--mirna-loci` são unidos (intervalos sobrepostos
  viram um). Um miRNA predito numa só biblioteca vale para o catálogo todo.
- `--annotation` aplica-se ao catálogo e continua sem mudar classe.
- `ncrna_bam` gera `ncrna_fraction` por biblioteca; marca revisão, como hoje.
- Presença configurada no YAML: `presence: {min_reads: 10, min_rpm: 1.0}`, em reads ponderados
  por 1/NH.

### 5. Saídas

| Arquivo | Conteúdo |
|---|---|
| `.catalog.tsv` e `.catalog.gff3` | locus, classe, classe por grupo, `merged_from`, detectado/confirmado/discordante (total e por grupo), anotação |
| `.groups.tsv` | uma linha por locus e grupo, com as mesmas colunas de medida do `clusters.tsv` |
| `.libraries.tsv` | o mesmo por biblioteca, mais `state` |
| `.counts.tsv` | locus × biblioteca, reads ponderados por 1/NH **arredondados** (o DESeq2 exige inteiros; Love et al., 2014) |
| `.run.json` | parâmetros, classes ativas, tamanho de cada biblioteca |

A matriz inclui contagens abaixo do limite de detecção: o limite afeta só o estado.

### 6. Relatório HTML

Gerado pelo `report` a partir das saídas do `classify --samples` (`report --catalog`), num único
arquivo, como hoje. O relatório de uma biblioteca não muda.

- **Visão geral:** reads e perfil de tamanho por biblioteca; semelhança entre bibliotecas
  (correlação de Spearman de log2(RPM + 1) nos loci do catálogo); loci por classe e por grupo.
- **Tabela de loci:** classe, detectados/confirmados por grupo; filtros "só em um grupo",
  "classe varia" e "tem discordante".
- **Página do locus:**
  - estado de cada biblioteca, separadas por grupo;
  - RPM, um ponto por biblioteca;
  - por biblioteca, em faixas alinhadas: cobertura, tamanhos, **ping-pong e phasing**, na mesma
    escala do eixo x; no eixo y, ping-pong e phasing normalizados por biblioteca, com o número
    de pares ou reads à vista, para um perfil de poucos reads não parecer forte;
  - figuras restantes (logo, sequências principais, extremidades) por grupo, com seletor.
- **Tamanho do arquivo:** a cobertura por biblioteca usa 100 faixas em vez de 400.
  Estimativa minha, não medida: cerca de 80 MB com 3.000 loci e 6 bibliotecas, acima do aviso
  atual de 50 MB. Medir na implementação; `--max-detail` continua limitando os loci detalhados,
  e o padrão no modo `--catalog` deve ser reduzido se o arquivo ficar pesado no navegador.
- O relatório precisa dos BAMs: o `classify` grava os caminhos no `run.json`.
- Testar num navegador de verdade (o JavaScript atual só foi testado num simulador).

## Restrições

- Memória: juntar um grupo grande carrega os reads de todas as suas bibliotecas por cromossomo.
  Alinhamentos idênticos (posição, fita, sequência) devem ser colapsados somando pesos, e o
  limite de threads precisa considerar o grupo inteiro.
- Colapsar não pode alterar nenhuma medida em relação a processar read a read
  (`multimap_frac` conta linhas de alinhamento).
- Sem dependências novas.

## Como saber que funcionou

- Uma biblioteca na planilha: mesmos loci, medidas e classes do `classify`.
- Duas cópias da mesma biblioteca: mesmos loci e classes.
- Multiplicar a profundidade de uma biblioteca (cada read repetido) não muda o peso dela:
  o perfil em RPM da média do grupo fica igual. (Corrigido no plano: o catálogo ainda pode
  mudar, porque o piso de 20 reads é medido na profundidade média do grupo, como hoje depende
  da profundidade da biblioteca.)
- Locus presente só em um grupo aparece no catálogo, ausente no outro.
- Teste em dados reais com réplicas (mosca e *Arabidopsis*): proporção de loci em que as
  réplicas concordam, usada depois para calibrar 10 reads e 1 RPM.

## Fica para quem implementar

Estrutura dos módulos, como representar o peso por read e a ordem dos testes.

## Referências

Axtell, M. J. (2013). ShortStack: Comprehensive annotation and quantification of small RNA genes. *RNA*, 19(6), 740–751. https://doi.org/10.1261/rna.035279.112

Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550. https://doi.org/10.1186/s13059-014-0550-8

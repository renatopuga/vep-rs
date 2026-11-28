# vep-rs
Anotando Rápido com vep-rs


Prática de **90 minutos**, em quatro partes, no **terminal Bash do Google Colab**. A entrada é o `filtered.vcf.gz` de uma chamada somática em GRCh37/hg19. Você vai localizar um alelo no VCF, executar o `vep-rs` e descobrir por que uma troca de base recebe descrições diferentes na proteína.

| Parte | Minutos | Pergunta |
|---|---:|---|
| 1 · Ler o VCF | 15 | Qual chamada passou pelos filtros? |
| 2 · Anotar | 25 | O que o VEP acrescentou à chamada? |
| 3 · Comparar os transcritos | 25 | Quantas descrições correspondem ao mesmo alelo? |
| 4 · Revisar e entregar | 25 | O que mostram as leituras do tumor e do normal? |

## Abrir o terminal e obter a aula

Abra um notebook em branco no [Google Colab](https://colab.research.google.com/), clique em **Conectar** e em **Terminal** (`>_`) no canto inferior esquerdo. O ambiente padrão de CPU é suficiente. Cole os comandos no terminal **sem o prefixo `!`**. [Orientação oficial do Colab](https://medium.com/google-colab/colab-terminal-is-now-free-for-all-users-9a10eaef2ca8)

**Com o GitHub da turma.** Copie a URL HTTPS do repositório desta aula em **Code → HTTPS**. Ao executar o bloco, cole a URL no terminal quando aparecer a pergunta.

```bash
cd /content
read -r -p 'URL HTTPS do GitHub desta aula: ' REPO_URL
```

```bash
git clone --depth 1 "$REPO_URL" vep-rs-colab-terminal
cd /content/vep-rs-colab-terminal
```

**Com o ZIP enviado pelo professor.** No painel **Arquivos**, faça upload de `vep-rs-colab-terminal.zip` para `/content`. Use este bloco se escolheu o ZIP.

```bash
cd /content
unzip -qo vep-rs-colab-terminal.zip
cd /content/vep-rs-colab-terminal
```

**Para acompanhar a aula**, prepare as ferramentas e escolha a entrada. Use o mesmo terminal nas quatro partes. O primeiro comando baixa cerca de 50 MB de referência e binário, além dos utilitários ausentes. O segundo cria uma pasta nova em `resultados/` e define os caminhos `VCF`, `FASTA`, `CACHE` e `SAIDA` para a sessão.

```bash
bash scripts/preparar.sh
source scripts/sessao.sh dados/filtered.vcf.gz
```

Se já tiver o `filtered.vcf.gz` gerado na aula anterior para o mesmo recorte, envie-o pelo painel **Arquivos** e use `source scripts/sessao.sh /content/filtered.vcf.gz` na segunda linha. O caminho exato aparece em **Copiar caminho**. O caso de referência usa WP043 como tumor e WP044 como normal pareado. [Dados públicos e roteiro de chamada](https://github.com/renatopuga/somatico/tree/1a30e28e3cd9646c7a7172a87efe530383b93d98)

> **Teste rápido do professor.** Na raiz do projeto, `bash scripts/testar_aula.sh` executa as quatro partes e confere o resultado do exemplo. Para testar outro arquivo, use `bash scripts/testar_aula.sh /content/filtered.vcf.gz`. O gabarito numérico pertence ao exemplo distribuído.

## 1 · Ler o VCF | 15 min

O cabeçalho informa quais amostras ocupam as colunas finais. Nos registros, `CHROM` e `POS` localizam a chamada na referência, `REF` é a sequência de referência e `ALT` a alternativa observada. `FILTER=PASS` indica que o sítio passou pelos filtros do caller. Um ponto em `FILTER` indica filtro ainda não aplicado.

```bash
bcftools query -l "$VCF"
bcftools view -h "$VCF" | awk '/^##(tumor_sample|normal_sample)=|^##contig=<ID=(chr)?9,|^#CHROM/'
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\n' "$VCF" |
    awk 'BEGIN {print "CHROM\tPOS\tREF\tALT\tFILTER"}
         NR <= 10 {print}
         $5 == "PASS" {aprovadas++}
         END {printf "Registros: %d | PASS: %d\n", NR, aprovadas+0}'
```

**Confira** se aparecem WP043 e WP044. O exemplo traz quatro registros e um PASS. **Anote** a coordenada, REF e ALT desse registro. Escolha uma das outras linhas e identifique o motivo de filtragem.

## 2 · Rodar o vep-rs | 25 min

O **FASTA** contém as bases do cromossomo. O **cache** contém os modelos dos genes, éxons e transcritos. Os dois correspondem a GRCh37. O script `entrada.py` confere se o VCF cabe no modelo da aula e ajusta o nome `chr9` para `9` quando necessário.

O bloco abaixo roda no terminal como uma única etapa. Os parênteses permitem interromper a etapa se houver erro e manter o terminal aberto. A normalização pode deslocar indels, por isso conferimos também a posição final.

```bash
(
set -euo pipefail
# Padroniza chr9 / 9 e confere a cobertura do modelo.
python3 scripts/entrada.py "$VCF" "$SAIDA/entrada.vcf" --escopo "$ESCOPO"

# Seleciona os sítios PASS e interrompe se REF divergir do FASTA.
bcftools view -f PASS -Ou "$SAIDA/entrada.vcf" |
    bcftools norm -f "$FASTA" -c e -Ov -o "$SAIDA/normalizado.tmp.vcf"
# A normalização de um indel pode deslocar a posição. Confira o intervalo final.
python3 scripts/entrada.py "$SAIDA/normalizado.tmp.vcf" "$SAIDA/pass.normalizado.vcf" --escopo "$ESCOPO"

# Acrescenta a cada alelo as consequências nos transcritos sobrepostos.
.ambiente/bin/vep \
    --input_file "$SAIDA/pass.normalizado.vcf" --output_file "$SAIDA/anotado.vcf" \
    --assembly GRCh37 --fasta "$FASTA" --json_cache "$CACHE" --offline \
    --format vcf --vcf --check_ref --distance 0 --fork 2 --no_stats \
    --symbol --biotype --numbers --hgvs --protein --transcript_version --allele_number \
    --fields 'Allele,ALLELE_NUM,Consequence,IMPACT,SYMBOL,Gene,Feature_type,Feature,BIOTYPE,EXON,INTRON,HGVSc,HGVSp,Protein_position,Amino_acids' \
    --force_overwrite
)
```

| Opção | O que observar |
|---|---|
| `bcftools view -f PASS` | Seleciona os registros com status PASS. |
| `bcftools norm -f ... -c e` | Normaliza indels e interrompe a execução se REF divergir do FASTA. |
| `--vcf --symbol --hgvs` | Grava a anotação no VCF e pede símbolo do gene e descrições no transcrito e na proteína. |
| `--json_cache --offline` | Usa os modelos de transcritos locais. |
| `--allele_number` | Relaciona cada bloco anotado ao índice do ALT no registro de origem. |

**Confira** a mensagem final do VEP. Registre quantos registros ele processou e quantas consequências escreveu. O exemplo gera `pass.normalizado.vcf` e `anotado.vcf` na pasta indicada por `$SAIDA`. [vep-rs 1.0.0](https://github.com/natera-open-source/vep-rs/releases/tag/v1.0.0) · [Manual do bcftools](https://samtools.github.io/bcftools/bcftools.html)

## 3 · Abrir o CSQ e comparar transcritos | 25 min

O VEP adiciona `CSQ` à coluna `INFO`. Uma vírgula separa anotações, e a barra vertical `|` separa campos de uma anotação. A ordem desses campos está na própria linha `##INFO=<ID=CSQ,...>`. Observe o cabeçalho e depois a versão em tabela. [Formato do Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/vep_formats.html)

```bash
bcftools view -h "$SAIDA/anotado.vcf" | grep '^##INFO=<ID=CSQ,'
bcftools query -f '%INFO/CSQ\n' "$SAIDA/anotado.vcf" | sed -n '1p' | tr ',' '\n'
python3 scripts/tabelas.py "$SAIDA"
cut -f5-11 "$SAIDA/anotacoes.tsv" | sed -n '1,10p'
```

| Campo | Leitura |
|---|---|
| `SYMBOL` e `Feature` | Nome do gene e identificador com versão do transcrito (`ENST...` neste caso). |
| `Consequence` e `IMPACT` | Efeito molecular previsto e categoria de impacto atribuída pelo anotador. |
| `HGVSc` e `HGVSp` | Descrição no DNA codificante e na proteína, relativa à sequência identificada antes de cada descrição. |

**Exercício.** Localize `p.Val617Phe`, a troca de valina por fenilalanina na posição 617. Qual transcrito dá outra numeração? Confira as colunas `CHROM`, `POS`, `REF` e `ALT` em `anotacoes.tsv` para demonstrar que as linhas descrevem o mesmo alelo.

## 4 · Comparar tumor e normal e exportar | 25 min

A tabela `leituras.tsv` tem uma linha por amostra e por ALT dos sítios selecionados como PASS. `FILTRO_ALT` informa o status individual do alelo. Para o caso bialélico, calcule a frequência observada como `AD_alt / (AD_ref + AD_alt)`. `VAF_AD` traz essa divisão e `AF_caller` traz a estimativa registrada em `FORMAT/AF`. Multiplique a fração por 100 para obter a porcentagem.

```bash
cat "$SAIDA/leituras.tsv"
GENE=${GENE:-JAK2}
IMPACTO=${IMPACTO:-MODERATE}
awk -F '\t' -v gene="$GENE" -v impacto="$IMPACTO" \
    'NR == 1 || ($5 == gene && $8 == impacto && $12 == "PASS")' \
    "$SAIDA/anotacoes.tsv" > "$SAIDA/selecao.tsv"
awk 'END {print "Anotações selecionadas:", NR-1}' "$SAIDA/selecao.tsv"

bash scripts/empacotar.sh "$GENE" "$IMPACTO"
```

O filtro em `awk` usa as colunas 5 (`SYMBOL`), 8 (`IMPACT`) e 12 (`FILTRO_ALT`) de `anotacoes.tsv`. Para experimentar, rode `IMPACTO=HIGH bash scripts/04_revisar.sh` e observe quantas anotações restam. Depois rode `IMPACTO=MODERATE bash scripts/04_revisar.sh` para recuperar a seleção da atividade.

**Entrega.** Abra `resposta.txt` na pasta desta execução pelo painel **Arquivos**. Escreva a coordenada com a montagem, cite um transcrito com a alteração proteica e compare o suporte pelas leituras de tumor e normal. Salve e execute `IMPACTO=MODERATE bash scripts/04_revisar.sh` outra vez para incluir sua resposta. No mesmo painel, clique nos três pontos ao lado de `entrega.zip` e em **Fazer download**.

## VCF próprio

O cache padrão cobre **9:5021937–5126899 em GRCh37**. A montagem vem da referência usada na chamada. Para um exoma GRCh37 maior, extraia explicitamente a região e inicie outra execução com esse arquivo. O comando aceita os nomes `9` e `chr9` e lê o VCF sequencialmente.

```bash
bcftools view -t '9:5021937-5126899,chr9:5021937-5126899' \
    -Oz -o /content/jak2.filtered.vcf.gz /content/filtered.vcf.gz
source scripts/sessao.sh /content/jak2.filtered.vcf.gz
```

Repita as partes 1 a 4. Para os VCFs didáticos que também incluem os cromossomos 13 e 19, consulte a extensão no [guia do professor](docente/README.md). O guia inclui o gabarito, a origem dos arquivos e os passos para publicar esta pasta no GitHub.

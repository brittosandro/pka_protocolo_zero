# pka_protocolo_zero

Protocolo para o cálculo de pKa em água.

Este repositório calcula, para cada ácido, as energias da forma ácida (HA) e da forma básica (A⁻) em água, e reúne em uma tabela os dados usados no ajuste do pKa. O script faz tudo, da geometria `.xyz` até a tabela final.

Cada espécie é representada por **uma única estrutura**, sem busca conformacional e sem águas explícitas.

- [Em resumo: o que rodar](#em-resumo-o-que-rodar)
- [Conteúdo](#conteúdo)
- [Instalação](#instalação)
- [Como usar](#como-usar)
- [O que o script faz](#o-que-o-script-faz)
- [Arquivos de saída](#arquivos-de-saída)
- [Do resultado ao pKa](#do-resultado-ao-pka)
- [Resultados nas 82 moléculas](#resultados-nas-82-moléculas)
- [Teste externo e análises](#teste-externo-e-análises)
- [Limitações](#limitações)
- [Licença](#licença)

## Em resumo: o que rodar

| Passo | O que fazer | Resultado |
|---|---|---|
| 1 | Adicionar geometrias `.xyz` por ácido em uma pasta | Pasta de entrada |
| 2 | Rodar `calc_energias.py` | Cálculos, `relatorio.csv` e `fitting_data.csv` |
| 3 | Conferir `relatorio.csv` | Quais moléculas são utilizáveis |
| 4 | Rodar `prever_pka.py` | pKa previsto de cada molécula, com os parâmetros da base da dados usada nesse caso 82 |

O `calc_energias.py` tanto faz os cálculos quanto extrai os dados: o passo 2 já grava as tabelas ao final.

Para refazer os ajustes e as análises, do começo ao fim, siga o **[roteiro da pasta `analises/`](analises/README.md)**.

## Conteúdo

| Arquivo ou pasta | Descrição |
|---|---|
| `calc_energias.py` | Script principal: cálculos, conferências e extração dos dados |
| `ajustar_emod_gama_pka.py` | Ajusta E_mod e os polinômios de pKa a partir da tabela |
| `prever_pka.py` | Prevê o pKa de moléculas novas, com os parâmetros das 82 fixos |
| [`DADOS.md`](DADOS.md) | Origem e licença dos dados de terceiros |
| [`analises/`](analises/README.md) | Tudo o que é preciso para reproduzir as análises, com o roteiro na ordem de execução |
| `geometrias/` | Geometrias iniciais dos 82 ácidos |
| `dados/PKA74_exp.csv` | pKa experimental dos 82 ácidos |
| `resultados_82/` | Tabelas de referência das 82 moléculas |

## Instalação

O script funciona em Linux e precisa de:

| Programa | Versão usada | Como é encontrado |
|---|---|---|
| Python | 3 | O script principal só usa a biblioteca padrão |
| [xtb](https://github.com/grimme-lab/xtb) | 6.7.1 | Comando `xtb` no `PATH` |
| [CREST](https://github.com/crest-lab/crest) | 3.0.2 | Comando `crest` no `PATH` |
| [ORCA](https://www.faccts.de/orca/) | 6.0.1 | Variável de ambiente `ORCA` ou opção `--orca` |
| OpenMPI | a exigida pela sua versão do ORCA | Comando `mpirun` no `PATH` |

Informe o **caminho completo** do ORCA, necessário para rodar em paralelo. Para não repetir isso a cada sessão, coloque a linha no `~/.bashrc`:

```bash
export ORCA=/caminho/para/orca
```

A previsão (passo 4), o ajuste e as análises também precisam de `numpy` e `pandas`:

```bash
pip install -r requirements.txt
```

## Como usar

### Teste rápido

Na pasta do repositório, com três moléculas pequenas:

```bash
python3 calc_energias.py --xyz geometrias --saida resultados/teste --so h2o hno3 ch3cooh
```

As três devem terminar com status `OK`. Para conferir os valores, compare `resultados/teste/fitting_data.csv` com `resultados_82/fitting_data.csv`.

### Suas moléculas

O script pode ser chamado de qualquer pasta. O que importa são duas opções:

- `--xyz`: pasta onde **estão** as geometrias dos ácidos;
- `--saida`: pasta onde os resultados **serão gravados**. Ela é criada se não existir.

```bash
python3 calc_energias.py --xyz PASTA_COM_XYZ --saida PASTA_NOVA
```

Se você já estiver na pasta dos `.xyz`, as duas opções continuam necessárias. Use `.` para indicar a pasta atual:

```bash
cd PASTA_COM_XYZ
python3 /caminho/do/repositorio/calc_energias.py --xyz . --saida resultados
```

### Preparação das geometrias

- Um arquivo por molécula, com a **forma ácida**. A base é gerada pelo script.
- O nome do arquivo é o nome da molécula nas tabelas.
- Todos os `.xyz` da pasta são calculados. Deixe nela só os ácidos, ou escolha com `--so`.
- As subpastas não são lidas.
- A ordem dos átomos não importa.
- Se a molécula é flexível, comece do confôrmero de menor energia: o script não procura outros.

### Carga do ácido

A carga é lida do **fim do nome** do arquivo:

| Nome | Carga do ácido | Carga da base |
|---|---|---|
| `phenol.xyz` | 0 | −1 |
| `nh4+.xyz` | +1 | 0 |
| `hco3-.xyz` | −1 | −2 |

Um número antes do sinal não é lido como carga: `oxal2-.xyz` tem carga −1. Para cargas como +2 ou −2, ou nomes sem sinal, use um CSV com `--cargas cargas.csv`:

```csv
Molecule,charge
minha_molecula,2
```

As moléculas que não estão no CSV continuam seguindo a regra do nome.

### Todas as opções

| Opção | Padrão | Função |
|---|---|---|
| `--xyz PASTA` | obrigatória¹ | Pasta com os `.xyz` dos ácidos |
| `--saida PASTA` | obrigatória | Pasta de resultados |
| `--so MOL1 MOL2 ...` | todas | Calcula só estas moléculas (nome sem `.xyz`) |
| `--cargas ARQUIVO` | pelo nome | CSV com a carga dos ácidos |
| `--refazer` | desligada | Recalcula as que já têm resultado |
| `--so-tabelas` | desligada | Não calcula; só refaz os dois CSV |
| `--tentativas N` | 4 | Máximo de reotimizações por espécie para eliminar modos imaginários |
| `--procs N` | 6 | Processos do ORCA |
| `--maxcore MB` | 2200 | Memória do ORCA por processo |
| `--orca CAMINHO` | variável `ORCA` | Executável do ORCA |

¹ Dispensada com `--so-tabelas`.

O ORCA usa cerca de `procs × maxcore` de memória: 13 GB com os valores padrão. Ajuste os dois ao seu computador.

### Interromper, continuar e refazer

- **Continuar:** rode o mesmo comando. As moléculas prontas são puladas, e a que estava incompleta recomeça.
- **Moléculas com `FALHA`:** são repetidas automaticamente quando o comando é rodado de novo.
- **Moléculas com `REVISAR`:** não são repetidas sozinhas. Depois de ajustar a geometria, use `--refazer --so MOLECULA`.
- **Nada é apagado:** cálculos incompletos ou refeitos vão para `PASTA_DE_SAIDA/anteriores/`, com data e hora.
- **Proteção:** o script não grava em uma pasta com resultados de outro programa, nem deixa duas rodadas usarem a mesma pasta.

## O que o script faz

Para cada molécula:

```mermaid
flowchart TD
    A["Ácido (.xyz)<br/>confere formato, elementos e paridade dos elétrons"] --> B["xtb: --opt, --opt tight e --ohess<br/>GFN2-xTB/ALPB(água)"]
    B --> C{"Modo<br/>imaginário?"}
    C -- "sim: desloca e reotimiza" --> B
    C -- não --> D["Confere se alguma ligação mudou"]
    D --> E["ORCA: energia em r2SCAN-3c/SMD(água)"]
    E --> F["CREST --deprotonate<br/>escolhe a base de menor energia"]
    F --> G["Base: os mesmos passos do ácido"]
    G --> H["Identifica o H ácido e extrai os dados"]
    H --> I["fitting_data.csv<br/>relatorio.csv"]
```

1. **Confere a entrada.** Verifica o formato do `.xyz`, os elementos, átomos sobrepostos, a presença de H e se o número de elétrons é par.
2. **Otimiza o ácido** com GFN2-xTB/ALPB(água) e calcula as frequências, das quais vem a energia livre.
3. **Elimina modos imaginários.** Desloca a geometria ao longo do modo, reotimiza e refaz as frequências, até `--tentativas` vezes. A partir da segunda, usa deslocamentos maiores, nos dois sentidos, e critério `vtight`. Se nenhuma tentativa eliminar o modo, fica a estrutura mais próxima de um mínimo.
4. **Confere as ligações.** Se alguma foi criada ou desfeita na otimização, a molécula é marcada como `REVISAR`.
5. **Calcula a energia DFT** no ORCA, em r2SCAN-3c/SMD(água), na geometria do xtb.
6. **Gera a base** com o CREST e escolhe a estrutura de menor energia que seja mesmo o ácido menos um H, sem rearranjo. Avisa se houver outro sítio de desprotonação a menos de 3 kcal/mol.
7. **Repete os passos 2 a 5 para a base.**
8. **Identifica o H ácido e o átomo X** ao qual ele está ligado, comparando quantos H cada átomo pesado tem no ácido e na base.
9. **Extrai os dados** e grava as duas tabelas.

Um erro encerra só aquela molécula. Ela fica registrada como `FALHA`, com o motivo, e o cálculo segue para a próxima.

## Arquivos de saída

```text
PASTA_DE_SAIDA/
├── relatorio.csv                 status de todas as moléculas: confira primeiro
├── fitting_data.csv              dados para o ajuste (só OK e AVISO)
├── anteriores/                   cálculos incompletos ou refeitos, se houver
└── MOLECULA/
    ├── resultado.json            resultado desta molécula
    ├── ACIDcalc/                 cálculos do ácido
    └── BASEcalc/                 cálculos da base
```

Em `ACIDcalc/` e `BASEcalc/`, os arquivos principais são `xtbopt.xyz` (geometria final), `o_acid.out` ou `o_base.out` (frequências e energia livre) e `r2scan3c_acid.out` ou `r2scan3c_base.out` (ORCA). Cada cálculo de frequências fica guardado em `ohess_0/`, `ohess_1/` etc.

### `relatorio.csv`

| Status | Significado | Entra no `fitting_data`? |
|---|---|---|
| `OK` | Calculada sem ressalvas | Sim |
| `AVISO` | Utilizável; leia a coluna `avisos` | Sim |
| `REVISAR` | Restou um modo abaixo de −20 cm⁻¹ ou alguma ligação mudou | Não |
| `FALHA` | Um programa não terminou ou a entrada é inválida | Não |

| Coluna | Conteúdo |
|---|---|
| `carga_acido` | Carga usada para o ácido |
| `H_acido`, `X`, `X_indice` | Número do H ácido, elemento X e número de X no `.xyz` do ácido, a partir de 1 |
| `reotimizacoes_acido`, `reotimizacoes_base` | Quantas reotimizações foram feitas |
| `menor_freq_acido`, `menor_freq_base` | Menor frequência final, em cm⁻¹ (negativa: modo imaginário) |
| `outro_sitio_kcal` | Distância até o segundo melhor sítio de desprotonação, em kcal/mol (GFN2) |
| `avisos` | Ressalvas ou motivo da falha |
| `minutos` | Tempo de cálculo |

### `fitting_data.csv`

| Coluna | Conteúdo |
|---|---|
| `ACID Energy`, `BASE Energy` | Energia r2SCAN-3c/SMD, em hartree |
| `ACID GFN`, `BASE GFN` | Energia total GFN2-xTB/ALPB, em hartree |
| `ACID GFN GIBBS`, `BASE GFN GIBBS` | Energia livre GFN2-xTB/ALPB, em hartree |
| `ACIDcalc_missing_atom_charge` | Carga do H ácido, no ácido |
| `ACIDcalc_bonded_atom_charge` | Carga de X, no ácido |
| `BASEcalc_bonded_atom_charge` | Carga de X, na base |
| `Delta_wbo` | BO: ordem de ligação de **Mayer** da ligação H–X no ácido |

Apesar do nome, `Delta_wbo` não é uma variação de ordens de Wiberg: contém a ordem de Mayer, chamada de BO nas equações abaixo.

## Dos resultados eletrônicos à energia livre e ao pKa previsto

As energias do `fitting_data.csv` levam ao pKa em três etapas:

1. **Correção eletrônica:** o termo $`E_{mod}`$ aproxima a energia do GFN2-xTB da energia do DFT.
2. **Energia livre:** as energias de Gibbs da base e do ácido produzem as variáveis Γ e Γ corrigido.
3. **pKa previsto:** polinômios ajustados aos pKa experimentais convertem Γ em pKa.

Em todas as equações, Δ é o valor da base (A) menos o do ácido (HA), e X é o átomo que perde o próton.

### 1. Correção eletrônica: E_mod

A energia de Gibbs é calculada com GFN2-xTB, um método rápido, mas menos preciso que o DFT. Pracht e Grimme ([2021](https://doi.org/10.1021/acs.jpca.1c03463)) propuseram corrigir a parte eletrônica com um termo que depende de ordens de ligação e de cargas atômicas. Este protocolo (protocolo_zero) usa uma adaptação desse termo ($E_{mod}$):

```math
E_{mod}=c_0 + c_1\,BO_{a}(X) + c_2\,q_a(X) + c_3\,q_b(X) + c_4\,q_a(H)
\qquad (1)
```

| Símbolo | Significado | Origem |
|---|---|---|
| $`BO_{a}`$ | Ordem de Mayer da ligação H–X no ácido (coluna `Delta_wbo`) | r2SCAN-3c/SMD |
| $`q_a(X)`$, $`q_b(X)`$ | Carga de X no ácido e na base | GFN2-xTB |
| $`q_a(H)`$ | Carga, no ácido, do H que será removido | GFN2-xTB |
| $`c_0`$ a $`c_4`$ | Coeficientes, em hartree | Ajuste às 82 moléculas (ou a outra base)|

Os coeficientes são obtidos por mínimos quadrados, para que $`E_{mod}`$ reproduza a diferença entre as energias de dissociação dos dois métodos:

```math
E_{mod}\approx\Delta E^{\mathrm{DFT}}-\Delta E^{\mathrm{GFN2}}
\qquad (2)
```

Aqui, $`\Delta E^{\mathrm{DFT}}`$ é calculada em r2SCAN-3c/SMD(água) e $`\Delta E^{\mathrm{GFN2}}`$, em GFN2-xTB/ALPB(água). **O pKa experimental não entra neste ajuste.** Com as 82 moléculas:

| $`c_0`$ | $`c_1`$ | $`c_2`$ | $`c_3`$ | $`c_4`$ |
|---|---|---|---|---|
| 0,247450 | 0,006775 | 0,016480 | 0,023903 | 0,077694 |

**Diferenças em relação ao termo original**

A equação de $E_{mod}$ inicialmente proposta por Pracht e colaborados apresenta a seguinte forma:

```math
E_{mod} = \epsilon(X) + k_1(X)\, \Delta BO_{ab}(X) + k_2(X)\, q_a(X) + k_3(X)\, q_b(X) + k_4(X)\, q_a(H).
\qquad (3)
```

Dessa forma todos os termos apresentam variações dependentes do sítio de desprotonação. Exemplos:

 - Para o sítio de desprotonação sendo carbono: X = C, então:

```math
E_{mod}^{C} = \epsilon(C) + k_1(C)\, \Delta BO_{ab}(C) + k_2(C)\, q_a(C) + k_3(C)\, q_b(C) + k_4(C)\, q_a(H).
\qquad (4)
```
 - Para o sítio de desprotonação sendo nitrogẽnio: X = N, então:

```math
E_{mod}^{N} = \epsilon(N) + k_1(N)\, \Delta BO_{ab}(N) + k_2(N)\, q_a(N) + k_3(N)\, q_b(N) + k_4(N)\, q_a(H).
\qquad (5)
```

Portanto as mudanças podem ser vistas como


| | Pracht e Grimme | Este protocolo |
|---|---|---|
| Ordem de ligação | ΔBO: soma das ordens de Wiberg de X no ácido menos a da base | Ordem de Mayer só da ligação H–X, no ácido |
| Coeficientes | Próprios de cada elemento X | Únicos para todos os elementos |
| Carga do H | Média dos H ligados a X | Só a do H que será removido |
| Solvente no DFT de referência | COSMO-RS | SMD |

Essas escolhas simplificam a equação, mas afetam a precisão. Em 177 moléculas da TR224, com o $`E_{mod}`$ e a CFER ajustados às mesmas 82, o MAD é 2,90 com a equação 1. Com a ordem de ligação, a carga do H e os coeficientes por elemento da fórmula original, é 1,92. A comparação completa está no [roteiro das análises](analises/README.md#5-a-fórmula-do-e_mod-é-o-que-mais-pesa).

### 2. Energia livre: Γ e Γ corrigido

A energia de Gibbs de cada espécie vem do cálculo de frequências do xtb (`--ohess`), na geometria otimizada:

```math
G^{\mathrm{GFN2}}=E^{\mathrm{GFN2}}+G^{\mathrm{RRHO}}
\qquad (6)
```

- $`E^{\mathrm{GFN2}}`$ é a energia total GFN2-xTB e já inclui a solvatação em água pelo modelo ALPB.
- $`G^{\mathrm{RRHO}}`$ reúne a energia de ponto zero e as contribuições térmicas e entrópicas de translação, rotação e vibração, a 298,15 K.
- Cada espécie é representada por uma única estrutura, sem média sobre confôrmeros.

A variável Γ é a diferença de energia livre dividida por $`RT\ln 10`$, o que a deixa sem unidade, na mesma escala do pKa:

```math
\Gamma=\frac{\Delta G^{\mathrm{GFN2}}}{RT\ln 10},
\qquad
\Delta G^{\mathrm{GFN2}}=G^{\mathrm{GFN2}}(\mathrm{A})-G^{\mathrm{GFN2}}(\mathrm{HA})
\qquad (7)
```

Somar $`E_{mod}`$ corrige a parte eletrônica e mantém a parte térmica do GFN2-xTB:

```math
\Gamma_{\mathrm{corr}}=\frac{\Delta G^{\mathrm{GFN2}}+E_{mod}}{RT\ln 10}
\qquad (8)
```

Os scripts usam $`RT\ln 10`$ = 1,3633 kcal/mol. O DFT entra somente pelo $`E_{mod}`$: a energia de Gibbs é sempre a do GFN2-xTB.

### 3. Do Γ ao pKa previsto

Pela termodinâmica, o pKa depende também da energia livre do próton em água:

```math
\mathrm{p}K_a=\frac{\Delta G+G(\mathrm{H^+})}{RT\ln 10}
\qquad (6)
```

$`G(\mathrm{H^+})`$ é a mesma para todos os ácidos e não está em Γ. Se os cálculos fossem exatos, o pKa seria uma reta em Γ, com inclinação 1 e termo independente $`G(\mathrm{H^+})/RT\ln 10`$. Como há erros sistemáticos no método e no modelo de solvente, a inclinação e o termo independente são ajustados aos **pKa experimentais** das 82 moléculas. Essa é uma relação de energia livre (FER, *free-energy relationship*).

São testados polinômios de grau $`n`$ = 1 a 6, com Γ e com $`\Gamma_{\mathrm{corr}}`$:

```math
\mathrm{p}K_a^{\mathrm{prev}}=\sum_{k=0}^{n}a_k\,\Gamma^{k}
\qquad (9)
```

| Nome | Grau | Polinômio |
|---|---|---|
| LFER | 1 | $`a_0+a_1\Gamma`$ |
| QFER | 2 | $`a_0+a_1\Gamma+a_2\Gamma^2`$ |
| CFER | 3 | $`a_0+a_1\Gamma+a_2\Gamma^2+a_3\Gamma^3`$ |
| 4FER | 4 | $`a_0+a_1\Gamma+a_2\Gamma^2+a_3\Gamma^3+a_4\Gamma^4`$ |
| 5FER | 5 | $`a_0+a_1\Gamma+a_2\Gamma^2+a_3\Gamma^3+a_4\Gamma^4+a_5\Gamma^5`$ |
| 6FER | 6 | $`a_0+a_1\Gamma+a_2\Gamma^2+a_3\Gamma^3+a_4\Gamma^4+a_5\Gamma^5+a_6\Gamma^6`$ |

Cada polinômio tem seus próprios coeficientes $`a_k`$. O recomendado é a LFER com $`\Gamma_{\mathrm{corr}}`$, que tem o menor erro na validação cruzada (ver [Resultados](#resultados-nas-82-moléculas)):

```math
\mathrm{p}K_a^{\mathrm{prev}}=0{,}76796\,\Gamma_{\mathrm{corr}}-151{,}9180
\qquad (8)
```

**Exemplo:** para a acetamida, $`\Gamma_{\mathrm{corr}}`$ = 216,47. A equação 8 dá pKa = 14,3, e o valor experimental é 15,0.

### Refazer o ajuste das 82

Este comando refaz as três etapas e mostra os coeficientes do $`E_{mod}`$ e das retas:

```bash
python3 ajustar_emod_gama_pka.py --dados resultados_82/fitting_data.csv --saida emod_gama_pka.csv
```

- Na tela aparecem também, para cada ajuste, R², MAD e RMSD de treinamento e de validação cruzada (ver [Resultados](#resultados-nas-82-moléculas)).
- Os valores por molécula são armazenados no CSV de saída. São dados do ajuste com todas as moléculas, ou seja, são os resultados do treinamento.
- O pKa experimental vem de `dados/PKA74_exp.csv`. Para outro conjunto, use `--exp` com um CSV de colunas `acid,pka_exp`.
- São necessárias pelo menos 10 moléculas com pKa experimental.

**O ajuste é refeito a cada execução.** Por isso, este script descreve o conjunto usado. Para moléculas novas, use `prever_pka.py`.

### Prever o pKa de moléculas novas

Depois de executar os cálculos com `calc_energias.py`, pode-se prever resultados para moléculas novas com:

```bash
python3 prever_pka.py --dados PASTA_NOVA/fitting_data.csv --saida PASTA_NOVA/previsao.csv
```

Os coeficientes do $`E_{mod}`$ e os polinômios vêm só das 82 moléculas, e as moléculas novas nunca entram no ajuste. O pKa recomendado, o da equação 8, está na coluna `pKa_LFER_corr`. A coluna `extrapolacao` marca as moléculas fora do intervalo de Γ das 82.

Se houver pKa experimental, acrescente `--exp ARQUIVO.csv`, com as colunas `acid,pka_exp`. O script calcula os erros e grava as métricas em `previsao_metricas.csv`.

## Resultados nas 82 moléculas

Na rodada de referência, de 24 de dezembro de 2026, 81 moléculas terminaram como `OK` e uma como `AVISO` (`phboron`). Nenhum modo imaginário restou. O cálculo levou cerca de 15 minutos em um computador com 31 GB de memória, um processador AMD Ryzen 7 2700 Eight-Core.

As métricas dos ajustes são de dois tipos:

- **Treinamento:** calculadas nas mesmas 82 moléculas usadas para ajustar E_mod e os polinômios. Medem a qualidade do ajuste, e não a capacidade de prever moléculas novas.
- **Validação cruzada (leave-one-out):** cada molécula é prevista por um modelo ajustado só com as outras 81, incluindo o E_mod. Estima o erro em moléculas semelhantes às do conjunto.

O teste em moléculas de fora do conjunto está na [seção seguinte](#teste-externo-e-análises). MAD e RMSD estão em unidades de pKa.

**Γ corrigido**

| Ajuste | R² (treinamento) | MAD (treinamento) | RMSD (treinamento) | R² (val. cruzada) | MAD (val. cruzada) | RMSD (val. cruzada) |
|---|---|---|---|---|---|---|
| LFER | 0,901 | 3,03 | 4,02 | 0,885 | 3,22 | 4,33 |
| QFER | 0,901 | 3,04 | 4,02 | 0,879 | 3,28 | 4,43 |
| CFER | 0,903 | 3,01 | 3,98 | 0,873 | 3,34 | 4,54 |
| 4FER | 0,907 | 2,94 | 3,90 | 0,862 | 3,39 | 4,73 |
| 5FER | 0,912 | 2,84 | 3,78 | 0,874 | 3,26 | 4,52 |
| 6FER | 0,914 | 2,85 | 3,74 | 0,847 | 3,49 | 4,99 |

**Γ sem correção**

| Ajuste | R² (treinamento) | MAD (treinamento) | RMSD (treinamento) | R² (val. cruzada) | MAD (val. cruzada) | RMSD (val. cruzada) |
|---|---|---|---|---|---|---|
| LFER | 0,878 | 3,34 | 4,45 | 0,869 | 3,44 | 4,61 |
| QFER | 0,880 | 3,23 | 4,42 | 0,865 | 3,38 | 4,69 |
| CFER | 0,884 | 3,16 | 4,35 | 0,862 | 3,39 | 4,74 |
| 4FER | 0,889 | 3,06 | 4,25 | 0,855 | 3,40 | 4,86 |
| 5FER | 0,894 | 3,02 | 4,16 | 0,860 | 3,40 | 4,77 |
| 6FER | 0,894 | 3,02 | 4,15 | 0,832 | 3,58 | 5,23 |

O ajuste recomendado é o LFER com Γ corrigido, que tem o melhor R², MAD e RMSD na validação cruzada. Os polinômios de grau maior melhoram as métricas de treinamento, mas não as de validação cruzada, o que indica sobreajuste.

## Teste Externo e Análises

Para avaliar a capacidade preditiva da metodologia, o protocolo_zero foi testado em uma base de dados externa, com moléculas que não participaram do ajuste.

O protocolo foi aplicado a 207 moléculas da base TR224, com os parâmetros das 82 fixos. No ajuste recomendado, o MAD é 3,03, o RMSD, 3,43 e o R², 0,19.

O [roteiro](analises/README.md) refaz esse teste e as análises que explicam o erro. Os principais resultados:

- **O erro é sistemático.** O pKa sai alto demais nos O–H e baixo demais nos N–H, S–H e C–H.
- **A fórmula do E_mod é o que mais pesa.** Com a fórmula de Pracht e Grimme e coeficientes por elemento, o MAD cai de 2,90 para 1,92 em 177 ácidos O–H, N–H e C–H da TR224 (CFER). Com mais 31 moléculas no ajuste do E_mod, chega a 1,86. Esses modelos estão nas análises, mas ainda não no `prever_pka.py`.
- **Confôrmeros mudam pouco o erro médio:** no máximo 0,08 no MAD, em 33 moléculas.

A TR224 orientou as escolhas e, por isso, é um teste exploratório.

### Exemplo completo

Suponha que as geometrias `.xyz` dos ácidos estejam em `/home/eu/minhas_moleculas` e que este repositório tenha sido clonado em `/home/eu/pka_protocolo_zero`.

**1. Calcule as energias**

```bash
cd /home/eu/pka_protocolo_zero
export ORCA=/caminho/para/orca
python3 calc_energias.py --xyz /home/eu/minhas_moleculas --saida /home/eu/minhas_moleculas/CALCS
```

Esta etapa calcula as propriedades de cada ácido e de sua base e cria `fitting_data.csv` e `relatorio.csv` na pasta `CALCS`. Confira o `relatorio.csv` antes de continuar.

**2. Preveja o pKa**

```bash
mkdir -p /home/eu/minhas_moleculas/ANALISES
python3 prever_pka.py --dados /home/eu/minhas_moleculas/CALCS/fitting_data.csv --saida /home/eu/minhas_moleculas/ANALISES/previsao.csv
```

O pKa recomendado está na coluna `pKa_LFER_corr` do arquivo `previsao.csv`. As moléculas não podem ter o mesmo nome de nenhuma das 82.

**3. Opcional: faça um ajuste com as suas moléculas**

São necessárias pelo menos 10 moléculas com pKa experimental, em um CSV com as colunas `acid,pka_exp`:

```bash
python3 ajustar_emod_gama_pka.py --dados /home/eu/minhas_moleculas/CALCS/fitting_data.csv --exp /home/eu/minhas_moleculas/pka_exp.csv --saida /home/eu/minhas_moleculas/ANALISES/emod_gama_pka.csv
```

Este ajuste não altera a previsão da etapa 2.

## Limitações

- **Uma única estrutura.** O resultado depende da geometria inicial. Para moléculas flexíveis, é preferível um protocolo com busca conformacional.
- **Precisão.** No LFER com Γ corrigido, o erro médio absoluto é de 3,0 unidades de pKa no treinamento, de 3,2 na validação cruzada e de 3,0 no teste externo. Varia muito com a classe: na TR224, vai de cerca de 1 nas azinas e imidazóis a 5 nas aminas. As 82 não têm ácidos S–H.
- **Sítio de desprotonação.** É o de menor energia em GFN2. Confira se corresponde ao sítio experimental.
- **Só singletos.** Radicais e outras espécies de camada aberta não são tratados.
- **Só água.** O solvente está fixo no script.

## Licença

O código está sob a GPL-3.0. Ver [LICENSE](LICENSE).

As geometrias iniciais e os pKa experimentais vêm do material suplementar de [Pracht e Grimme (2021)](https://doi.org/10.1021/acs.jpca.1c03463), sob a licença CC BY-NC 4.0, que não permite uso comercial. Ver [DADOS.md](DADOS.md).

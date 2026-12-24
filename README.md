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
- [Limitações](#limitações)

## Em resumo: o que rodar

| Passo | O que fazer | Resultado |
|---|---|---|
| 1 | Colocar um `.xyz` por ácido em uma pasta | Pasta de entrada |
| 2 | Rodar `calc_energias.py` | Cálculos, `relatorio.csv` e `fitting_data.csv` |
| 3 | Conferir `relatorio.csv` | Quais moléculas são utilizáveis |
| 4 | Opcional: rodar `ajustar_emod_gama_pka.py` | E_mod, Γ e pKa de cada molécula |

O script tando faz os cálculos quanto extrai os dados. Observe que o passo 2 já extrai tudo ao final.

## Conteúdo

| Arquivo ou pasta | Descrição |
|---|---|
| `calc_energias.py` | Script principal: cálculos, conferências e extração dos dados |
| `ajustar_emod_gama_pka.py` | Ajusta E_mod e os polinômios de pKa a partir da tabela |
| `geometrias/` | Geometrias iniciais dos 82 ácidos |
| `dados/PKA74_exp.csv` | pKa experimental dos 82 ácidos |
| `resultados_82/` | Tabelas da rodada de referência com as 82 moléculas |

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

O script de ajuste (passo 4) também precisa de `numpy` e `pandas`:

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
| `Delta_wbo` | Ordem de ligação de **Mayer** da ligação H–X no ácido |

Apesar do nome, `Delta_wbo` não é uma variação de ordens de Wiberg: contém a ordem de Mayer.

## Do resultado ao pKa

Para reproduzir o ajuste das 82 moléculas:

```bash
python3 ajustar_emod_gama_pka.py --dados resultados_82/fitting_data.csv --saida emod_gama_pka.csv
```

O script calcula

```math
\Gamma=\frac{\Delta G^{\mathrm{GFN2}}}{RT\ln 10},\qquad
\Gamma_{\mathrm{corr}}=\frac{\Delta G^{\mathrm{GFN2}}+E_{mod}^{TB}}{RT\ln 10}
```

```math
E_{mod}^{TB}=c_0+c_1\,BO+c_2\,q_X^{\text{ácido}}+c_3\,q_X^{\text{base}}+c_4\,q_H^{\text{ácido}}
```

em que ΔG é a energia livre da base menos a do ácido e BO é a ordem de Mayer da ligação H–X. Os coeficientes c são ajustados à diferença entre as energias de dissociação r2SCAN-3c/SMD e GFN2. Depois, o pKa experimental é ajustado a Γ por polinômios de grau 1 a 6 (LFER, QFER, CFER, 4FER, 5FER e 6FER).

- Na tela aparecem os coeficientes e, para cada ajuste, R², MAD e RMSD de treinamento e de validação cruzada (ver [Resultados](#resultados-nas-82-moléculas)).
- Os valores por molécula vão para o CSV de saída. São os do ajuste com todas as moléculas, ou seja, de treinamento.
- O pKa experimental vem de `dados/PKA74_exp.csv`. Para outro conjunto, use `--exp` com um CSV de colunas `acid,pka_exp`.
- São necessárias pelo menos 10 moléculas com pKa experimental.

**O ajuste é refeito a cada execução.** Por isso, este script descreve o conjunto usado e não prevê o pKa de moléculas novas. A previsão com parâmetros fixos ainda não está implementada.

## Resultados nas 82 moléculas

Na rodada de referência, de 24 de dezembro de 2026, 81 moléculas terminaram como `OK` e uma como `AVISO` (`phboron`). Nenhum modo imaginário restou. O cálculo levou cerca de 15 minutos em um computador com 31 GB de memória.

As métricas dos ajustes são de dois tipos:

- **Treinamento:** calculadas nas mesmas 82 moléculas usadas para ajustar E_mod e os polinômios. Medem a qualidade do ajuste, e não a capacidade de prever moléculas novas.
- **Validação cruzada (leave-one-out):** cada molécula é prevista por um modelo ajustado só com as outras 81, incluindo o E_mod. Estima o erro em moléculas semelhantes às do conjunto.

Não há um conjunto de teste externo. MAD e RMSD estão em unidades de pKa.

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

## Limitações

- **Uma única estrutura.** O resultado depende da geometria inicial. Para moléculas flexíveis, é preferível um protocolo com busca conformacional.
- **Precisão.** No LFER com Γ corrigido, o erro médio absoluto é de 3,0 unidades de pKa no treinamento e de 3,2 na validação cruzada. Pode ser maior em classes de moléculas pouco representadas nas 82.
- **Sítio de desprotonação.** É o de menor energia em GFN2. Confira se corresponde ao sítio experimental.
- **Só singletos.** Radicais e outras espécies de camada aberta não são tratados.
- **Só água.** O solvente está fixo no script.
- **Sem previsão para moléculas novas.** O script calcula as energias e os descritores delas, mas ainda não o pKa.

## Licença

GPL-3.0. Ver [LICENSE](LICENSE).

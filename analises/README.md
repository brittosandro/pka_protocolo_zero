# Roteiro: como reproduzir as análises

Este roteiro refaz, em ordem, todas as análises do protocolo zero: o ajuste nas 82 moléculas na base de dados PKA74 proposta por Pracht, 
o teste externo na base de TR224, a origem do erro, a comparação das fórmulas do E_mod  e o efeito dos confôrmeros.

Os arquivos das análises estão todos nesta pasta, na ordem de execução:

| Aqui | Conteúdo |
|---|---|
| `1_calculos/` | Scripts que refazem os cálculos e, em `geometrias/`, as moléculas de cada conjunto. Só para o nível B |
| `2_tabelas/` | Tabelas de referência: energias, cargas e ordens de ligação de cada conjunto, e o pKa experimental da TR224 |
| `3_scripts/` | Passos 3 a 7 e as funções comuns (`comum.py`) |
| `4_saidas/` | Tabelas e textos gerados pelos passos 1 a 7 |
| `rodar_analises.sh` | Roda os sete passos e a conferência |
| `conferir.py`, `valores_de_referencia.csv` | A conferência e os valores usados nela |

Da raiz do repositório vêm só os arquivos do próprio protocolo: `calc_energias.py`, os scripts dos passos 1 e 2 (`ajustar_emod_gama_pka.py` e `prever_pka.py`), as geometrias das 82 (`geometrias/`) e o pKa experimental delas (`dados/`). As tabelas de energia em `2_tabelas/82/` são cópias das de `resultados_82/`.

Há dois níveis. Os dois terminam na mesma conferência automática, que compara 576 valores com os de referência.

| Nível | O que refaz | Precisa de | Tempo |
|---|---|---|---|
| **A** | Ajustes, previsões e tabelas, a partir das energias já calculadas | Python, `numpy` e `pandas` | Menos de 1 minuto |
| **B** | Também os cálculos de xtb, CREST e ORCA | Os três programas | Cerca de 1 h 30 min, mais 2 h 40 min para os confôrmeros |

- [Preparação](#preparação)
- [Nível A: a partir das tabelas](#nível-a-a-partir-das-tabelas)
- [O que cada passo mostra](#o-que-cada-passo-mostra)
- [Nível B: refazer os cálculos](#nível-b-refazer-os-cálculos)
- [Conjuntos de moléculas](#conjuntos-de-moléculas)
- [Cuidados ao interpretar](#cuidados-ao-interpretar)

## Preparação

```bash
git clone https://github.com/brittosandro/pka_protocolo_zero.git
cd pka_protocolo_zero
pip install -r requirements.txt
```

Todos os comandos abaixo partem da pasta `pka_protocolo_zero`, e não de `analises/`.

## Nível A: a partir das tabelas

Um comando roda os sete passos e a conferência:

```bash
bash analises/rodar_analises.sh
```

A última linha deve ser `Todos os 576 valores conferem.` As tabelas (`.csv`) e o texto de cada passo (`.txt`) ficam em `analises/4_saidas/`, que já vem com as saídas de referência.

Para rodar um passo de cada vez, nesta ordem:

```bash
# 1. Ajuste do E_mod e dos polinômios nas 82
python3 ajustar_emod_gama_pka.py --dados analises/2_tabelas/82/fitting_data.csv --saida analises/4_saidas/1_emod_gama_pka.csv

# 2. Previsão da TR224 com os parâmetros das 82 fixos
python3 prever_pka.py --dados analises/2_tabelas/TR224/fitting_data.csv --exp analises/2_tabelas/TR224/pKa_exp.csv --saida analises/4_saidas/2_previsao_TR224.csv

# 3. Origem do erro: átomo que perde o próton e faixa de pKa
python3 analises/3_scripts/3_atomo_e_faixa.py

# 4. Reprodução do artigo e limite do DFT/SMD
python3 analises/3_scripts/4_modelo_publicado.py

# 5. Comparação das fórmulas e das bases do E_mod
python3 analises/3_scripts/5_comparar_emod.py

# 6. Robustez da base de ajuste
python3 analises/3_scripts/6_robustez.py

# 7. Estrutura única ou confôrmeros
python3 analises/3_scripts/7_conformeros.py

# Conferência com os valores de referência
python3 analises/conferir.py
```

| Passo | Lê, em `analises/2_tabelas/` | Grava em `analises/4_saidas/` |
|---|---|---|
| 1 | `82/`; e `dados/PKA74_exp.csv`, na raiz | `1_emod_gama_pka.csv` |
| 2 | os mesmos, mais `TR224/`, que inclui o `pKa_exp.csv` | `2_previsao_TR224.csv` e `2_previsao_TR224_metricas.csv` |
| 3 | os mesmos do passo 2 | `3_erro_por_molecula.csv`, `3_erro_por_atomo.csv`, `3_parametros.csv`, `3_valores_p.csv`, `3_faixa_e_termo.csv`, `3_reducao_do_MAD.csv` |
| 4 | os mesmos do passo 2 | `4_modelo_publicado.csv`, `4_dft_direto.csv` |
| 5 e 6 | os mesmos, mais `ecorr_31/` e `resto_43/` | `5_comparacao.csv`, `5_coeficientes.csv`, `5_erros_por_molecula.csv`, `5_classes.csv`, `5_reducao_do_MAD.csv`; `6_robustez.csv` |
| 7 | os mesmos, mais `TR224_conf/` | `7_conformeros.csv`, `7_previsoes.csv` |

## O que cada passo mostra

MAD e RMSD em unidades de pKa. Erro = previsto − experimental. LFER é a reta e CFER, o polinômio cúbico. LOO (*leave-one-out*) indica que cada molécula foi prevista sem participar dos ajustes.

### 1. Ajuste nas 82

Este passo usa o E_mod deste protocolo, adaptado do termo de correção de Pracht e Grimme ([2021](https://doi.org/10.1021/acs.jpca.1c03463)):

```math
E_{mod}=c_0 + c_1\,BO_{a}(X) + c_2\,q_a(X) + c_3\,q_b(X) + c_4\,q_a(H)
\qquad (2)
```

Aqui, $`BO_{a}(X)`$ é a ordem de Mayer da ligação H–X no ácido, e $`q_a`$ e $`q_b`$ são as cargas atômicas no ácido (a) e na base (b). Os coeficientes $`c_0`$ a $`c_4`$ são ajustados às 82 moléculas e são os mesmos para todos os elementos. A dedução e as diferenças em relação ao termo original estão no [README principal](../README.md#dos-resultados-eletrônicos-à-energia-livre-e-ao-pka-previsto).

Com a energia livre corrigida por esse E_mod (Γ corrigido), a LFER tem os seguintes erros:

| Avaliação | MAD |
|---|---|
| Treinamento | 3,03 |
| LOO | 3,22 |

As tabelas completas estão nos [resultados das 82 moléculas](../README.md#resultados-nas-82-moléculas).

### 2. Teste externo na TR224

Este passo mede o erro do protocolo em moléculas que não participaram do ajuste. Os coeficientes do E_mod e dos polinômios são os obtidos com as 82 moléculas no passo 1 e ficam fixos. Com eles, o `prever_pka.py` calcula o pKa de 207 moléculas da base TR224, e o valor previsto é comparado com o experimental. Das 224 moléculas da base, ficaram fora 13 que já estão nas 82 e 4 repetidas ou com pKa e geometria de prótons diferentes.

O script calcula os seis polinômios, de grau 1 a 6, mas a tabela abaixo mostra só dois, ambos com Γ corrigido:

- **LFER (grau 1):** é o ajuste recomendado, porque tem o menor erro na validação cruzada das 82 (MAD de 3,22).
- **CFER (grau 3):** é a forma usada no modelo publicado por Pracht e Grimme e permite a comparação com ele nos passos 4 a 7.

Os polinômios de grau 4 a 6 têm erro um pouco menor na TR224 (MAD de 2,60 a 2,77), mas maior na validação cruzada das 82 (3,26 a 3,49). A escolha foi feita pela validação cruzada, porque escolher pelo resultado na TR224 faria dela parte do ajuste, e não um teste. Os valores dos seis estão em `analises/4_saidas/2_previsao_TR224_metricas.csv`.

| Ajuste | n | MAD | RMSD | R² | Erro médio |
|---|---|---|---|---|---|
| LFER | 207 | 3,03 | 3,43 | 0,19 | −0,85 |
| LFER | 202 | 3,02 | 3,42 | 0,19 | −0,83 |
| CFER | 207 | 2,92 | 3,30 | 0,25 | −0,63 |
| CFER | 202 | 2,92 | 3,30 | 0,25 | −0,61 |

As 202 são as 207 sem as cinco moléculas em que o cálculo retirou o próton de um átomo diferente do esperado. Nelas, o pKa experimental não corresponde à base calculada:

| Molécula | Nome | Próton esperado | Próton retirado no cálculo | pKa exp. | pKa previsto (LFER) |
|---|---|---|---|---|---|
| `TR224_019+` | 4-(hidroximetil)imidazólio | N–H vizinho ao carbono substituído | O outro N–H do anel | 6,45 | 5,79 |
| `TR224_021+` | *N*-acetil-histidina protonada | N–H do imidazólio | O–H do ácido carboxílico | 7,05 | 3,91 |
| `TR224_028` | 1,3-butanodiol | O–H do álcool secundário | O–H do álcool primário | 14,90 | 18,74 |
| `TR224_040` | 2,3-dimercapto-1-propanol | S–H primário | S–H secundário | 8,62 | 1,90 |
| `TR224_103` | 5-mercaptouracila | S–H | N–H da posição 1 | 5,30 | 4,03 |

As métricas quase não mudam sem elas.

### 3. O erro depende do átomo e da faixa de pKa

O resultado depende do sítio de desprotonação. O protocolo zero apresenta um erro sistemático, associado ao elemento do átomo X, que perde o próton. Isso foi observado ao calcular o erro de cada molécula (pKa previsto − experimental) e agrupar os valores por elemento. Na TR224, o pKa previsto ficou acima do experimental em 91% dos O–H (erro médio de +2,21) e abaixo dele em 97% dos N–H (−3,77) e em todos os S–H (−3,51). Nas 82 moléculas, em LOO, os O–H e os N–H repetem esses sinais. Uma causa provável é o E_mod usar os mesmos coeficientes para todos os elementos, como discutido no fim desta seção. Por isso, o MAD de uma base inteira não basta para dizer quanto confiar em uma previsão: é preciso saber também de qual átomo o próton sai.

#### Erro por átomo

Erro médio da LFER ajustada às 82, com Γ corrigido:

| Sítio | Moléculas nas 82 | Erro médio nas 82 (LOO) | Moléculas na TR224 | Erro médio na TR224 | MAD na TR224 |
|---|---|---|---|---|---|
| O–H | 43 | +1,05 | 95 | +2,21 | 2,41 |
| N–H | 22 | −1,81 | 74 | −3,77 | 3,79 |
| C–H | 17 | −0,41 | 9 | −1,63 | 1,95 |
| S–H | 0 | – | 24 | −3,51 | 3,51 |

- **Erro positivo (O–H):** o pKa previsto é alto demais, e o ácido parece mais fraco do que é.
- **Erro negativo (N–H, S–H e C–H):** o pKa previsto é baixo demais, e o ácido parece mais forte do que é.
- **O padrão já aparece nas 82.** Em LOO, os sinais são os mesmos para O, N e C. Portanto, não é uma particularidade da TR224.
- **Os S–H são uma extrapolação.** Não há nenhum nas 82, e nem o E_mod nem a reta foram ajustados para eles.
- **Os C–H exigem cautela.** São só 9 na TR224. Nas 82, o erro médio é pequeno porque erros grandes se compensam: o MAD deles em LOO é 5,27.

O erro médio da TR224 inteira é só −0,83, porque os erros positivos dos O–H compensam em parte os negativos dos outros sítios.

#### Como esses valores são calculados

Para cada molécula, o erro é a diferença entre o pKa previsto e o experimental. O erro médio de um sítio é a média dos erros das $`n`$ moléculas que perdem o próton por ele, e o MAD é a média dos valores absolutos:

```math
\mathrm{erro}_i=\mathrm{p}K_{a,i}^{\mathrm{prev}}-\mathrm{p}K_{a,i}^{\mathrm{exp}},
\qquad
\mathrm{erro\ m\acute{e}dio}=\frac{1}{n}\sum_{i=1}^{n}\mathrm{erro}_i,
\qquad
\mathrm{MAD}=\frac{1}{n}\sum_{i=1}^{n}\left|\mathrm{erro}_i\right|
```

- **Nas 82 (LOO):** cada molécula é prevista com o E_mod e a reta ajustados só às outras 81.
- **Na TR224:** as 202 moléculas do passo 2 são previstas com o E_mod e a reta ajustados às 82.

O pKa e o erro de cada molécula estão em `analises/4_saidas/3_erro_por_molecula.csv`. Para refazer as médias a partir desse arquivo:

```bash
python3 -c "
import pandas as pd
t = pd.read_csv('analises/4_saidas/3_erro_por_molecula.csv')
t['erro'] = t.pKa_previsto - t.pKa_exp
print(t.groupby(['conjunto', 'atomo']).erro.agg(n='count', erro_medio='mean', MAD=lambda e: e.abs().mean()).round(2))
"
```

**Exemplo:** os nove C–H da TR224.

| Molécula | pKa exp. | pKa previsto | Erro |
|---|---|---|---|
| `TR224_215` | 9,90 | 9,45 | −0,45 |
| `TR224_216` | 10,40 | 8,57 | −1,83 |
| `TR224_217` | 10,50 | 5,16 | −5,34 |
| `TR224_218` | 11,50 | 7,29 | −4,21 |
| `TR224_219` | 13,10 | 10,41 | −2,69 |
| `TR224_220` | 14,80 | 13,99 | −0,81 |
| `TR224_221` | 16,70 | 15,92 | −0,78 |
| `TR224_222` | 18,30 | 19,14 | +0,84 |
| `TR224_223` | 19,20 | 19,81 | +0,61 |

A soma dos erros é −14,65, e −14,65/9 = −1,63, o erro médio. A soma dos valores absolutos é 17,56, e 17,56/9 = 1,95, o MAD.

#### Como o efeito foi testado

Para saber de onde vem o erro, testamos duas hipóteses: ele depende do átomo que perde o próton, e depende da faixa de pKa das moléculas usadas no ajuste. O script desta análise é o `analises/3_scripts/3_atomo_e_faixa.py`.

**Hipótese 1: o átomo.** A LFER usa a mesma reta para todas as moléculas:

```math
\mathrm{p}K_a^{\mathrm{prev}}=a+b\,\Gamma_{\mathrm{corr}}
\qquad (3)
```

No teste, a constante passa a depender do átomo X, e a inclinação continua a mesma para todos:

```math
\mathrm{p}K_a^{\mathrm{prev}}=a_X+b\,\Gamma_{\mathrm{corr}}
\qquad (4)
```

O resultado são retas paralelas, uma para cada átomo. As constantes $`a_O`$, $`a_N`$ e $`a_C`$ são ajustadas junto com $`b`$. No ajuste às 82:

| $`a_O`$ | $`a_N`$ | $`a_C`$ | $`b`$ |
|---|---|---|---|
| −149,76 | −146,97 | −147,97 | 0,752 |

O que importa é a diferença entre as constantes: $`a_N-a_O`$ = 2,79 e $`a_C-a_O`$ = 1,78. Assim, para o mesmo Γ corrigido, a reta dos N–H fica 2,79 unidades de pKa acima da reta dos O–H. No arquivo `3_parametros.csv`, a coluna `independente` traz $`a_O`$, e as colunas `constante_N` e `constante_C` trazem essas diferenças. Como não há S–H nas 82, eles usam $`a_O`$.

**Hipótese 2: a faixa de pKa.** As 82 moléculas têm pKa de −24 a 50. No teste, o E_mod e a reta são ajustados só às 56 com pKa de 0 a 20.

**Os quatro modelos.** Combinando as duas mudanças, temos quatro modelos, avaliados nas mesmas moléculas: as 56 de pKa 0 a 20, em LOO, e as 202 da TR224, que não participam de nenhum desses ajustes.

| Modelo | Moléculas no ajuste | Constante | MAD nas 56 (LOO) | MAD na TR224 (202) |
|---|---|---|---|---|
| A (original) | 82 | $`a`$, única | 2,54 | 3,02 |
| B | 82 | $`a_X`$, por átomo | 2,09 | 2,19 |
| C | 56 | $`a`$, única | 1,95 | 2,01 |
| D | 56 | $`a_X`$, por átomo | 1,57 | 1,52 |

- **O átomo importa (modelos A e B).** Com $`a_X`$, o MAD na TR224 cai de 3,02 para 2,19, com as mesmas moléculas no ajuste. A melhora é significativa nas 82 (p = 0,023) e também na faixa de 0 a 20 (p = 0,0002).
- **A faixa também importa (modelos A e C).** Ajustar só às moléculas de 0 a 20 reduz o MAD de 3,02 para 2,01. Os pKa muito altos ou muito baixos das 82 mudam a inclinação $`b`$ da reta, que passa de 0,77 para 0,54 sem eles.
- **Os dois efeitos se somam em parte (modelos A e D).** Juntos, levam o MAD a 1,52, metade do inicial.
- **A carga do ácido explica menos que o átomo.** Um termo para a carga, somado ao modelo A no lugar de $`a_X`$, reduz o MAD na TR224 só para 2,74. Quando o átomo já está no modelo, acrescentar a carga não traz ganho significativo.
- **O modelo B não resolve os S–H.** O erro médio deles vai de −3,51 no modelo A para −4,56 no modelo B, porque usam a constante dos O–H.

#### O que isso indica

Os dados mostram que uma única equação não serve igualmente bem para todos os sítios. Uma causa provável é o E_mod usar os mesmos coeficientes para todos os elementos: no passo 5, coeficientes próprios de cada elemento reduzem o erro. O modelo de solvente também pode contribuir, porque os íons formados em cada sítio são solvatados de formas diferentes, mas isso não foi testado aqui.

Dois cuidados:

- Os modelos C e D, ajustados na faixa de 0 a 20, só valem dentro dela.
- Estas comparações são exploratórias, porque a ideia de testar o átomo e a faixa surgiu dos erros na TR224. O `prever_pka.py` continua usando o modelo A, a LFER das 82 com uma constante única.

As tabelas deste passo estão em `analises/4_saidas/`: `3_erro_por_molecula.csv`, `3_erro_por_atomo.csv`, `3_parametros.csv` (retas e constantes por átomo), `3_faixa_e_termo.csv`, `3_reducao_do_MAD.csv` e `3_valores_p.csv`.

### 4. Os cálculos reproduzem o artigo

Modelo publicado por Pracht e Grimme (2021), aplicado aos cálculos daqui sem nenhum reajuste:

| Conjunto | MAD / RMSD, artigo | MAD / RMSD, aqui |
|---|---|---|
| PKA74 (82) | 2,79 / 3,68 | 2,79 / 3,72 |
| TR224 (artigo: 224; aqui: 207) | 1,75 / 2,16 | 1,78 / 2,10 |

Com a energia DFT/SMD no lugar do E_mod, o MAD na TR224 sem os S–H é 1,86, e nos S–H, 3,70. É o limite de qualquer E_mod ajustado a essa referência.

### 5. A fórmula do E_mod é o que mais pesa

- **Fórmula nossa:** usa a ordem de Mayer da ligação H–X no ácido (BO).
- **Fórmula Pracht:** usa ΔBO, a soma das ordens de Wiberg do átomo X no ácido menos a da base, e coeficientes próprios de cada elemento.

Erro na TR224, com a CFER sempre ajustada às mesmas 82:

| Fórmula | Base de ajuste do E_mod | Coeficientes | Sem S–H (177): MAD / RMSD / R² | S–H (17): MAD | 82 em LOO: MAD / RMSD |
|---|---|---|---|---|---|
| Nossa | 82 | únicos | 2,90 / 3,30 / 0,29 | 3,02 | 3,34 / 4,54 |
| Nossa | 113 | únicos | 3,25 / 3,67 / 0,12 | 0,92 | 3,44 / 4,71 |
| Nossa | 164 | únicos | 3,27 / 3,59 / 0,16 | 2,26 | 3,90 / 5,41 |
| Nossa | 82 | por elemento | 2,26 / 2,70 / 0,52 | – | 3,21 / 4,94 |
| Nossa | 113 | por elemento | 2,18 / 2,62 / 0,55 | 4,62 | 2,76 / 3,98 |
| Nossa | 164 | por elemento | 2,21 / 2,65 / 0,54 | 4,33 | 2,84 / 4,00 |
| Pracht | 82 | por elemento | 1,92 / 2,18 / 0,69 | – | 3,32 / 5,16 |
| Pracht | 113 | por elemento | 1,86 / 2,12 / 0,70 | 4,53 | 2,93 / 4,11 |
| Pracht | 164 | por elemento | 1,90 / 2,16 / 0,69 | 4,34 | 2,98 / 4,15 |
| Pracht | publicado (171, COSMO-RS) | por elemento | 1,88 / 2,18 / 0,69 | 1,16 | 3,06 / 4,13 |

"–": as 82 não têm ácidos S–H, e não há coeficientes para eles.

O passo também compara os modelos com a LFER, mede o erro de energia, separa o erro por classe química e dá o intervalo de 95% das diferenças de MAD.

### 6. O resultado não depende de poucas moléculas

Sem as cinco moléculas com `AVISO` da base de 113, o MAD na TR224 (177) passa de 1,86 para 1,89. Na base de 164, `cyclononyl` responde por quase toda a diferença entre 1,85 e 1,90.

### 7. Confôrmeros mudam pouco o erro médio

Nas 33 moléculas comparadas, o MAD muda no máximo 0,08. Com a fórmula Pracht e a base de 113, é 1,98 com uma estrutura e 1,99 com confôrmeros. Há exceções individuais entre as moléculas muito flexíveis.

## Nível B: refazer os cálculos

Precisa de xtb 6.7.1, CREST 3.0.2 e ORCA 6.0.1. Veja a [instalação](../README.md#instalação). Outras versões podem dar valores um pouco diferentes.

**1. Indique o ORCA.** É a única variável necessária, em todos os passos:

```bash
export ORCA=/caminho/completo/do/orca
```

**2. Rode os quatro conjuntos do protocolo zero:**

```bash
bash analises/1_calculos/rodar_calculos.sh protocolo_zero
```

Ou um de cada vez:

| Comando | Moléculas | Tempo na rodada de referência |
|---|---|---|
| `bash analises/1_calculos/rodar_calculos.sh 82` | 82 da PKA74 | 15 min |
| `bash analises/1_calculos/rodar_calculos.sh TR224` | 207 da TR224 | 1 h 05 min |
| `bash analises/1_calculos/rodar_calculos.sh ecorr_31` | 31 ácidos C–H e S–H | 5 min |
| `bash analises/1_calculos/rodar_calculos.sh resto_43` | 43 ácidos de P, Si, Cl, F e C | 8 min |

**3. Rode os confôrmeros.** Esta parte não é o protocolo zero: usa os scripts de busca conformacional de outro repositório, que deve ficar ao lado deste.

```bash
git clone https://github.com/brittosandro/pka_dataset_calcs.git ../pka_dataset_calcs
bash analises/1_calculos/rodar_calculos.sh TR224_conf
```

São 40 moléculas, em cerca de 2 h 40 min com 6 núcleos no CREST. Para usar outro número, defina `CREST_THREADS`. A versão dos scripts testada é a do commit `231ae0f`.

**4. Confira os status** em `resultados/CONJUNTO/relatorio.csv`. Moléculas com `REVISAR` ou `FALHA` não entram nas tabelas.

**5. Reúna as tabelas, refaça as análises e confira:**

```bash
python3 analises/1_calculos/montar_tabelas.py
bash analises/rodar_analises.sh resultados/tabelas resultados/analises
```

- Se um cálculo parar no meio, rode o mesmo comando: o que já terminou não é refeito.
- Os cálculos e as tabelas novas ficam em `resultados/`, que o git ignora. As tabelas de referência não são alteradas.
- Pequenas diferenças são normais em uma rodada nova. Para aceitá-las na conferência: `python3 analises/conferir.py --saidas resultados/analises --tolerancia 0.05`.
- O ORCA usa 6 processos de 2200 MB. Para mudar no protocolo zero: `PROCS=4 MAXCORE=2000 bash analises/1_calculos/rodar_calculos.sh 82`.

## Conjuntos de moléculas

**Para ajustar o E_mod**

| Base | Composição | O | N | C | S | P, Si, Cl, F |
|---|---|---|---|---|---|---|
| 82 | PKA74 | 43 | 22 | 17 | 0 | 0 |
| 113 | 82 + `ecorr_31` | 43 | 22 | 29 | 19 | 0 |
| 164 | 113 + 8 da TR224 + `resto_43` | 43 | 22 | 32 | 26 | 15, 11, 9, 6 |

O artigo cita 171 moléculas, mas os arquivos publicados com ele têm 165. Ficou fora também `sih3cn`, porque o protocolo zero transforma a base dela em outra molécula.

O `resto_43` usa `1_calculos/calc_resto_43.py`, que chama o `calc_energias.py` com dois ajustes técnicos: oito bases partem da geometria do artigo, e em duas moléculas o reconhecimento de simetria do xtb é desligado.

**Para avaliar**

| n | Definição | Passos |
|---|---|---|
| 207 | TR224 calculada: as 224 menos 13 que já estão nas 82 e 4 repetidas ou com pKa e geometria de prótons diferentes | 2 e 4 |
| 202 | Sem as 5 em que o próton saiu de outro átomo | 2 e 3 |
| 177 | Das 202, sem as 8 que estão na base do artigo e sem os S–H | 4, 5 e 6 |
| 17 | Os S–H, com as mesmas exclusões | 4, 5 e 6 |
| 33 | Das 40 com confôrmeros, sem 6 S–H e sem `TR224_220`, em que o próton saiu de outro átomo | 7 |

O polinômio de pKa é sempre ajustado às 82. Nenhum pKa da TR224 entra em qualquer ajuste.

## Cuidados ao interpretar

- **A TR224 é um teste exploratório.** Os pKa dela não entram nos ajustes, mas os erros orientaram as perguntas e as escolhas. O desempenho em moléculas novas pode ser pior.
- **Base de 164.** Oito moléculas da TR224 entram no ajuste do E_mod, com as energias e não com o pKa. Por isso, elas saem da avaliação de todos os modelos.
- **Só o modelo do passo 2 prevê moléculas novas aqui.** O `prever_pka.py` usa a fórmula nossa, com coeficientes únicos. Os outros modelos estão só nas análises.
- **S–H.** Os modelos por elemento ajustados com SMD superestimam o pKa em mais de 4 unidades. O MAD baixo da fórmula nossa com 113 moléculas vem de compensação de erros.
- **Origem dos descritores.** Nas tabelas de referência, as energias e as cargas de X vêm dos cálculos originais. As ordens de Wiberg da maioria das moléculas vêm de uma repetição da etapa do xtb, com as mesmas versões. Nela, a energia GFN2 coincide com a original em 0,1 kcal/mol, exceto em 2 das 82 e 7 das 207 (no máximo 1,5 kcal/mol).
- **Limite das ordens de ligação.** O xtb só grava as maiores que 0,1. Quando uma fica perto desse valor, uma pequena mudança de geometria pode alterar o pKa previsto.

As fontes dos dados e as licenças estão em [DADOS.md](../DADOS.md).

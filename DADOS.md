# Origem dos dados e licenças

O código deste repositório está sob a GPL-3.0 (ver [LICENSE](LICENSE)). **Os dados abaixo são de terceiros e têm outra licença.**

## Material suplementar de Pracht e Grimme (2021), CC BY-NC 4.0

> P. Pracht, S. Grimme. *Efficient Quantum-Chemical Calculations of Acid Dissociation Constants from Free-Energy Relationships*. J. Phys. Chem. A **2021**, 125, 5681–5692. [doi:10.1021/acs.jpca.1c03463](https://doi.org/10.1021/acs.jpca.1c03463)

O material suplementar está no figshare da ACS, em [estruturas](https://doi.org/10.1021/acs.jpca.1c03463.s001) e [PDF](https://doi.org/10.1021/acs.jpca.1c03463.s002), sob a licença [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Ela permite copiar e adaptar **com atribuição e sem uso comercial**.

| Aqui | Origem no material suplementar | Alterações |
|---|---|---|
| `geometrias/` (82) | `PKA74/*/A/struc-gfn2.xyz` | Só a forma ácida; carga no nome do arquivo |
| `dados/PKA74_exp.csv` | `PKA74/*/.pkaref` | Reunidos em uma tabela |
| `analises/1_calculos/geometrias/TR224/*_xyz/` (207) | `TR224/*/A/struc-r2scan3c.xyz` | Só a primeira estrutura do ácido; arquivos renomeados, com a carga no nome; SMILES na segunda linha |
| `analises/1_calculos/geometrias/ecorr_31/` e `analises/1_calculos/geometrias/resto_43/` | `ecorr-fit/*/A/struc_gfn2.xyz` | Só a forma ácida; carga no nome do arquivo |
| `analises/1_calculos/geometrias/bases_fixas/` (8) | `ecorr-fit/*/B/struc_gfn2.xyz` | Só a base; carga do ácido no nome |
| `analises/2_tabelas/TR224/pKa_exp.csv` | Tabelas S8 a S19 do PDF | Selecionadas 207 moléculas; acrescentados classe, sítio esperado e número de confôrmeros |

Os pKa experimentais da TR224 foram reunidos originalmente por B. Thapa e K. Raghavachari, *J. Chem. Theory Comput.* **2019**, 15, 6025–6035 ([doi:10.1021/acs.jctc.9b00606](https://doi.org/10.1021/acs.jctc.9b00606)).

## Coeficientes publicados

Os coeficientes do E_mod e da CFER em `analises/3_scripts/comum.py` (`PUBLICADO` e `CFER_PUBLICADA`) são do mesmo artigo e foram copiados do código do [CREST](https://github.com/crest-lab/crest) (`acidbase.f90` e `pka.f90`).

## Resultados deste trabalho

As tabelas em `resultados_82/`, `analises/2_tabelas/` e `analises/4_saidas/` foram calculadas neste trabalho, a partir das geometrias acima.

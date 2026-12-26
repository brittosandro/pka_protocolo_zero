#!/usr/bin/env python3
"""Previsão do pKa de moléculas novas com os parâmetros das 82 fixos (teste externo).

Os coeficientes de E_mod_TB e os polinômios (LFER a 6FER) são obtidos só com o conjunto de
treinamento, resultados_82/fitting_data.csv e dados/PKA74_exp.csv. As moléculas novas nunca
entram no ajuste: o pKa experimental delas serve apenas para calcular os erros.

Entradas:
  --dados   fitting_data.csv das moléculas novas, gerado por calc_energias.py. O relatorio.csv
            da mesma pasta, se existir, mostra de qual átomo o próton foi removido.
  --exp     opcional; CSV com as colunas acid,pka_exp e, se houver:
              classe             classe química, para as métricas por classe
              grupo              subconjunto do teste, para as métricas por grupo
              conformeros        número de confôrmeros, para ver se o erro cresce com ele
              X_indice_esperado  número, a partir de 1, do átomo que perde o próton no .xyz
                                 do ácido; átomos equivalentes separados por ';'
            Sem --exp, o script só prevê.

Saídas: a tabela por molécula em --saida e, com --exp, as métricas em *_metricas.csv.
Nas métricas, erro = previsto - experimental, e R2 = 1 - SQres/SQtot (pode ser negativo).
Ajuste recomendado: LFER com Gama corrigido, escolhido pela validação cruzada nas 82.

Uso:
  python3 prever_pka.py --dados PASTA/fitting_data.csv --exp EXP.csv --saida PASTA/previsao.csv
Precisa de numpy e pandas, e do ajustar_emod_gama_pka.py na mesma pasta.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from ajustar_emod_gama_pka import AJUSTES, DESCRITORES, KCAL, RTLN10, coeficientes_emod, prever

AQUI = Path(__file__).resolve().parent
GAMAS = (("Gama", "sem_corr"), ("Gama_corr", "corr"))
OPCIONAIS = ("classe", "grupo", "conformeros")
FAIXAS = [(1, 1), (2, 2), (3, 5), (6, 10), (11, np.inf)]     # de número de confôrmeros
RECOMENDADO = "pKa_LFER_corr"


def ler_dados(arq):
    t = pd.read_csv(arq)
    if t.Molecule.duplicated().any():
        sys.exit(f"moléculas repetidas em {arq}")
    t = t.set_index("Molecule").sort_index()
    ruins = t.index[~np.isfinite(t.to_numpy(float)).all(axis=1)]
    if len(ruins):
        sys.exit(f"valores ausentes em {arq}: {' '.join(ruins)}")
    return t


def ler_exp(arq):
    e = pd.read_csv(arq, dtype={"X_indice_esperado": str})
    if e.acid.duplicated().any():
        sys.exit(f"moléculas repetidas em {arq}")
    return e.set_index("acid")


def descritores(t):
    return np.c_[np.ones(len(t)), t[DESCRITORES].to_numpy(float)]


def gamas(t, c):
    dG = (t["BASE GFN GIBBS"] - t["ACID GFN GIBBS"]).to_numpy(float)
    return {"Gama": dG * KCAL / RTLN10, "Gama_corr": (dG + descritores(t) @ c) * KCAL / RTLN10}


def conferir_sitio(s, exp, relatorio):
    """'sim' se o próton saiu do átomo esperado, 'nao' se saiu de outro, '' se não dá para saber."""
    s["X"], s["X_indice"], s["sitio_esperado"] = "", "", ""
    if not relatorio.is_file():
        print(f"aviso: sem {relatorio}; o sítio de desprotonação não foi conferido")
        return
    r = pd.read_csv(relatorio, dtype=str, keep_default_na=False).set_index("Molecule")
    for m in s.index.intersection(r.index):
        s.loc[m, ["X", "X_indice"]] = r.X[m], r.X_indice[m]
        esperado = exp.X_indice_esperado.get(m) if "X_indice_esperado" in exp else None
        if isinstance(esperado, str) and r.X_indice[m]:
            s.loc[m, "sitio_esperado"] = "sim" if r.X_indice[m] in esperado.split(";") else "nao"


def metricas(exp, previsto):
    e = previsto - exp
    sq = ((exp - exp.mean())**2).sum()
    return {"n": len(e), "R2": 1 - (e**2).sum() / sq if len(e) > 1 and sq > 0 else np.nan,
            "MAD": e.abs().mean(), "RMSD": np.sqrt((e**2).mean()), "erro_medio": e.mean(),
            "erro_max_abs": e.abs().max()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dados", type=Path, required=True, help="fitting_data.csv das moléculas novas")
    ap.add_argument("--exp", type=Path, help="CSV acid,pka_exp[,classe,X_indice_esperado] das moléculas novas")
    ap.add_argument("--saida", type=Path, required=True, help="CSV de saída, por molécula")
    ap.add_argument("--treino", type=Path, default=AQUI / "resultados_82/fitting_data.csv",
                    help="fitting_data.csv do treinamento (padrão: o das 82)")
    ap.add_argument("--treino-exp", type=Path, default=AQUI / "dados/PKA74_exp.csv",
                    help="pKa experimental do treinamento (padrão: o das 82)")
    op = ap.parse_args()

    # Treinamento: só aqui há ajuste.
    treino, novas = ler_dados(op.treino), ler_dados(op.dados)
    y = ler_exp(op.treino_exp).pka_exp.astype(float)
    faltam = treino.index.difference(y.index)
    if len(faltam):
        sys.exit(f"treinamento sem pKa experimental: {' '.join(faltam)}")
    y = y.loc[treino.index].to_numpy()
    comuns = novas.index.intersection(treino.index)
    if len(comuns):
        sys.exit(f"moléculas que já estão no treinamento, retire-as do teste: {' '.join(comuns)}")
    alvo = (treino["BASE Energy"] - treino["ACID Energy"]) - (treino["BASE GFN"] - treino["ACID GFN"])
    c = coeficientes_emod(descritores(treino), alvo.to_numpy())
    x_treino, x_novas = gamas(treino, c), gamas(novas, c)
    print(f"treinamento: {len(treino)} moléculas; previsão: {len(novas)} moléculas novas")
    print("E_mod_TB (hartree): " + ", ".join(f"c{i} = {v:.6f}" for i, v in enumerate(c)))
    a, b = np.polyfit(x_treino["Gama_corr"], y, 1)
    print(f"LFER recomendado: pKa = {a:.5f} * Gama_corr + ({b:.4f})")

    # Previsão com os parâmetros fixos.
    exp = ler_exp(op.exp) if op.exp else pd.DataFrame(index=novas.index)
    s = pd.DataFrame(index=novas.index)
    for col in OPCIONAIS:
        if col in exp:
            s[col] = exp[col].reindex(s.index)
    s["pKa_exp"] = exp.pka_exp.astype(float).reindex(s.index) if "pka_exp" in exp else np.nan
    conferir_sitio(s, exp, op.dados.parent / "relatorio.csv")
    s["E_mod_TB"] = descritores(novas) @ c
    for g, rotulo in GAMAS:
        s[g] = x_novas[g]
    for g, rotulo in GAMAS:
        for grau, nome in enumerate(AJUSTES, 1):
            s[f"pKa_{nome}_{rotulo}"] = prever(x_treino[g], y, grau, x_novas[g])
    lo, hi = x_treino["Gama_corr"].min(), x_treino["Gama_corr"].max()
    s["extrapolacao"] = np.where((s.Gama_corr < lo) | (s.Gama_corr > hi), "sim", "")
    s["erro"] = s[RECOMENDADO] - s.pKa_exp
    s.to_csv(op.saida, index_label="Molecule", float_format="%.8f")
    print(f"previsões em {op.saida}")
    if (s.extrapolacao == "sim").any():
        print(f"fora do intervalo de Gama_corr das 82: {' '.join(s.index[s.extrapolacao == 'sim'])}")
    if not op.exp:
        return

    ausentes = exp.index.difference(s.index)
    if len(ausentes):
        print(f"\nATENÇÃO: {len(ausentes)} com pKa experimental, mas sem cálculo utilizável "
              f"(veja o relatorio.csv):\n  {' '.join(ausentes)}")
    t = s[s.pKa_exp.notna()]
    if len(t) < len(s):
        print(f"sem pKa experimental, só previstas: {' '.join(s.index[s.pKa_exp.isna()])}")
    if t.empty:
        sys.exit("nenhuma molécula com pKa experimental: não há métricas")
    outro = t.index[t.sitio_esperado == "nao"]
    if len(outro):
        print(f"\nATENÇÃO: próton removido de outro átomo em {len(outro)}: o pKa experimental não "
              f"corresponde à base calculada\n  {' '.join(outro)}")

    # Cada subconjunto entra inteiro e, se algum próton saiu de outro átomo, também sem esses casos.
    principais = []
    for nome, d in [("todas", t)] + ([(f"grupo: {k}", d) for k, d in t.groupby("grupo")] if "grupo" in t else []):
        principais.append((nome, d))
        certas = d[d.sitio_esperado != "nao"]
        if 0 < len(certas) < len(d):
            principais.append((f"{nome}, sem outro sitio", certas))
    certas = t[t.sitio_esperado != "nao"]
    detalhes = {}
    if "classe" in t:
        detalhes["classe"] = [(str(k), d) for k, d in certas.groupby("classe")]
    if "conformeros" in t:
        detalhes["conformeros"] = [(f"{a}" if a == b else f"{a} ou mais" if b == np.inf else f"{a} a {b}",
                                    certas[certas.conformeros.between(a, b)]) for a, b in FAIXAS]
    linhas = []
    for grupo, d in principais + [(f"{tipo}: {k}", d) for tipo, g in detalhes.items() for k, d in g]:
        if len(d):
            linhas += [{"grupo": grupo, "ajuste": nome, "Gama": rotulo,
                        **metricas(d.pKa_exp, d[f"pKa_{nome}_{rotulo}"])} for _, rotulo in GAMAS for nome in AJUSTES]
    m = pd.DataFrame(linhas)
    arq = op.saida.with_name(f"{op.saida.stem}_metricas.csv")
    m.to_csv(arq, index=False, float_format="%.4f")

    print("\nTESTE EXTERNO (erro = previsto - experimental)")
    for grupo, _ in principais:
        d = m[m.grupo == grupo]
        print(f"\n{grupo}: {d.n.iloc[0]} moléculas\n{'':18}{'R2':>8}{'MAD':>7}{'RMSD':>7}{'erro médio':>12}")
        for r in d.itertuples():
            marca = "  <- recomendado" if (r.ajuste, r.Gama) == ("LFER", "corr") else ""
            print(f"  {r.ajuste:6}{r.Gama:10}{r.R2:8.3f}{r.MAD:7.2f}{r.RMSD:7.2f}{r.erro_medio:12.2f}{marca}")
    nota = ", sem os casos de outro sítio" if len(outro) else ""
    for tipo in detalhes:
        d = m[m.grupo.str.startswith(f"{tipo}: ") & (m.ajuste == "LFER") & (m.Gama == "corr")]
        titulo = {"classe": "classe", "conformeros": "número de confôrmeros"}[tipo]
        print(f"\nPor {titulo}, LFER com Gama corrigido{nota}\n{'':26}{'n':>4}{'MAD':>7}{'RMSD':>7}{'erro médio':>12}")
        for r in d.itertuples():
            print(f"  {r.grupo[len(tipo) + 2:]:24}{r.n:4d}{r.MAD:7.2f}{r.RMSD:7.2f}{r.erro_medio:12.2f}")
    if "conformeros" in t and certas.conformeros.nunique() > 1:
        rho = certas.conformeros.rank().corr(certas.erro.abs().rank())
        print(f"  correlação de Spearman entre o número de confôrmeros e |erro|: {rho:.2f}")
    print("\nMaiores erros (LFER com Gama corrigido)")
    for mol, r in t.loc[t.erro.abs().sort_values(ascending=False).index[:8]].iterrows():
        print(f"  {mol:20} exp {r.pKa_exp:6.2f}  previsto {r[RECOMENDADO]:6.2f}  erro {r.erro:6.2f}")
    print(f"\nmétricas em {arq}")


if __name__ == "__main__":
    main()

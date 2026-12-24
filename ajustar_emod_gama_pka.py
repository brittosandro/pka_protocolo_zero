#!/usr/bin/env python3
"""E_mod, Gama e pKa a partir do fitting_data.csv.

Ajusta E_mod_TB e os seis polinômios (LFER a 6FER) às moléculas da tabela e grava um CSV
com os valores por molécula. O ajuste é refeito a cada execução: este script descreve o
conjunto usado e não serve para prever o pKa de moléculas fora dele.

Na tela saem, para cada ajuste, R2, MAD e RMSD de dois tipos:
  treinamento         nas mesmas moléculas usadas no ajuste
  validação cruzada   cada molécula é prevista por um modelo (E_mod_TB e polinômio)
                      ajustado só com as outras (leave-one-out)
Os valores por molécula gravados no CSV são os do ajuste com todas as moléculas.

Energias em hartree; Gama e pKa adimensionais.
  delta_E       E(base) - E(ácido), r2SCAN-3c/SMD
  delta_E_solv  E(base) - E(ácido), GFN2/ALPB
  E_mod_TB      c0 + c1*BO + c2*qX(ácido) + c3*qX(base) + c4*qH, ajustado a delta_E - delta_E_solv
  E_GFN_corr    delta_E_solv + E_mod_TB
  Gama          delta_G_GFN / RTln10;  Gama_corr = (delta_G_GFN + E_mod_TB) / RTln10

Uso:
  python3 ajustar_emod_gama_pka.py --dados PASTA/fitting_data.csv --saida PASTA/emod_gama_pka.csv
Precisa de numpy e pandas.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

KCAL, RTLN10 = 627.5096, 1.3633
MINIMO = 10     # abaixo disto os ajustes (até sete parâmetros) não têm sentido
DESCRITORES = ["Delta_wbo", "ACIDcalc_bonded_atom_charge", "BASEcalc_bonded_atom_charge",
               "ACIDcalc_missing_atom_charge"]
AJUSTES = ("LFER", "QFER", "CFER", "4FER", "5FER", "6FER")


def coeficientes_emod(X, alvo):
    return np.linalg.lstsq(X, alvo, rcond=None)[0]


def prever(x, y, grau, novos):
    """Ajusta o polinômio a (x, y) e o avalia em 'novos'. A padronização de x evita
    problemas numéricos nos graus altos e não altera o ajuste."""
    m, d = x.mean(), x.std()
    return np.polyval(np.polyfit((x - m) / d, y, grau), (novos - m) / d)


def validacao_cruzada(X, alvo, dG, y):
    """pKa de cada molécula previsto sem ela no ajuste de E_mod_TB nem no do polinômio."""
    previsto = {(g, a): np.empty(len(y)) for g in ("Gama", "Gama_corr") for a in AJUSTES}
    for i in range(len(y)):
        fica = np.arange(len(y)) != i
        emod = X @ coeficientes_emod(X[fica], alvo[fica])
        for g, G in (("Gama", dG), ("Gama_corr", dG + emod)):
            x = G * KCAL / RTLN10
            for grau, a in enumerate(AJUSTES, 1):
                previsto[g, a][i] = prever(x[fica], y[fica], grau, x[i])
    return previsto


def metricas(y, calculado):
    r = y - calculado
    r2 = 1 - (r**2).sum() / ((y - y.mean())**2).sum()
    return f"{r2:8.3f}{np.abs(r).mean():7.2f}{np.sqrt((r**2).mean()):7.2f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dados", type=Path, required=True, help="fitting_data.csv")
    ap.add_argument("--exp", type=Path, default=Path(__file__).resolve().parent / "dados/PKA74_exp.csv",
                    help="CSV acid,pka_exp com o pKa experimental (dados/PKA74_exp.csv)")
    ap.add_argument("--saida", type=Path, required=True, help="CSV de saída")
    op = ap.parse_args()

    t = pd.read_csv(op.dados).set_index("Molecule").sort_index()
    exp = pd.read_csv(op.exp).drop_duplicates("acid").set_index("acid").pka_exp.astype(float)
    sem_exp = [m for m in t.index if m not in exp.index]
    if sem_exp:
        print(f"sem pKa experimental, fora do ajuste: {' '.join(sem_exp)}")
        t = t.drop(index=sem_exp)
    if len(t) < MINIMO:
        sys.exit(f"só {len(t)} moléculas com pKa experimental; o ajuste precisa de pelo menos {MINIMO}")
    y = exp.loc[t.index]

    s = pd.DataFrame({"pKa_exp": y, "delta_E": t["BASE Energy"] - t["ACID Energy"],
                      "delta_E_solv": t["BASE GFN"] - t["ACID GFN"]})
    X = np.c_[np.ones(len(t)), t[DESCRITORES].to_numpy(float)]
    alvo = s.delta_E - s.delta_E_solv
    c = coeficientes_emod(X, alvo)
    s["E_mod_TB"] = X @ c
    s["E_GFN_corr"] = s.delta_E_solv + s.E_mod_TB
    s["Delta_Delta_E"] = s.delta_E - s.E_GFN_corr
    s["delta_G_GFN"] = t["BASE GFN GIBBS"] - t["ACID GFN GIBBS"]
    s["Gama"] = s.delta_G_GFN * KCAL / RTLN10
    s["Gama_corr"] = (s.delta_G_GFN + s.E_mod_TB) * KCAL / RTLN10

    print(f"{len(s)} moléculas")
    print("E_mod_TB (hartree): " + ", ".join(f"c{i} = {v:.6f}" for i, v in enumerate(c)))
    pka = y.to_numpy()
    cruzada = validacao_cruzada(X, alvo.to_numpy(), s.delta_G_GFN.to_numpy(), pka)
    for g, rotulo in (("Gama", "sem_corr"), ("Gama_corr", "corr")):
        x = s[g].to_numpy()
        a, b = np.polyfit(x, pka, 1)
        print(f"\n{g}: LFER pKa = {a:.5f} * {g} + ({b:.4f})")
        print(f"{'':8}{'treinamento':^22}   {'validação cruzada':^22}")
        print(f"{'':8}{'R2':>8}{'MAD':>7}{'RMSD':>7}   {'R2':>8}{'MAD':>7}{'RMSD':>7}")
        for grau, nome in enumerate(AJUSTES, 1):
            p = s[f"pKa_{nome}_{rotulo}"] = prever(x, pka, grau, x)
            print(f"  {nome:6}{metricas(pka, p)}   {metricas(pka, cruzada[g, nome])}")
    s.round(8).to_csv(op.saida, index_label="Molecule")
    print(f"\nTabela em {op.saida}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""calc_energias.py com dois ajustes técnicos, para as 43 moléculas de geometrias/resto_43.

O protocolo é o mesmo (xtb --opt, --opt tight, --ohess e ORCA r2SCAN-3c/SMD). O calc_energias.py é importado,
sem ser alterado, e só muda o que segue, nas moléculas indicadas:
  bases_fixas/   nestas oito, a base parte da geometria do artigo de Pracht e Grimme, e não da escolhida pelo
                 CREST, que retira outro próton (ch3nh2, hclhf, hfdimer, poh3h+) ou não acha candidato
                 (sihclch2, sihfo). As outras duas são as de SEM_SIMETRIA. Assim o sítio é o mesmo do artigo.
  SEM_SIMETRIA   nestas duas, o xtb 6.7.1 para ao identificar a simetria da base; o reconhecimento é desligado.
                 Isso só muda o número de simetria da energia livre, que não entra no ajuste do E_mod.

Uso: as mesmas opções do calc_energias.py. O rodar_calculos.sh chama este script para o conjunto resto_43.
"""
import sys
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[1]
BASES_FIXAS = AQUI / "geometrias/bases_fixas"
sys.dont_write_bytecode = True
sys.path.insert(0, str(RAIZ))
import calc_energias as C

SEM_SIMETRIA = {"cyclononyl", "sihme2+"}
original = {nome: getattr(C, nome) for nome in ("calcular", "escolher_base", "xtb")}
atual = None


def calcular(mol, *resto):
    global atual
    atual = mol
    return original["calcular"](mol, *resto)


def escolher_base(acido, pasta):
    fixa = BASES_FIXAS / f"{atual}.xyz"
    if not fixa.exists():
        return original["escolher_base"](acido, pasta)
    base = C.ler_xyz(fixa)
    C.h_acido(acido, base)      # interrompe se a base não for o ácido menos um H
    C.gravar_xyz(pasta / "base_inicial.xyz", base, "geometria da ecorr-fit")
    return base, None, 0


def xtb(entrada, tarefa, carga, saida, pasta):
    if atual in SEM_SIMETRIA:
        (pasta / "sem_simetria.inp").write_text("$symmetry\n   maxat=0\n$end\n")
        tarefa = [*tarefa, "--input", "sem_simetria.inp"]
    return original["xtb"](entrada, tarefa, carga, saida, pasta)


C.calcular, C.escolher_base, C.xtb = calcular, escolher_base, xtb

if __name__ == "__main__":
    try:
        C.main()
    except KeyboardInterrupt:
        sys.exit("\nInterrompido. Rode o mesmo comando para continuar.")

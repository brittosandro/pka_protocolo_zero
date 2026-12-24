#!/usr/bin/env python3
"""Protocolo zero: energias e descritores para o cálculo de pKa em água.

Usa UMA estrutura por espécie, sem busca conformacional.
  ácido: xtb --opt | --opt tight | --ohess | ORCA r2SCAN-3c/SMD na geometria do --ohess
  base : CREST --deprotonate no ácido e os mesmos quatro passos

Características:
  1. Modos imaginários: se o --ohess acusa algum, a estrutura é reotimizada a partir
     do xtbhess.xyz (geometria deslocada ao longo do modo) e a frequência é refeita,
     até --tentativas vezes. Da 2ª em diante, com critério vtight.
  2. H ácido: identificado por topologia (H do átomo pesado que tem um H a menos na
     base). Vale para qualquer ordem dos átomos no xyz.
  3. Ordem de ligação: Mayer (r2SCAN-3c) da ligação H-X no ácido.
  4. Erros: cada programa é conferido (código de saída e mensagem de término). Uma
     falha encerra só aquela molécula e fica registrada em relatorio.csv.
  5. Geometrias: o xtbopt.xyz é apagado antes de cada passo, para que uma falha nunca
     passe adiante a geometria do passo anterior.
  6. Conectividade: confere se as ligações mudaram na otimização do ácido e da base.
  7. Carga: confere se o número de elétrons é par (todas as espécies são singletos).
     Cargas que o nome não descreve podem ser dadas em um CSV (--cargas).
  8. Memória: 6 processos do ORCA com 2200 MB cada, ajustáveis (--procs e --maxcore).

Carga do ácido pelo nome: "...+.xyz" = +1, "...-.xyz" = -1, outro = 0.
O número antes do sinal não conta (oxal2- tem carga -1). Para +2, -2 etc. use
--cargas arquivo.csv, com as colunas Molecule,charge (carga do ácido).

Uso:
  python3 calc_energias.py --xyz PASTA_COM_XYZ --saida PASTA_NOVA [--so mol1 mol2]
  python3 calc_energias.py --saida PASTA --so-tabelas     (só refaz os CSV)
Rodar de novo o mesmo comando continua de onde parou e repete as que deram FALHA.
--refazer recalcula todas (ou só as de --so). Nenhum resultado anterior é apagado: uma molécula incompleta ou refeita vai para PASTA/anteriores/.
O executável do ORCA é informado em --orca ou na variável de ambiente ORCA.

Saídas em PASTA:
  fitting_data.csv  energias (hartree), cargas e ordem de ligação; Delta_wbo
                    contém a ordem de Mayer H-X. Só moléculas OK ou AVISO.
  relatorio.csv     todas as moléculas, com status, sítio, modos e avisos.
Status: OK; AVISO (usável, ler a coluna avisos); REVISAR (calculada, mas fora do
fitting_data: modo abaixo de -20 cm-1 restante ou conectividade alterada); FALHA.
"""
import argparse
import csv
import fcntl
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from shutil import copy2, which

LIMITE_IMAG = -20.0      # cm-1; modo abaixo disto leva a REVISAR
JANELA_SITIO = 3.0       # kcal/mol; avisa se outro sítio de desprotonação está perto
HARTREE = 627.509474

SIMBOLOS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
            "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
RAIOS = {"H": .31, "Li": 1.28, "B": .84, "C": .76, "N": .71, "O": .66, "F": .57, "Na": 1.66,
         "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02, "K": 2.03,
         "Ca": 1.76, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Sn": 1.39, "Te": 1.38, "I": 1.39}

ENERGIAS = ["ACID Energy", "BASE Energy", "ACID GFN", "BASE GFN", "ACID GFN GIBBS", "BASE GFN GIBBS"]
DESCRITORES = ["ACIDcalc_missing_atom_charge", "ACIDcalc_bonded_atom_charge",
               "BASEcalc_bonded_atom_charge", "Delta_wbo"]
RELATORIO = ["Molecule", "status", "carga_acido", "H_acido", "X", "X_indice",
             "reotimizacoes_acido", "menor_freq_acido", "reotimizacoes_base", "menor_freq_base",
             "outro_sitio_kcal", "avisos", "minutos"]
PAR = re.compile(r"B\(\s*(\d+)\s*-\s*[A-Za-z]{1,3}\s*,\s*(\d+)\s*-\s*[A-Za-z]{1,3}\s*\)\s*:\s*([-+]?\d+\.\d+)")

INPUT_ORCA = """! R2SCAN-3C
! DEFGRID2
! normalscf
! smallprint printgap noloewdin
! NOSOSCF
%MaxCore {maxcore}
%output
       print[P_BondOrder_M] 1
       print[P_Mayer] 1
       print[P_basis] 2
end
%pal
    nprocs {procs}
end
%cpcm
    smd    true
    smdsolvent "WATER"
end
* xyzfile {carga} 1 xtbopt.xyz
"""


class Falha(Exception):
    """Erro que encerra o cálculo de uma molécula."""


# ---------------------------------------------------------------- geometria

def ler_blocos(arq):
    """Lê um .xyz com uma ou mais estruturas: [(comentário, átomos), ...]."""
    linhas = Path(arq).read_text().splitlines()
    blocos, i = [], 0
    try:
        while i < len(linhas):
            if not linhas[i].strip():
                i += 1
                continue
            n = int(linhas[i].split()[0])
            corpo = linhas[i + 2:i + 2 + n]
            if len(corpo) != n:
                raise ValueError("faltam linhas de átomos")
            atomos = [(p[0].capitalize(), *map(float, p[1:4])) for p in (x.split() for x in corpo)]
            if any(len(a) != 4 or not all(map(math.isfinite, a[1:])) for a in atomos):
                raise ValueError("coordenada ausente ou inválida")
            blocos.append((linhas[i + 1], atomos))
            i += 2 + n
    except (ValueError, IndexError) as e:
        raise Falha(f"xyz inválido ({Path(arq).name}): {e}")
    if not blocos:
        raise Falha(f"xyz vazio: {Path(arq).name}")
    return blocos


def ler_xyz(arq):
    return ler_blocos(arq)[0][1]


def gravar_xyz(arq, atomos, comentario=""):
    corpo = [f"{s:<3}{x:20.12f}{y:20.12f}{z:20.12f}" for s, x, y, z in atomos]
    Path(arq).write_text("\n".join([str(len(atomos)), comentario] + corpo) + "\n")


def conferir_entrada(atomos, carga):
    fora = sorted({a[0] for a in atomos} - set(SIMBOLOS))
    if fora:
        raise Falha(f"elemento não reconhecido: {' '.join(fora)}")
    if not any(a[0] == "H" for a in atomos):
        raise Falha("o ácido não tem H")
    for i, a in enumerate(atomos):
        for b in atomos[:i]:
            if math.dist(a[1:], b[1:]) < 0.5:
                raise Falha("há átomos a menos de 0,5 Å no xyz de entrada")
    eletrons = sum(SIMBOLOS.index(a[0]) + 1 for a in atomos) - carga
    if eletrons % 2:
        raise Falha(f"número ímpar de elétrons ({eletrons}) com carga {carga:+d}: confira a carga ou o xyz")


def dono(atomos, i):
    """Átomo pesado mais próximo do H de índice i."""
    pesados = [j for j, a in enumerate(atomos) if a[0] != "H"]
    if not pesados:
        raise Falha("molécula sem átomo pesado")
    return min(pesados, key=lambda j: math.dist(atomos[i][1:], atomos[j][1:]))


def ligacoes(atomos, fator):
    """Pares ligados: H ao átomo pesado mais próximo; pesados pela soma dos raios."""
    pares = set()
    for i, a in enumerate(atomos):
        if a[0] == "H":
            pares.add(frozenset((i, dono(atomos, i))))
            continue
        for j in range(i):
            b = atomos[j]
            if b[0] != "H" and math.dist(a[1:], b[1:]) <= fator * (RAIOS.get(a[0], 1.5) + RAIOS.get(b[0], 1.5)):
                pares.add(frozenset((i, j)))
    return pares


def mudou_conectividade(antes, depois):
    """Lista as ligações criadas ou desfeitas. A folga entre os dois fatores evita
    contar como mudança uma ligação que só oscilou em torno do limite."""
    desfeitas = ligacoes(antes, 1.20) - ligacoes(depois, 1.35)
    criadas = ligacoes(depois, 1.20) - ligacoes(antes, 1.35)
    nome = lambda p: "-".join(f"{antes[i][0]}{i + 1}" for i in sorted(p))
    return [f"desfeita {nome(p)}" for p in desfeitas] + [f"criada {nome(p)}" for p in criadas]


def so_pesados(atomos):
    return [a for a in atomos if a[0] != "H"]


def h_acido(acido, base):
    """H do átomo X que perdeu o próton, X no ácido e X na base (índices a partir de 0).
    O CREST mantém a ordem dos átomos pesados, mas passa os H para o fim do arquivo.
    Por isso a comparação é pelo número de H em cada átomo pesado, e não pela posição
    dos H. Se X tem mais de um H, vale o que reproduz também a sequência dos H na base;
    persistindo o empate, o de menor número."""
    pesados = [[i for i, a in enumerate(m) if a[0] != "H"] for m in (acido, base)]
    if [acido[i][0] for i in pesados[0]] != [base[i][0] for i in pesados[1]]:
        raise Falha("os átomos pesados do ácido e da base não correspondem")
    hs = [{p: [] for p in lista} for lista in pesados]
    for m, d in zip((acido, base), hs):
        for i, a in enumerate(m):
            if a[0] == "H":
                d[dono(m, i)].append(i)
    dif = [len(hs[0][p]) - len(hs[1][q]) for p, q in zip(*pesados)]
    if sorted(dif) != [0] * (len(dif) - 1) + [1]:
        raise Falha("a base não é o ácido menos um H")
    n = dif.index(1)
    x = pesados[0][n]
    sequencia = lambda m, lista, fora=None: [lista.index(dono(m, i)) for i, a in enumerate(m)
                                             if a[0] == "H" and i != fora]
    na_base = sequencia(base, pesados[1])
    exatos = [k for k in hs[0][x] if sequencia(acido, pesados[0], k) == na_base]
    return exatos or hs[0][x], x, pesados[1][n]


# ---------------------------------------------------------------- programas

def rodar(cmd, saida, pasta, termino, gera=None):
    """Roda um programa, com as bibliotecas do mesmo OpenMPI do mpirun em uso. Só passa se o código de saída for 0, a mensagem de término
    estiver na saída e o arquivo esperado tiver sido criado agora."""
    if gera:
        (pasta / gera).unlink(missing_ok=True)
    ambiente, mpirun = dict(os.environ), which("mpirun")
    if mpirun:
        partes = [str(Path(mpirun).parent.parent / "lib"), ambiente.get("LD_LIBRARY_PATH", "")]
        ambiente["LD_LIBRARY_PATH"] = ":".join(p for p in partes if p)
    try:
        with open(pasta / saida, "w") as f:
            codigo = subprocess.run(cmd, cwd=pasta, env=ambiente, stdout=f, stderr=subprocess.STDOUT,
                                    stdin=subprocess.DEVNULL).returncode
    except OSError as e:
        raise Falha(f"não consegui executar {cmd[0]}: {e}")
    texto = (pasta / saida).read_text(errors="ignore")
    if codigo != 0 or termino not in texto:
        raise Falha(f"{Path(cmd[0]).name} não terminou normalmente (código {codigo}); ver {pasta.name}/{saida}")
    if gera and not (pasta / gera).exists():
        raise Falha(f"{Path(cmd[0]).name} não gerou {gera}; ver {pasta.name}/{saida}")
    return texto


def xtb(entrada, tarefa, carga, saida, pasta):
    copy2(pasta / entrada, pasta / "entrada_xtb.xyz")
    texto = rodar(["xtb", "entrada_xtb.xyz", *tarefa, "--alpb", "water", "--chrg", str(carga)],
                  saida, pasta, "normal termination of xtb", "xtbopt.xyz")
    if "FAILED TO CONVERGE" in texto:
        raise Falha(f"otimização xtb não convergiu; ver {pasta.name}/{saida}")
    return texto


def menor_frequencia(pasta):
    """Menor frequência (cm-1) do vibspectrum; negativa = modo imaginário."""
    freqs = []
    for linha in (pasta / "vibspectrum").read_text().splitlines():
        p = linha.split()
        if p and p[0].isdigit():
            freqs.append(float(p[2] if p[1][0].isalpha() else p[1]))
    reais = [f for f in freqs if abs(f) > 0.01]
    if not reais:
        raise Falha(f"sem frequências em {pasta.name}/vibspectrum")
    return min(reais)


def deslocar(pasta, fator):
    """Geometria final mais 'fator' vezes o deslocamento que o xtb fez no xtbhess.xyz."""
    parada, deslocada = ler_xyz(pasta / "xtbopt.xyz"), ler_xyz(pasta / "xtbhess.xyz")
    gravar_xyz(pasta / "deslocada.xyz", [(p[0], *(p[k] + fator * (d[k] - p[k]) for k in (1, 2, 3)))
                                         for p, d in zip(parada, deslocada)])


def otimizar(entrada, esp, carga, pasta, tentativas):
    """--opt, --opt tight e --ohess; depois elimina modos imaginários.
    A 1ª reotimização parte do xtbhess.xyz. As seguintes, com critério vtight, partem
    de deslocamentos maiores nos dois sentidos do modo, para sair de selas muito planas.
    Cada resultado fica em ohess_<n>/. Se nenhum ficar sem modo imaginário, vale o de
    menor frequência mais próxima de zero. Os arquivos na pasta são sempre os do escolhido."""
    arquivos = (f"o_{esp}.out", "xtbopt.xyz", "charges", "wbo", "vibspectrum", "hessian", "g98.out")
    feitos = []

    def ohess(nivel):
        for nome in ("xtbhess.xyz", *arquivos[2:]):
            (pasta / nome).unlink(missing_ok=True)
        xtb("xtbopt.xyz", ["--ohess", *nivel], carga, f"o_{esp}.out", pasta)
        copia = pasta / f"ohess_{len(feitos)}"
        copia.mkdir()
        for nome in arquivos:
            copy2(pasta / nome, copia / nome)
        imaginario = (pasta / "xtbhess.xyz").exists()
        feitos.append((not imaginario, menor_frequencia(pasta), len(feitos)))
        return imaginario

    xtb(entrada, ["--opt"], carga, f"opt_{esp}1.out", pasta)
    xtb("xtbopt.xyz", ["--opt", "tight"], carga, f"opt_{esp}2.out", pasta)
    imaginario = ohess([])
    fatores = (1, -2, 4, -4, 8, -8)
    while imaginario and len(feitos) <= tentativas:
        n = len(feitos)
        deslocar(pasta, fatores[(n - 1) % len(fatores)])
        xtb("deslocada.xyz", ["--opt", "tight" if n == 1 else "vtight"], carga, f"reopt_{esp}{n}.out", pasta)
        imaginario = ohess([] if n == 1 else ["vtight"])
    sem_modo, freq, melhor = max(feitos)
    for nome in arquivos:
        copy2(pasta / f"ohess_{melhor}" / nome, pasta / nome)
    return len(feitos) - 1, freq, not sem_modo


def orca(esp, carga, pasta, op):
    nome = f"r2scan3c_{esp}"
    (pasta / f"{nome}.inp").write_text(INPUT_ORCA.format(maxcore=op.maxcore, procs=op.procs, carga=carga))
    rodar([op.orca, f"{nome}.inp"], f"{nome}.out", pasta, "ORCA TERMINATED NORMALLY")


def valor(arq, chave, coluna):
    """Último valor de uma linha de energia."""
    achado = None
    for linha in Path(arq).read_text(errors="ignore").splitlines():
        if chave in linha:
            achado = float(linha.split()[coluna])
    if achado is None:
        raise Falha(f"'{chave}' não encontrado em {Path(arq).name}")
    return achado


def cargas(pasta, n):
    q = [float(x) for x in (pasta / "charges").read_text().split()]
    if len(q) != n:
        raise Falha(f"{pasta.name}/charges: {len(q)} cargas para {n} átomos")
    return q


def mayer(arq, i, j):
    """Ordem de Mayer do par (índices a partir de 0). Par abaixo do limiar do ORCA = 0."""
    ordens, dentro, achou = {}, False, False
    with open(arq, errors="ignore") as f:
        for linha in f:
            if "Mayer bond orders larger than" in linha:
                ordens, dentro, achou = {}, True, True
            elif dentro:
                pares = PAR.findall(linha)
                dentro = bool(pares)
                for a, b, v in pares:
                    ordens[frozenset((int(a), int(b)))] = float(v)
    if not achou:
        raise Falha(f"{Path(arq).name}: sem bloco de Mayer")
    return ordens.get(frozenset((i, j)), 0.0)


# ---------------------------------------------------------------- uma molécula

def escolher_base(acido, pasta):
    """Primeira estrutura do CREST (ordem de energia) que é o ácido menos um H.
    Devolve também a distância em energia até o melhor candidato de outro sítio."""
    aceitos, recusados = [], 0
    for comentario, atomos in ler_blocos(pasta / "deprotonated.xyz"):
        try:
            _, x, _ = h_acido(acido, atomos)
        except Falha:
            recusados += 1
            continue
        if mudou_conectividade(so_pesados(acido), so_pesados(atomos)):
            recusados += 1
            continue
        aceitos.append((float(comentario.split()[0]), x, atomos, recusados))
    if not aceitos:
        raise Falha("nenhum candidato do CREST é o ácido menos um H (rearranjo na desprotonação)")
    energia, x, atomos, pulados = aceitos[0]
    gravar_xyz(pasta / "base_inicial.xyz", atomos, f"{energia}")
    # Diferença menor que 0,05 kcal/mol: sítio equivalente por simetria, não conta.
    outros = [d for d in ((e - energia) * HARTREE for e, y, _, _ in aceitos if y != x) if d > 0.05]
    return atomos, (min(outros) if outros else None), pulados


def calcular(mol, entrada, carga, pasta, op):
    a, b = pasta / "ACIDcalc", pasta / "BASEcalc"
    a.mkdir(parents=True)
    b.mkdir()
    copy2(entrada, a / "inicial.xyz")
    inicial = ler_xyz(a / "inicial.xyz")
    conferir_entrada(inicial, carga)
    avisos, revisar = [], []

    def conferir_modos(nome, freq, imaginario):
        if freq < LIMITE_IMAG:
            revisar.append(f"{nome}: modo imaginário restante ({freq:.0f} cm-1)")
        elif imaginario:
            avisos.append(f"{nome}: modo quase plano restante ({freq:.1f} cm-1)")

    n_a, f_a, im_a = otimizar("inicial.xyz", "acid", carga, a, op.tentativas)
    conferir_modos("ácido", f_a, im_a)
    acido = ler_xyz(a / "xtbopt.xyz")
    mudou = mudou_conectividade(inicial, acido)
    if mudou:
        revisar.append("ácido: ligação " + ", ".join(mudou))
    orca("acid", carga, a, op)

    copy2(a / "xtbopt.xyz", b / "acido_otimizado.xyz")
    rodar(["crest", "acido_otimizado.xyz", "--alpb", "water", "--chrg", str(carga), "--deprotonate"],
          "deprotonate.out", b, "CREST terminated normally", "deprotonated.xyz")
    base_inicial, outro, pulados = escolher_base(acido, b)
    if pulados:
        avisos.append(f"base: {pulados} candidato(s) de menor energia recusado(s) por rearranjo")
    if outro is not None and outro < JANELA_SITIO:
        avisos.append(f"base: outro sítio de desprotonação a {outro:.1f} kcal/mol (GFN2)")

    n_b, f_b, im_b = otimizar("base_inicial.xyz", "base", carga - 1, b, op.tentativas)
    conferir_modos("base", f_b, im_b)
    base = ler_xyz(b / "xtbopt.xyz")
    mudou = mudou_conectividade(base_inicial, base)
    if mudou:
        revisar.append("base: ligação " + ", ".join(mudou))
    orca("base", carga - 1, b, op)

    # Sítio pela base que saiu do CREST; a final só difere dela se 'revisar' acusou.
    certos, x, x_base = h_acido(acido, base_inicial)
    h = certos[0]
    qa, qb = cargas(a, len(acido)), cargas(b, len(base))
    spe = "FINAL SINGLE POINT ENERGY"
    dados = [valor(a / "r2scan3c_acid.out", spe, 4), valor(b / "r2scan3c_base.out", spe, 4),
             valor(a / "o_acid.out", "TOTAL ENERGY", 3), valor(b / "o_base.out", "TOTAL ENERGY", 3),
             valor(a / "o_acid.out", "TOTAL FREE ENERGY", 4), valor(b / "o_base.out", "TOTAL FREE ENERGY", 4),
             qa[h], qa[x], qb[x_base], mayer(a / "r2scan3c_acid.out", h, x)]
    return {"status": "REVISAR" if revisar else "AVISO" if avisos else "OK",
            "H_acido": h + 1, "X": acido[x][0], "X_indice": x + 1,
            "reotimizacoes_acido": n_a, "menor_freq_acido": round(f_a, 1),
            "reotimizacoes_base": n_b, "menor_freq_base": round(f_b, 1),
            "outro_sitio_kcal": "" if outro is None else round(outro, 1),
            "avisos": "; ".join(revisar + avisos),
            "dados": dict(zip(ENERGIAS + DESCRITORES, dados))}


# ---------------------------------------------------------------- conjunto

def conferir_programas(op):
    """Para antes de calcular se faltar algum programa. O ORCA precisa do caminho completo
    para rodar em paralelo; por isso não é procurado no PATH."""
    faltam = [p for p in ("xtb", "crest") if not which(p)]
    if faltam:
        sys.exit(f"não encontrei no PATH: {' '.join(faltam)}")
    if not op.orca:
        sys.exit("informe o executável do ORCA em --orca ou na variável de ambiente ORCA")
    caminho = Path(op.orca).expanduser().resolve()
    if not caminho.is_file() or not os.access(caminho, os.X_OK):
        sys.exit(f"não achei o executável do ORCA em {caminho}")
    op.orca = str(caminho)


def ler_cargas_csv(arq):
    with open(arq, newline="") as f:
        return {r["Molecule"].strip(): int(r["charge"]) for r in csv.DictReader(f)}


def carga_do_nome(mol):
    return 1 if mol.endswith("+") else -1 if mol.endswith("-") else 0


def guardar_anterior(pasta):
    destino = pasta.parent / "anteriores"
    destino.mkdir(exist_ok=True)
    pasta.rename(destino / f"{pasta.name}_{time.strftime('%Y%m%d_%H%M%S')}")


def gravar_tabelas(saida):
    res = [json.loads(p.read_text()) for p in sorted(saida.glob("*/resultado.json"))]
    bons = [r for r in res if r["status"] in ("OK", "AVISO")]
    with open(saida / "fitting_data.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Molecule"] + ENERGIAS + DESCRITORES)
        w.writerows([r["Molecule"]] + [r["dados"][c] for c in ENERGIAS + DESCRITORES] for r in bons)
    with open(saida / "relatorio.csv", "w", newline="") as f:
        w = csv.DictWriter(f, RELATORIO, extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(res)
    contagem = {s: sum(r["status"] == s for r in res) for s in ("OK", "AVISO", "REVISAR", "FALHA")}
    print(f"\n{len(res)} moléculas: " + ", ".join(f"{n} {s}" for s, n in contagem.items()))
    for r in res:
        if r["status"] != "OK":
            print(f"  {r['status']:8}{r['Molecule']}: {r['avisos']}")
    print(f"Tabelas em {saida}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xyz", type=Path, help="pasta com os .xyz dos ácidos")
    ap.add_argument("--saida", type=Path, required=True, help="pasta de resultados")
    ap.add_argument("--so", nargs="+", metavar="MOL", help="só estas moléculas (nome sem .xyz)")
    ap.add_argument("--cargas", type=Path, help="CSV Molecule,charge com a carga do ácido")
    ap.add_argument("--refazer", action="store_true", help="recalcula as que já têm resultado")
    ap.add_argument("--so-tabelas", action="store_true", help="não calcula; só refaz os CSV")
    ap.add_argument("--tentativas", type=int, default=4, help="máximo de reotimizações por espécie (4)")
    ap.add_argument("--procs", type=int, default=6, help="processos do ORCA (6)")
    ap.add_argument("--maxcore", type=int, default=2200, help="MB por processo do ORCA (2200)")
    ap.add_argument("--orca", default=os.environ.get("ORCA"),
                    help="caminho do executável do ORCA (padrão: variável de ambiente ORCA)")
    op = ap.parse_args()
    saida = op.saida.resolve()

    if op.so_tabelas:
        if not saida.is_dir():
            sys.exit(f"não achei {saida}")
        return gravar_tabelas(saida)
    if not op.xyz or not op.xyz.is_dir():
        sys.exit("informe em --xyz a pasta com os .xyz")
    entradas = {p.stem: p for p in sorted(op.xyz.glob("*.xyz"))}
    if op.so:
        faltam = [m for m in op.so if m not in entradas]
        if faltam:
            sys.exit(f"sem .xyz em {op.xyz}: {' '.join(faltam)}")
        entradas = {m: entradas[m] for m in op.so}
    if not entradas:
        sys.exit(f"nenhum .xyz em {op.xyz}")
    conferir_programas(op)
    dadas = ler_cargas_csv(op.cargas) if op.cargas else {}
    # Não escreve em cima dos resultados de outro script.
    if saida.is_dir() and any(not (p.parent / "comeco.txt").exists() for p in saida.glob("*/ACIDcalc")):
        sys.exit(f"{saida} tem resultados de outro script; use uma pasta nova")
    saida.mkdir(parents=True, exist_ok=True)
    trava = open(saida / ".em_uso", "w")
    try:
        fcntl.flock(trava, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        sys.exit(f"outra rodada já está usando {saida}")

    for i, (mol, arq) in enumerate(entradas.items(), 1):
        pasta, rotulo = saida / mol, f"[{i}/{len(entradas)}] {mol}"
        pronto = pasta / "resultado.json"
        if pronto.exists() and not op.refazer and json.loads(pronto.read_text())["status"] != "FALHA":
            print(f"{rotulo}: já calculada", flush=True)
            continue
        if pasta.exists():
            guardar_anterior(pasta)
        pasta.mkdir()
        (pasta / "comeco.txt").write_text(time.strftime("%Y-%m-%d %H:%M:%S\n"))
        carga, t0 = dadas.get(mol, carga_do_nome(mol)), time.time()
        try:
            r = calcular(mol, arq, carga, pasta, op)
        except (Falha, OSError, ValueError, IndexError) as e:
            r = {"status": "FALHA", "avisos": str(e)}
        r.update(Molecule=mol, carga_acido=carga, minutos=round((time.time() - t0) / 60, 2))
        (pasta / "resultado.json").write_text(json.dumps(r, indent=2, ensure_ascii=False))
        print(f"{rotulo}: {r['status']} ({r['minutos']} min) {r['avisos']}", flush=True)
    gravar_tabelas(saida)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit("\nInterrompido. Rode o mesmo comando para continuar.")

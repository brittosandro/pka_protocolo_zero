#!/usr/bin/env bash
# Refaz os cálculos (xtb, CREST e ORCA) dos conjuntos usados em analises/.
#
# Uso, de qualquer pasta:
#   export ORCA=/caminho/completo/do/orca
#   bash analises/1_calculos/rodar_calculos.sh CONJUNTO [CONJUNTO ...]
#
#   82          as 82 moléculas da PKA74
#   TR224       207 moléculas da TR224
#   ecorr_31    31 ácidos C-H e S-H do material suplementar do artigo
#   resto_43    43 ácidos de P, Si, Cl, F e C do material suplementar do artigo
#   TR224_conf  40 moléculas da TR224 com busca conformacional (não é o protocolo zero; leva horas)
#   protocolo_zero   os quatro primeiros, em sequência
#
# Os cálculos vão para resultados/CONJUNTO/, que o git ignora. Se parar no meio, rode o mesmo comando:
# o que já terminou não é refeito.
#
# Opções, por variável de ambiente:
#   PROCS, MAXCORE   processos do ORCA e memória de cada um, em MB (6 e 2200). Não valem para TR224_conf
#   SCRIPTS_CONF, CREST_THREADS   só para TR224_conf; veja rodar_conformeros.sh
set -u
RAIZ="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
erro() { echo "ERRO: $*" >&2; exit 1; }

[ $# -gt 0 ] || { sed -n '2,/^set -u/{/^set -u/!s/^# \{0,1\}//p}' "${BASH_SOURCE[0]}"; exit 1; }
conjuntos=()
for c in "$@"; do
    case "$c" in
        82|TR224|ecorr_31|resto_43|TR224_conf) conjuntos+=("$c") ;;
        protocolo_zero) conjuntos+=(82 TR224 ecorr_31 resto_43) ;;
        *) erro "conjunto desconhecido: $c (use 82, TR224, ecorr_31, resto_43, TR224_conf ou protocolo_zero)" ;;
    esac
done
export ORCA="${ORCA:-}"
[[ "$ORCA" = /* ]] && [ -x "$ORCA" ] || erro "defina ORCA com o caminho completo do ORCA: export ORCA=/caminho/completo/do/orca"
for p in xtb crest python3; do command -v "$p" >/dev/null || erro "$p não está no PATH"; done
if pgrep -f '^[^ ]*(bash|sh|python3?) ([^ ]+ )*[^ ]*(rodar_conformeros\.sh|rodar_fluxo_A\.sh|calc_energias\.py|calc_resto_43\.py)' >/dev/null; then
    erro "há outra rodada em andamento neste computador; espere ela terminar"
fi

cd "$RAIZ" || exit 1
GEO=analises/1_calculos/geometrias
export PYTHONDONTWRITEBYTECODE=1
calcular() {        # script, pasta com os .xyz, conjunto
    python3 "$1" --xyz "$2" --saida "resultados/$3" --procs "${PROCS:-6}" --maxcore "${MAXCORE:-2200}" || erro "parou em $3"
}
for c in "${conjuntos[@]}"; do
    echo "== $c"
    case "$c" in
        82)         calcular calc_energias.py geometrias 82 ;;
        TR224)      calcular calc_energias.py "$GEO/TR224/acidos_xyz" TR224
                    calcular calc_energias.py "$GEO/TR224/flexiveis_xyz" TR224 ;;
        ecorr_31)   calcular calc_energias.py "$GEO/ecorr_31" ecorr_31 ;;
        resto_43)   calcular analises/1_calculos/calc_resto_43.py "$GEO/resto_43" resto_43 ;;
        TR224_conf) bash analises/1_calculos/rodar_conformeros.sh || erro "parou em TR224_conf" ;;
    esac
done

#!/bin/bash
#SBATCH --job-name=heat-memoria
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=8
#SBATCH --exclusive
#SBATCH --time=00:20:00
#SBATCH --output=saidas/%x-%j.out
##SBATCH --partition=NOME_DA_PARTICAO   # descomente e ajuste se o Atlântica exigir uma partição

# Compara a memória de dois (ou mais) nós, para explicar por que o mesmo código é mais
# lento em alguns nós do Atlântica.
#
# Para cada nó do job, mostra:
#   1. A configuração: processador, frequência, memória de cada soquete (numactl -H) e,
#      se o sistema expuser, os pentes de memória de cada controlador (EDAC).
#   2. A banda de memória (memoria.cpp, estilo STREAM): 1 processo em cada soquete,
#      sozinho, e 2, 4 e 8 processos alternando entre os soquetes.
#   3. O solver por um número fixo de iterações com P = 2 e P = 8, no mesmo job.
#
# Uso (a partir da raiz do repositório), escolhendo os nós:
#   sbatch -w atlantica01,atlantica04 memoria.sbatch [elementos] [iterações do solver]
#   (padrão: 20 000 000 elementos por vetor, 5000 iterações; uns 5 min no total)

# Parte 1 roda em cada nó por srun, chamando este mesmo arquivo com --info.
if [ "${1:-}" = --info ]; then
    echo "Nó        : $(hostname)"
    lscpu | grep -E '^(Model name|Nome do modelo|CPU MHz|CPU max MHz|CPU min MHz|L3|NUMA node)' \
        | sed 's/^/  /'
    echo "  Governador de frequência: $(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2>/dev/null || echo 'indisponível')"
    echo
    echo "Memória por soquete:"
    if command -v numactl >/dev/null 2>&1; then
        numactl -H | sed 's/^/  /'
    else
        for f in /sys/devices/system/node/node*/meminfo; do
            echo "  $(basename "$(dirname "$f")"): $(awk '/MemTotal/ { print $4, $5 }' "$f")"
        done
    fi
    echo
    echo "Pentes de memória (EDAC):"
    achou=0
    for mc in /sys/devices/system/edac/mc/mc*; do
        [ -d "$mc" ] || continue
        echo "  $(basename "$mc"): $(cat "$mc/mc_name" 2>/dev/null), $(cat "$mc/size_mb" 2>/dev/null) MB," \
             "erros corrigidos $(cat "$mc/ce_count" 2>/dev/null), não corrigidos $(cat "$mc/ue_count" 2>/dev/null)"
        for d in "$mc"/dimm* "$mc"/csrow*; do
            [ -d "$d" ] || continue
            achou=1
            if [ -f "$d/size" ]; then
                echo "    $(basename "$d"): $(cat "$d/dimm_location" 2>/dev/null) $(cat "$d/size") MB" \
                     "$(cat "$d/dimm_mem_type" 2>/dev/null)"
            else
                echo "    $(basename "$d"): $(cat "$d/size_mb" 2>/dev/null) MB $(cat "$d/mem_type" 2>/dev/null)"
            fi
        done
    done
    [ "$achou" = 1 ] || echo "  indisponível neste nó"
    if dmidecode -t 17 >/dev/null 2>&1; then
        echo
        echo "Pentes de memória (dmidecode):"
        dmidecode -t 17 | grep -E '^\s*(Locator|Size|Speed|Configured.*Speed):' | sed 's/^\s*/  /'
    fi
    exit 0
fi

ELEM=${1:-20000000}
ITERS=${2:-5000}

set -euo pipefail
export LC_NUMERIC=C   # ponto decimal nas contas do awk, mesmo com o sistema em português
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"

echo "=== Ambiente ==="
echo "Data      : $(date '+%Y-%m-%d %H:%M:%S')"
echo "Job       : ${SLURM_JOB_ID:-local}"
echo "Nós       : ${SLURM_JOB_NODELIST:-$(hostname)}"
echo "MPI       : $(mpirun --version 2>/dev/null | head -1 || echo '?')"
if git rev-parse --short HEAD >/dev/null 2>&1; then
    echo "Commit    : $(git rev-parse --short HEAD)"
fi
echo "Vetores   : $ELEM doubles cada; solver com $ITERS iterações"
echo

echo "=== Compilação ==="
BUILD_DIR="build/${SLURM_JOB_ID:-local-$$}"
mkdir -p "$BUILD_DIR"
trap 'rm -rf "$BUILD_DIR"' EXIT
mpicxx -O3 -march=native -std=c++17 -Wall -Wextra -o "$BUILD_DIR/memoria" memoria.cpp
mpicxx -O3 -march=native -std=c++17 -Wall -Wextra -o "$BUILD_DIR/heat_mpi" heat_mpi.cpp vtkWriter.cpp
echo "ok"
echo

RESUMO=""

for NODE in $(scontrol show hostnames "${SLURM_JOB_NODELIST:-$(hostname)}"); do
    echo "################ $NODE ################"
    echo
    echo "=== 1. Configuração ==="
    srun -w "$NODE" --nodes=1 --ntasks=1 --cpu-bind=none bash ./memoria.sbatch --info || true
    echo

    echo "=== 2. Banda de memória ==="
    # Primeiro núcleo de cada soquete, para medir um soquete de cada vez.
    MAPA=$(srun -w "$NODE" --nodes=1 --ntasks=1 --cpu-bind=none lscpu -p=CPU,Socket | grep -v '^#')
    C0=$(echo "$MAPA" | awk -F, '$2 == 0 { print $1; exit }')
    C1=$(echo "$MAPA" | awk -F, '$2 == 1 { print $1; exit }')

    # rótulo | processos | opções de ligação
    for CFG in "1 proc. no soquete 0|1|--cpu-bind=map_cpu:$C0" \
               "1 proc. no soquete 1|1|--cpu-bind=map_cpu:$C1" \
               "2 proc.|2|--cpu-bind=cores --distribution=block:cyclic" \
               "4 proc.|4|--cpu-bind=cores --distribution=block:cyclic" \
               "8 proc.|8|--cpu-bind=cores --distribution=block:cyclic"; do
        IFS='|' read -r ROTULO P BIND <<< "$CFG"
        echo "--- $ROTULO"
        # shellcheck disable=SC2086
        if OUT=$(timeout 120 srun -w "$NODE" --nodes=1 --ntasks="$P" --ntasks-per-node="$P" $BIND \
                     "$BUILD_DIR/memoria" "$ELEM" 2>&1); then
            echo "$OUT" | grep -E '^(Conferência|PROC|Total)'
            LINHA=$(echo "$OUT" | awk -v r="$ROTULO" '/^BANDA/ { sub(/^BANDA /, ""); print "BANDA [" r "] " $0 }')
            RESUMO+="$LINHA"$'\n'
        else
            echo "$OUT" | tail -5
            RESUMO+="BANDA [$ROTULO] host=$NODE falhou"$'\n'
        fi
        echo
    done

    echo "=== 3. Solver, $ITERS iterações ==="
    for P in 2 8; do
        echo "--- P=$P"
        if OUT=$(timeout 180 srun -w "$NODE" --nodes=1 --ntasks="$P" --ntasks-per-node="$P" \
                     --cpu-bind=cores --distribution=block:cyclic \
                     "$BUILD_DIR/heat_mpi" 1024 1e-6 "$ITERS" 2>&1); then
            echo "$OUT" | grep -E '^(Tempo laço|Cálculo)'
            LACO=$(echo "$OUT" | awk -F' : ' '/^Tempo laço/ { print $2 }')
            US=$(awk -v l="$LACO" -v n="$ITERS" 'BEGIN { printf "%.1f", l / n * 1e6 }')
            RESUMO+="SOLVER host=$NODE P=$P us_por_iteracao=$US"$'\n'
        else
            echo "$OUT" | tail -5
            RESUMO+="SOLVER host=$NODE P=$P falhou"$'\n'
        fi
        echo
    done
done

echo "=== Resumo ==="
printf '%s' "$RESUMO"
echo
echo "Referência (jobs completos): atlantica01 com 3436 us/iteração (P=2) e 2674 (P=8);"
echo "atlantica04 com 4121 (P=2, prévia) e 4458 (P=8)."

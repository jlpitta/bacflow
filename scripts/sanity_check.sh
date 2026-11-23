#!/usr/bin/env bash
# By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
# At Fiocruz-PE
#
# Sanity check pós-instalação, em 3 camadas (sugestão de Túlio Campos via
# WhatsApp, 09/11/2026, depois que o GTDB-Tk falhou no ambiente dele):
#   1. os envs conda foram criados corretamente;
#   2. as ferramentas esperadas estão de fato instaladas/acessíveis dentro de
#      cada env (não só o env existir -- um env pode existir e a ferramenta
#      ainda falhar por dependência quebrada, versão errada, etc.);
#   3. as bases de dados estão marcadas como validadas (a validação de
#      integridade de fato -- checkm2 testrun / gtdbtk check_install /
#      bakta version.json+tamanho -- já roda em download_databases.sh; aqui
#      só confirmamos que o marcador db_status/<nome>.done existe).
#
# Rode depois que install_envs.sh e download_databases.sh terminarem, pra
# validar tudo de uma vez antes de confiar num run real.
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENVS_DIR="${SCRIPT_DIR}/envs"
DB_STATUS_DIR="${SCRIPT_DIR}/db_status"

if command -v mamba &>/dev/null; then
    PKG=mamba
elif command -v micromamba &>/dev/null; then
    PKG=micromamba
elif command -v conda &>/dev/null; then
    PKG=conda
elif [ -x "${HOME}/miniforge3/bin/mamba" ]; then
    PKG="${HOME}/miniforge3/bin/mamba"
else
    echo "ERRO: nenhum gerenciador conda (mamba/micromamba/conda) no PATH nem em ~/miniforge3."
    exit 1
fi

FAILS=0

check_env_exists() {
    local env_name="$1"
    if [ -d "${ENVS_DIR}/${env_name}" ]; then
        echo "  ✓ ${env_name} existe (${ENVS_DIR}/${env_name})"
    else
        echo "  ✗ ${env_name} NÃO existe"
        FAILS=$((FAILS + 1))
    fi
}

# Checa com "--version"/"version" por padrão; terceiro argumento sobrescreve
# pra ferramentas com flag diferente.
check_tool() {
    local env_name="$1" tool="$2" flag="${3:---version}"
    if ${PKG} run --prefix "${ENVS_DIR}/${env_name}" "${tool}" ${flag} &>/dev/null; then
        echo "  ✓ ${env_name}: ${tool}"
    else
        echo "  ✗ ${env_name}: '${tool} ${flag}' falhou"
        FAILS=$((FAILS + 1))
    fi
}

echo "=== Camada 1: envs criados ==="
for env_name in bacflow-tools bacflow-chopper bacflow-medaka bacflow-checkm2 bacflow-bakta bacflow-gtdbtk bacflow-abricate; do
    check_env_exists "${env_name}"
done
echo

echo "=== Camada 2: ferramentas acessíveis dentro de cada env ==="
check_tool bacflow-chopper chopper --version
check_tool bacflow-tools rasusa --version
check_tool bacflow-tools seqkit version
check_tool bacflow-tools flye --version
check_tool bacflow-tools unicycler --version
check_tool bacflow-tools racon --version
check_tool bacflow-tools fastp --version
check_tool bacflow-tools fastqc --version
check_tool bacflow-tools quast --version
check_tool bacflow-tools multiqc --version
check_tool bacflow-tools dnaapler --version
check_tool bacflow-tools polypolish --version
check_tool bacflow-tools nextPolish --version
check_tool bacflow-tools busco --version
check_tool bacflow-tools aria2c --version
check_tool bacflow-tools pigz --version
check_tool bacflow-medaka medaka --version
check_tool bacflow-checkm2 checkm2 --version
check_tool bacflow-bakta bakta --version
check_tool bacflow-bakta amrfinder --version
check_tool bacflow-gtdbtk gtdbtk --version
check_tool bacflow-abricate abricate --version
echo

echo "=== Camada 3: bases de dados validadas (db_status/*.done) ==="
for db in checkm2 bakta gtdbtk amrfinder; do
    if [ -f "${DB_STATUS_DIR}/${db}.done" ]; then
        echo "  ✓ ${db}.done presente"
    else
        echo "  ✗ ${db}.done ausente (não validado ou ainda baixando -- ver logs/db_downloads.log)"
        FAILS=$((FAILS + 1))
    fi
done
echo

if [ "${FAILS}" -eq 0 ]; then
    echo "Sanity check: TUDO OK (0 problemas)."
    exit 0
else
    echo "Sanity check: ${FAILS} problema(s) encontrado(s) acima."
    exit 1
fi

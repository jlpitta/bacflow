#!/usr/bin/env bash
# Baixa CheckM2/Bakta/GTDB-Tk/AMRFinderPlus em sequência, sem bloquear o install_envs.sh que
# o dispara em background (nohup + disown). Idempotente: cada base marca
# db_status/<nome>.done ao terminar, e é pulada se o marcador já existir.
# Pode ser rodado sozinho também (ex: pra retomar depois de uma falha).
set -uo pipefail
# Sem 'set -e' de propósito: cada bloco trata a própria falha via retry_cmd,
# e a falha de uma base não deve abortar as outras da cadeia.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DB_STATUS_DIR="${SCRIPT_DIR}/db_status"
mkdir -p "${DB_STATUS_DIR}"

# Mesmo params.db_root do nextflow.config (default ${projectDir}/dbs,
# self-contained) -- aceita --db_root=/caminho ou --db_root /caminho pra
# reaproveitar bases já baixadas fora do clone (ex: disco cheio na bioinfo3,
# 2026-11-16). Sem isso o script e o pipeline divergiriam sobre onde as
# bases vivem.
DB_ROOT="${SCRIPT_DIR}/dbs"
while [ $# -gt 0 ]; do
    case "$1" in
        --db_root=*)
            DB_ROOT="${1#--db_root=}"
            shift
            ;;
        --db_root)
            DB_ROOT="$2"
            shift 2
            ;;
        *)
            echo "ERRO: argumento desconhecido: $1"
            exit 1
            ;;
    esac
done
mkdir -p "${DB_ROOT}"

# Acha o conda.sh de QUALQUER instalação já em uso (miniforge3, anaconda3,
# miniconda3, mambaforge...) em vez de assumir ~/miniforge3 — o hardcode
# antigo quebrava em servidor que só tem outra distribuição (ex: anaconda3
# em jpitta@carloschagas). install_envs.sh já exige mamba/micromamba/conda
# no PATH pra rodar, e este script sempre roda como filho dele (nohup), então
# herda o mesmo PATH -- 'conda info --base'/'mamba info --base' resolvem.
if command -v conda &>/dev/null; then
    CONDA_BASE="$(conda info --base)"
elif command -v mamba &>/dev/null; then
    CONDA_BASE="$(mamba info --base 2>/dev/null)"
fi
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"

if [ ! -f "${CONDA_BASE}/etc/profile.d/conda.sh" ]; then
    echo "ERRO: não achei ${CONDA_BASE}/etc/profile.d/conda.sh."
    echo "Rode install_envs.sh primeiro (ele detecta mamba/micromamba/conda)."
    exit 1
fi
source "${CONDA_BASE}/etc/profile.d/conda.sh"

retry_cmd() {
    local max_attempts=3
    local delay=20
    local attempt=1
    while true; do
        if "$@"; then
            return 0
        fi
        if [ "${attempt}" -ge "${max_attempts}" ]; then
            echo "    falhou após ${max_attempts} tentativas: $*"
            return 1
        fi
        echo "    tentativa ${attempt}/${max_attempts} falhou, tentando de novo em ${delay}s: $*"
        sleep "${delay}"
        attempt=$((attempt + 1))
    done
}

CHECKM2_DB="${DB_ROOT}/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd"
BAKTA_DB="${DB_ROOT}/bakta_db/db"
GTDBTK_DIR="${DB_ROOT}/gtdbtk_db"

# Release do GTDB-Tk. DEVE bater com o nome da pasta em params.gtdbtk_db do
# nextflow.config (hoje: gtdbtk_db/release232). Baixar de 'latest' não é
# reprodutível: quando o GTDB publica um release novo, 'latest' passa a apontar
# pra ele e deixa de casar com o nextflow.config. Ao atualizar, mude os dois.
GTDBTK_RELEASE="release232"
GTDBTK_RELEASE_SUBDIR="232.0"

echo "=== $(date -Iseconds) — CheckM2 ==="
if [ -f "${DB_STATUS_DIR}/checkm2.done" ]; then
    echo "    já concluído, pulando."
elif [ -f "${CHECKM2_DB}" ]; then
    echo "    banco já presente em ${CHECKM2_DB}, marcando sem baixar de novo."
    touch "${DB_STATUS_DIR}/checkm2.done"
else
    # Ativa pelo prefixo (não pelo nome) -- install_envs.sh cria os envs
    # self-contained em ${SCRIPT_DIR}/envs/bacflow-X, não registrados por
    # nome no conda global, então 'conda activate bacflow-X' não os acha.
    conda activate "${SCRIPT_DIR}/envs/bacflow-checkm2"
    if retry_cmd checkm2 database --download --path "${DB_ROOT}/checkm2_db"; then
        # checkm2 não tem comando de validação de hash do banco -- 'testrun'
        # é o próprio smoke test oficial do projeto: roda os modelos contra
        # 3 genomas de teste embutidos, usando o banco recém-baixado de
        # verdade. Pega corrupção/download incompleto antes de um run longo
        # falhar no meio por causa disso (achado real do Túlio no GTDB-Tk).
        CHECKM2_TESTRUN_THREADS=4
        [ "$(nproc)" -lt "${CHECKM2_TESTRUN_THREADS}" ] && CHECKM2_TESTRUN_THREADS="$(nproc)"
        echo "    download OK, validando com 'checkm2 testrun --threads ${CHECKM2_TESTRUN_THREADS}'..."
        if checkm2 testrun --threads "${CHECKM2_TESTRUN_THREADS}"; then
            touch "${DB_STATUS_DIR}/checkm2.done"
            echo "    concluído e validado."
        else
            echo "    ERRO: 'checkm2 testrun' falhou contra o banco recém-baixado -- suspeito de"
            echo "    corrompido/incompleto. checkm2.done NÃO marcado."
        fi
    fi
    conda deactivate
fi

echo "=== $(date -Iseconds) — Bakta ==="
if [ -f "${DB_STATUS_DIR}/bakta.done" ]; then
    echo "    já concluído, pulando."
elif [ -d "${BAKTA_DB}" ] && [ -n "$(ls -A "${BAKTA_DB}" 2>/dev/null)" ]; then
    echo "    banco já presente em ${BAKTA_DB}, marcando sem baixar de novo."
    touch "${DB_STATUS_DIR}/bakta.done"
else
    conda activate "${SCRIPT_DIR}/envs/bacflow-bakta"
    # Se já existe um tarball local (ex: download anterior que baixou o
    # arquivo mas teve a extração interrompida), instala a partir dele em
    # vez de rebaixar ~30GB -- 'bakta_db install' é o subcomando do próprio
    # bakta pra isso (ao contrário de 'download', não fala com a rede).
    BAKTA_TARBALL="$(find "${DB_ROOT}/bakta_db" -maxdepth 1 -name '*.tar.xz' 2>/dev/null | head -n1)"
    if [ -n "${BAKTA_TARBALL}" ]; then
        echo "    tarball local encontrado em ${BAKTA_TARBALL}, instalando sem rebaixar..."
        bakta_download_step() { bakta_db install --db-file "${BAKTA_TARBALL}" --output "${DB_ROOT}/bakta_db"; }
    else
        bakta_download_step() { bakta_db download --output "${DB_ROOT}/bakta_db" --type full; }
    fi
    if retry_cmd bakta_download_step; then
        # bakta_db não expõe um subcomando de verificação própria (ao
        # contrário do gtdbtk check_install) nem um hash fácil de conferir
        # aqui (o MD5 publicado no Zenodo é por release e ficaria defasado
        # rápido se hardcoded). Heurística: version.json tem que existir e o
        # diretório tem que ter um tamanho plausível pro tipo 'full' (~70GB
        # oficial) -- não é checagem de hash real, mas pega download
        # truncado/parcial, que é o sintoma mais comum de falha de rede.
        BAKTA_VERSION_JSON="${BAKTA_DB}/version.json"
        BAKTA_MIN_SIZE_KB=5000000  # ~5GB -- bem abaixo dos ~70GB esperados, só pra pegar truncamento
        BAKTA_SIZE_KB="$(du -sk "${BAKTA_DB}" 2>/dev/null | cut -f1)"
        if [ ! -f "${BAKTA_VERSION_JSON}" ]; then
            echo "    ERRO: version.json não encontrado em ${BAKTA_DB} após o download. bakta.done NÃO marcado."
        elif [ -z "${BAKTA_SIZE_KB}" ] || [ "${BAKTA_SIZE_KB}" -lt "${BAKTA_MIN_SIZE_KB}" ]; then
            echo "    ERRO: ${BAKTA_DB} tem só ${BAKTA_SIZE_KB:-0}KB (esperado >= ${BAKTA_MIN_SIZE_KB}KB pro tipo 'full')"
            echo "    -- download parece truncado. bakta.done NÃO marcado."
        else
            touch "${DB_STATUS_DIR}/bakta.done"
            echo "    concluído (version.json presente, tamanho plausível: ${BAKTA_SIZE_KB}KB)."
        fi
    fi
    conda deactivate
fi

echo "=== $(date -Iseconds) — GTDB-Tk ==="
if [ -f "${DB_STATUS_DIR}/gtdbtk.done" ]; then
    echo "    já concluído, pulando."
elif [ -d "${GTDBTK_DIR}" ] && [ -n "$(find "${GTDBTK_DIR}" -mindepth 1 -maxdepth 1 -type d 2>/dev/null)" ]; then
    # Não sabemos de antemão o nome exato da pasta que o tarball extrai (varia
    # por release) — checa por qualquer subdiretório real (não só o .tar.gz
    # baixado) como sinal de que já foi extraído antes.
    echo "    banco já parece extraído em ${GTDBTK_DIR}, marcando sem baixar de novo."
    touch "${DB_STATUS_DIR}/gtdbtk.done"
else
    # bacflow-tools traz pigz + aria2c via conda (pinados no envs/tools.yaml) —
    # evita depender de pacotes de sistema (apt/sudo), que nem sempre estão
    # disponíveis (achado testando em servidor sem sudo).
    conda activate "${SCRIPT_DIR}/envs/bacflow-tools"

    # URL versionada (reprodutível) com fallback pra 'latest' se o layout do
    # servidor mudar. O gtdbtk_r<N>_data.tar.gz extrai numa pasta de topo
    # 'release<N>/' — exatamente o que o params.gtdbtk_db do nextflow.config espera.
    GTDBTK_REL_NUM="${GTDBTK_RELEASE#release}"
    GTDBTK_URL_PINNED="https://data.gtdb.ecogenomic.org/releases/${GTDBTK_RELEASE}/${GTDBTK_RELEASE_SUBDIR}/auxillary_files/gtdbtk_package/full_package/gtdbtk_r${GTDBTK_REL_NUM}_data.tar.gz"
    GTDBTK_URL_LATEST="https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz"
    if curl -sfI --max-time 30 "${GTDBTK_URL_PINNED}" >/dev/null 2>&1; then
        GTDBTK_URL="${GTDBTK_URL_PINNED}"
        echo "    usando release fixado: ${GTDBTK_RELEASE}"
    else
        GTDBTK_URL="${GTDBTK_URL_LATEST}"
        echo "    URL do release ${GTDBTK_RELEASE} indisponível — caindo pra 'latest'."
        echo "    ATENÇÃO: se 'latest' já for outro release, a pasta extraída não vai"
        echo "    bater com params.gtdbtk_db (${GTDBTK_RELEASE}) do nextflow.config."
    fi
    GTDBTK_TARBALL="${GTDBTK_DIR}/gtdbtk_data.tar.gz"
    mkdir -p "${GTDBTK_DIR}"

    download_ok=0
    if command -v aria2c &>/dev/null; then
        retry_cmd aria2c -x16 -s16 -k1M -c -d "${GTDBTK_DIR}" -o gtdbtk_data.tar.gz "${GTDBTK_URL}" && download_ok=1
    else
        echo "    aria2c não encontrado — usando wget -c (mais lento, sem paralelismo)."
        retry_cmd wget -c -O "${GTDBTK_TARBALL}" "${GTDBTK_URL}" && download_ok=1
    fi

    if [ "${download_ok}" = "1" ]; then
        extract_ok=0
        if command -v pigz &>/dev/null; then
            echo "    download concluído, descompactando com pigz..."
            pigz -dc -p "$(nproc)" "${GTDBTK_TARBALL}" | tar xf - -C "${GTDBTK_DIR}" && extract_ok=1
        else
            echo "    download concluído, pigz indisponível — descompactando com gzip (mais lento)..."
            tar xzf "${GTDBTK_TARBALL}" -C "${GTDBTK_DIR}" && extract_ok=1
        fi
        if [ "${extract_ok}" = "1" ]; then
            rm -f "${GTDBTK_TARBALL}"
            if [ -d "${GTDBTK_DIR}/${GTDBTK_RELEASE}" ]; then
                # gtdbtk check_install faz hash check real dos arquivos de
                # referência (sai com HASH MISMATCH se algo estiver
                # corrompido/incompleto) -- é exatamente o que teria pego a
                # suspeita de corrupção de banco que o Túlio relatou, antes
                # de um run longo falhar no meio por causa disso. Precisa do
                # env bacflow-gtdbtk (tem o binário gtdbtk), não do
                # bacflow-tools (só tem aria2c/pigz p/ baixar/extrair).
                echo "    extraído, validando com 'gtdbtk check_install'..."
                conda deactivate
                conda activate "${SCRIPT_DIR}/envs/bacflow-gtdbtk"
                if GTDBTK_DATA_PATH="${GTDBTK_DIR}/${GTDBTK_RELEASE}" gtdbtk check_install; then
                    touch "${DB_STATUS_DIR}/gtdbtk.done"
                    echo "    concluído e validado — ${GTDBTK_DIR}/${GTDBTK_RELEASE}"
                else
                    echo "    ERRO: 'gtdbtk check_install' reportou HASH MISMATCH ou arquivo de"
                    echo "    referência faltando. gtdbtk.done NÃO marcado -- banco em"
                    echo "    ${GTDBTK_DIR}/${GTDBTK_RELEASE} precisa ser baixado de novo."
                fi
                conda deactivate
                conda activate "${SCRIPT_DIR}/envs/bacflow-tools"
            else
                echo "    ERRO: extraiu, mas não há pasta '${GTDBTK_RELEASE}' em ${GTDBTK_DIR}."
                echo "    Apareceu: $(find "${GTDBTK_DIR}" -mindepth 1 -maxdepth 1 -type d -printf '%f ' 2>/dev/null)"
                echo "    Alinhe GTDBTK_RELEASE (aqui) e params.gtdbtk_db (nextflow.config). gtdbtk.done NÃO marcado."
            fi
        else
            echo "    falha na descompactação — tarball mantido em ${GTDBTK_TARBALL} pra não perder o download."
        fi
    fi

    conda deactivate
fi

echo "=== $(date -Iseconds) — AMRFinderPlus ==="
# Banco próprio (não o embutido no Bakta) — versionado independente, pra não
# acoplar a atualização do Bakta com o módulo de AMR do bacflow. Usa o env
# bacflow-bakta mesmo (já traz amrfinder_update como dependência do Bakta),
# sem criar um quarto ambiente conda só pra isso.
AMRFINDER_DIR="${DB_ROOT}/amrfinder_db"
if [ -f "${DB_STATUS_DIR}/amrfinder.done" ]; then
    echo "    já concluído, pulando."
elif [ -L "${AMRFINDER_DIR}/latest" ] || { [ -d "${AMRFINDER_DIR}" ] && [ -n "$(find "${AMRFINDER_DIR}" -mindepth 1 -maxdepth 1 -type d 2>/dev/null)" ]; }; then
    echo "    banco já presente em ${AMRFINDER_DIR}, marcando sem baixar de novo."
    touch "${DB_STATUS_DIR}/amrfinder.done"
else
    conda activate "${SCRIPT_DIR}/envs/bacflow-bakta"
    if retry_cmd amrfinder_update -d "${AMRFINDER_DIR}"; then
        touch "${DB_STATUS_DIR}/amrfinder.done"
        echo "    concluído."
    fi
    conda deactivate
fi

echo "=== $(date -Iseconds) — downloads finalizados ==="

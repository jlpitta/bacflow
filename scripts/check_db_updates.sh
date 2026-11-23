#!/usr/bin/env bash
# By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
# At Fiocruz-PE
#
# Relatório local vs. remoto da versão de cada base (CheckM2/Bakta/GTDB-Tk/
# AMRFinderPlus) -- desenhado em 09/11/2026 (motivação: release do banco
# AMRFinderPlus 2026-10-29.1 passou batido). Chamado por --check_db_updates em
# bacflow.nf. SOMENTE LEITURA: nenhum arquivo é baixado ou alterado aqui, só
# curl de diretórios/metadados remotos. Use scripts/update_db.sh para
# atualizar de verdade.
#
# Cada base é versionada de um jeito diferente pela própria ferramenta, então
# cada bloco abaixo usa o mecanismo certo em vez de um esquema genérico:
#   - AMRFinderPlus: nome da pasta datada sob um diretório "compatível com a
#     versão do software" no FTP da NCBI (ex: database/4.2/2026-10-29.1/).
#   - GTDB-Tk: número do release, pasta própria por release no GTDB.
#   - Bakta: version.json local (já grava major/minor/data) vs. a versão mais
#     recente do registro Zenodo (DOI "concept", agrupa todas as versões).
#   - CheckM2: o banco DIAMOND não tem versionamento remoto independente -- a
#     versão é resolvida pela própria versão do pacote checkm2 instalado (ver
#     checkm2/versionControl.py). Não há "remoto" pra comparar; só reportamos
#     o que está pinado localmente.
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DB_ROOT="${SCRIPT_DIR}/dbs"
while [ $# -gt 0 ]; do
    case "$1" in
        --db_root=*) DB_ROOT="${1#--db_root=}"; shift ;;
        --db_root)   DB_ROOT="$2"; shift 2 ;;
        *) echo "ERRO: argumento desconhecido: $1"; exit 1 ;;
    esac
done

CURL_TIMEOUT=20
any_outdated=0

echo "=== Verificação de versão das bases (--db_root ${DB_ROOT}) ==="
echo "(somente leitura -- nenhum download é feito aqui; use --update_db para atualizar)"
echo

# ── AMRFinderPlus ─────────────────────────────────────────────────────────────
echo "--- AMRFinderPlus ---"
AMRFINDER_DIR="${DB_ROOT}/amrfinder_db"
local_ver=""
if [ -L "${AMRFINDER_DIR}/latest" ]; then
    local_ver="$(basename "$(readlink -f "${AMRFINDER_DIR}/latest")")"
elif [ -d "${AMRFINDER_DIR}" ]; then
    local_ver="$(find "${AMRFINDER_DIR}" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' 2>/dev/null | sort -V | tail -1)"
fi
if [ -z "${local_ver}" ]; then
    echo "    local: não instalado"
else
    echo "    local: ${local_ver}"
    compat_dir="$(curl -s --max-time "${CURL_TIMEOUT}" 'https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/' \
        | grep -oE 'href="[0-9]+\.[0-9]+/"' | sed -E 's/href="(.*)\/"/\1/' | sort -V | tail -1)"
    if [ -z "${compat_dir}" ]; then
        echo "    remoto: não foi possível consultar (NCBI FTP indisponível)"
    else
        remote_ver="$(curl -s --max-time "${CURL_TIMEOUT}" "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/${compat_dir}/" \
            | grep -oE 'href="[0-9]{4}-[0-9]{2}-[0-9]{2}\.[0-9]+/"' | sed -E 's/href="(.*)\/"/\1/' | sort -V | tail -1)"
        if [ -z "${remote_ver}" ]; then
            echo "    remoto: não foi possível ler o diretório ${compat_dir}/"
        else
            echo "    remoto: ${remote_ver} (bucket de compatibilidade: ${compat_dir})"
            if [ "${remote_ver}" != "${local_ver}" ]; then
                echo "    >>> ATUALIZAÇÃO DISPONÍVEL"
                any_outdated=1
            else
                echo "    OK: já na versão mais recente"
            fi
        fi
    fi
fi
echo

# ── GTDB-Tk ────────────────────────────────────────────────────────────────────
echo "--- GTDB-Tk ---"
GTDBTK_DIR="${DB_ROOT}/gtdbtk_db"
local_ver="$(find "${GTDBTK_DIR}" -mindepth 1 -maxdepth 1 -type d -printf '%f\n' 2>/dev/null | sort -V | tail -1)"
if [ -z "${local_ver}" ]; then
    echo "    local: não instalado"
else
    echo "    local: ${local_ver}"
    remote_ver="$(curl -s --max-time "${CURL_TIMEOUT}" 'https://data.gtdb.ecogenomic.org/releases/' \
        | grep -oE 'href="release[0-9]+/"' | sed -E 's/href="(.*)\/"/\1/' | sort -V | tail -1)"
    if [ -z "${remote_ver}" ]; then
        echo "    remoto: não foi possível consultar (data.gtdb.ecogenomic.org indisponível)"
    else
        echo "    remoto: ${remote_ver}"
        if [ "${remote_ver}" != "${local_ver}" ]; then
            echo "    >>> ATUALIZAÇÃO DISPONÍVEL -- NÃO é automática via --update_db (decisão deliberada,"
            echo "        ver download_databases.sh: baixar de 'latest' direto não é reprodutível)."
            echo "        Pra atualizar: edite GTDBTK_RELEASE/GTDBTK_RELEASE_SUBDIR em download_databases.sh"
            echo "        E params.gtdbtk_db em nextflow.config pro mesmo release, depois rode"
            echo "        download_databases.sh de novo."
            any_outdated=1
        else
            echo "    OK: já na release mais recente"
        fi
    fi
fi
echo

# ── Bakta ──────────────────────────────────────────────────────────────────────
echo "--- Bakta ---"
BAKTA_VERSION_JSON="${DB_ROOT}/bakta_db/db/version.json"
if [ ! -f "${BAKTA_VERSION_JSON}" ]; then
    echo "    local: não instalado"
else
    local_major="$(python3 -c "import json; print(json.load(open('${BAKTA_VERSION_JSON}'))['major'])" 2>/dev/null)"
    local_minor="$(python3 -c "import json; print(json.load(open('${BAKTA_VERSION_JSON}'))['minor'])" 2>/dev/null)"
    local_date="$(python3 -c "import json; print(json.load(open('${BAKTA_VERSION_JSON}'))['date'])" 2>/dev/null)"
    echo "    local: v${local_major}.${local_minor} (${local_date})"
    # DOI "concept" do Bakta DB no Zenodo (parent record de qualquer versão
    # específica -- agrupa todas, estável entre releases). /versions/latest
    # devolve um redirect (301) apontando pra versão mais recente de fato.
    BAKTA_ZENODO_CONCEPT_ID=4247252
    remote_json="$(curl -s --max-time "${CURL_TIMEOUT}" "https://zenodo.org/api/records/${BAKTA_ZENODO_CONCEPT_ID}/versions/latest")"
    remote_record_url="$(echo "${remote_json}" | python3 -c "import json,sys; print(json.load(sys.stdin).get('location',''))" 2>/dev/null)"
    if [ -z "${remote_record_url}" ]; then
        echo "    remoto: não foi possível consultar (Zenodo indisponível)"
    else
        remote_detail="$(curl -s --max-time "${CURL_TIMEOUT}" "${remote_record_url}")"
        remote_ver="$(echo "${remote_detail}" | python3 -c "import json,sys; print(json.load(sys.stdin).get('metadata',{}).get('version',''))" 2>/dev/null)"
        remote_date="$(echo "${remote_detail}" | python3 -c "import json,sys; print(json.load(sys.stdin).get('metadata',{}).get('publication_date',''))" 2>/dev/null)"
        if [ -z "${remote_ver}" ]; then
            echo "    remoto: não foi possível ler os metadados do registro Zenodo"
        else
            echo "    remoto: v${remote_ver} (${remote_date})"
            if [ "${remote_ver}" != "${local_major}.${local_minor}" ]; then
                echo "    >>> ATUALIZAÇÃO DISPONÍVEL"
                any_outdated=1
            else
                echo "    OK: já na versão mais recente"
            fi
        fi
    fi
fi
echo

# ── CheckM2 ────────────────────────────────────────────────────────────────────
echo "--- CheckM2 ---"
pinned="$(grep -oE 'checkm2=[0-9.]+' "${SCRIPT_DIR}/envs/checkm2.yaml" 2>/dev/null | cut -d= -f2)"
if [ -z "${pinned}" ]; then
    echo "    não foi possível ler o pin em envs/checkm2.yaml"
else
    echo "    pacote checkm2 instalado (pin em envs/checkm2.yaml): ${pinned}"
    echo "    OBS: o banco DIAMOND do CheckM2 não tem versionamento remoto independente --"
    echo "    a versão do banco é resolvida pela própria versão do pacote checkm2"
    echo "    (checkm2/versionControl.py::return_highest_compatible_DB_version). Pra"
    echo "    atualizar o banco, primeiro atualize o pin em envs/checkm2.yaml, reinstale"
    echo "    o env e rode download_databases.sh de novo. Releases do pacote:"
    echo "    https://github.com/chklovski/CheckM2/releases"
fi
echo

if [ "${any_outdated}" = "1" ]; then
    echo "Resultado: pelo menos uma base tem atualização disponível."
    echo "Rode '--update_db' para atualizar AMRFinderPlus/Bakta/CheckM2 automaticamente"
    echo "(GTDB-Tk é manual por design, ver nota acima)."
else
    echo "Resultado: todas as bases verificáveis estão na versão mais recente."
fi

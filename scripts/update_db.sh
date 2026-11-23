#!/usr/bin/env bash
# By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
# At Fiocruz-PE
#
# Atualiza de verdade as bases que scripts/check_db_updates.sh reportou como
# desatualizadas (AMRFinderPlus/Bakta/CheckM2 -- GTDB-Tk fica de fora, ver
# nota abaixo). Chamado por --update_db em bacflow.nf.
#
# NUNCA rode isso automaticamente dentro de um job em lote -- é um passo
# manual deliberado, pra nenhuma resubmissão no meio de uma campanha trocar a
# versão de uma base sem decisão explícita (ver nota de uso em
# check_db_updates.sh e no plano de 09/11/2026 na página bacflow do Notion).
#
# Estratégia: roda check_db_updates.sh primeiro para saber o que de fato está
# desatualizado (evita re-baixar ~30-180GB à toa quando já está tudo certo),
# move a base antiga de cada banco desatualizado pra um .old.<timestamp>/ (não
# apaga -- reversível) e limpa o marcador db_status/<nome>.done pra
# download_databases.sh refazer esse banco específico do zero, reaproveitando
# a mesma lógica de download+validação que ele já tem (checkm2 testrun/
# gtdbtk check_install/bakta version.json+tamanho) -- não duplicada aqui.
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

DB_STATUS_DIR="${SCRIPT_DIR}/db_status"
TS="$(date +%s)"

echo "=== Verificando o que está desatualizado antes de mexer em qualquer coisa ==="
check_output="$(bash "${SCRIPT_DIR}/scripts/check_db_updates.sh" --db_root "${DB_ROOT}")"
echo "${check_output}"
echo

force_redownload() {
    local name="$1" data_dir="$2"
    echo "=== Atualizando ${name} ==="
    if [ -e "${data_dir}" ]; then
        local backup="${data_dir}.old.${TS}"
        echo "    movendo base antiga para ${backup} (não apagada -- reversível)"
        mv "${data_dir}" "${backup}"
    fi
    rm -f "${DB_STATUS_DIR}/${name}.done"
    bash "${SCRIPT_DIR}/download_databases.sh" --db_root "${DB_ROOT}"
}

# ── AMRFinderPlus ──────────────────────────────────────────────────────────
if echo "${check_output}" | grep -A3 '^--- AMRFinderPlus ---' | grep -q 'ATUALIZAÇÃO DISPONÍVEL'; then
    force_redownload "amrfinder" "${DB_ROOT}/amrfinder_db"
else
    echo "=== AMRFinderPlus já atualizado, nada a fazer ==="
fi
echo

# ── Bakta ──────────────────────────────────────────────────────────────────
if echo "${check_output}" | grep -A3 '^--- Bakta ---' | grep -q 'ATUALIZAÇÃO DISPONÍVEL'; then
    force_redownload "bakta" "${DB_ROOT}/bakta_db"
else
    echo "=== Bakta já atualizado, nada a fazer ==="
fi
echo

# ── CheckM2 ────────────────────────────────────────────────────────────────
# check_db_updates.sh nunca marca CheckM2 como "ATUALIZAÇÃO DISPONÍVEL" (não
# há endpoint remoto independente pra isso -- a versão do banco é resolvida
# pela própria versão do pacote checkm2 instalado). Atualizar o banco exige
# primeiro subir o pin em envs/checkm2.yaml e reinstalar o env -- não é algo
# que --update_db pode fazer sozinho.
echo "=== CheckM2: sem ação automática aqui (ver OBS em check_db_updates.sh acima) ==="
echo

# ── GTDB-Tk ────────────────────────────────────────────────────────────────
# Deliberadamente NUNCA automático: baixar de 'latest' sem fixar o release
# quebraria a reprodutibilidade (ver comentário de GTDBTK_RELEASE em
# download_databases.sh) -- trocar de release é decisão humana, feita a dois
# arquivos por vez (download_databases.sh + nextflow.config), não por este
# script.
if echo "${check_output}" | grep -A6 '^--- GTDB-Tk ---' | grep -q 'ATUALIZAÇÃO DISPONÍVEL'; then
    echo "=== GTDB-Tk: atualização disponível, mas NÃO automática (ver instruções no relatório acima) ==="
else
    echo "=== GTDB-Tk já na release mais recente, nada a fazer ==="
fi

echo
echo "=== update_db concluído ==="

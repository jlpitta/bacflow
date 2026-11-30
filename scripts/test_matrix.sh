#!/usr/bin/env bash
# By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
# At Fiocruz-PE
#
# Regression suite covering the bacflow flow matrix: denovo/reference mode,
# hybrid/long-only/short-only samples, each polisher, racon on/off, the
# pacbio (no-Medaka) path, and both CLI and --samplesheet input. Born out of
# a real bug (v0.9.1) that only surfaced because a long-read-only run had
# never been exercised manually — this script exists so the next latent bug
# like that gets caught here instead of in a real run.
#
# Runs sequentially so one crashing test can't corrupt another's work/output
# dirs, and keeps going past a failing test by default so a single bug
# doesn't hide the rest of the matrix. Pass --stop-on-fail to abort instead.
set -uo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_DIR"

THREADS="${THREADS:-32}"
STOP_ON_FAIL=0
STUB_RUN=0
# --db_root: onde estão as 4 bases (checkm2_db, bakta_db, gtdbtk_db,
# amrfinder_db). Sem isso o nextflow.config cai no default ${projectDir}/dbs,
# e se as bases estiverem em outro lugar (ex.: /dados/joao/bacflow_dbs na
# bioinfo3) BAKTA/GTDB-Tk/CheckM2/AMRFinder falham todos -- e, como têm
# errorStrategy 'ignore', o nextflow sai com exit 0 e a suíte dava PASS
# falso (incidente de 23/11/2026: 20/20 "PASS" sem nenhuma base encontrada).
DB_ROOT="${DB_ROOT:-${REPO_DIR}/dbs}"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --stop-on-fail) STOP_ON_FAIL=1 ;;
    --stub) STUB_RUN=1 ;;
    --db_root=*) DB_ROOT="${1#--db_root=}" ;;
    --db_root) shift; DB_ROOT="${1:?--db_root precisa de um caminho}" ;;
    *) echo "argumento desconhecido: $1" >&2; exit 2 ;;
  esac
  shift
done
DB_ROOT="$(cd "$DB_ROOT" 2>/dev/null && pwd || echo "$DB_ROOT")"

# Pré-checagem das bases (só em execução real; stub-run não usa as bases).
# Mesmos caminhos derivados que o nextflow.config usa a partir de db_root.
if [[ $STUB_RUN -eq 0 ]]; then
  missing=()
  for p in "checkm2_db/CheckM2_database/uniref100.KO.1.dmnd" "bakta_db/db" \
           "gtdbtk_db/release232" "amrfinder_db/latest"; do
    [[ -e "$DB_ROOT/$p" ]] || missing+=("$DB_ROOT/$p")
  done
  if [[ ${#missing[@]} -gt 0 ]]; then
    echo "ERRO: bases não encontradas em --db_root=$DB_ROOT:" >&2
    printf '  %s\n' "${missing[@]}" >&2
    echo "Passe --db_root /caminho/das/bases (ou DB_ROOT=...)." >&2
    exit 2
  fi
fi
echo "db_root: $DB_ROOT"

LOG_DIR="test_matrix_logs"
mkdir -p "$LOG_DIR"
SUMMARY="$LOG_DIR/SUMMARY.md"

LONG="genome_test/staphylococcus_aureus_real/long_reads.fastq.gz"
SR1="genome_test/staphylococcus_aureus_real/short_reads_1.fastq.gz"
SR2="genome_test/staphylococcus_aureus_real/short_reads_2.fastq.gz"
REF="genome_test/staphylococcus_aureus_real/reference.fasta"
GSIZE="2.8m"
SS_DENOVO="scripts/test_matrix_samplesheets/denovo_mixed.csv"
SS_REFERENCE="scripts/test_matrix_samplesheets/reference_mixed.csv"

# M. genitalium isn't in AMRFinderPlus's curated --organism list (confirmed
# manually while building MATCH_ORGANISM) -- used only by O1, to exercise the
# no-match fallback path instead of the S. aureus dataset, which always matches.
MYCO_LONG="genome_test/mycoplasma_genitalium_synthetic/long_reads.fastq.gz"
MYCO_SR1="genome_test/mycoplasma_genitalium_synthetic/short_reads_1.fastq.gz"
MYCO_SR2="genome_test/mycoplasma_genitalium_synthetic/short_reads_2.fastq.gz"
MYCO_REF="genome_test/mycoplasma_genitalium_synthetic/reference.fasta"
MYCO_GSIZE="580000"

# Acha o conda.sh de qualquer instalação em uso (miniforge3, anaconda3,
# mambaforge...) e ativa pelo PREFIXO, não pelo nome -- mesmo bug/fix já
# aplicado em download_databases.sh (commit d428fab): os envs são
# self-contained em envs/bacflow-X (prefixo), não registrados por nome no
# conda global, então "conda activate bacflow-tools" por nome nunca resolve
# (falha com EnvironmentNameNotFound, silenciosamente ignorado por este
# script não ter 'set -e', deixando a suíte inteira rodar sem nenhum env
# ativado e todo teste falhando de um jeito confuso).
if command -v conda &>/dev/null; then
    CONDA_BASE="$(conda info --base)"
elif command -v mamba &>/dev/null; then
    CONDA_BASE="$(mamba info --base 2>/dev/null)"
fi
CONDA_BASE="${CONDA_BASE:-${HOME}/miniforge3}"
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate "${REPO_DIR}/envs/bacflow-tools"

declare -a TEST_IDS=(D1 D2 D3 D4 D5 D6 D7 D8 D9 D10 R1 R2 R3 R4 R5 R6 S1 S2 S3 O1)
declare -A TEST_DESC=(
  [D1]="denovo hybrid +ref polypolish"
  [D2]="denovo hybrid +ref polypolish racon"
  [D3]="denovo hybrid +ref nextpolish"
  [D4]="denovo hybrid +ref polisher=none"
  [D5]="denovo hybrid -ref (BUSCO) polypolish"
  [D6]="denovo long-only +ref"
  [D7]="denovo long-only -ref (BUSCO)"
  [D8]="denovo short-only(Unicycler) +ref"
  [D9]="denovo short-only(Unicycler) -ref (BUSCO)"
  [D10]="denovo hybrid +ref platform=pacbio +flye_mode=nano-hq (skips Medaka; flye_mode overridden since test reads aren't real HiFi)"
  [R1]="reference hybrid polypolish"
  [R2]="reference hybrid nextpolish"
  [R3]="reference hybrid polisher=none"
  [R4]="reference long-only polypolish (fixed in v0.9.2 -- was silently dropping post-polish stages via inner join)"
  [R5]="reference long-only polisher=none (control for R4)"
  [R6]="reference hybrid polypolish racon"
  [S1]="samplesheet denovo mixed(hybrid+longonly+shortonly) +ref"
  [S2]="samplesheet denovo mixed(hybrid+longonly+shortonly) -ref (BUSCO)"
  [S3]="samplesheet reference mixed(hybrid+longonly) (fixed in v0.9.2 -- Medaka wasn't running for any sample)"
  [O1]="denovo hybrid +ref, M. genitalium dataset -- AMRFinder organism match expected to fail (safe fallback to generic db)"
)

# Fills the `args` nameref with the nextflow CLI flags for a given test id.
build_args() {
  local id="$1"
  local -n out=$2
  out=(--t "$THREADS" --db_root "$DB_ROOT")
  case "$id" in
    D1)  out+=(--long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_d1 --reference "$REF") ;;
    D2)  out+=(--long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_d2 --reference "$REF" --use_racon) ;;
    D3)  out+=(--long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_d3 --reference "$REF" --polisher nextpolish) ;;
    D4)  out+=(--long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_d4 --reference "$REF" --polisher none) ;;
    D5)  out+=(--long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_d5) ;;
    D6)  out+=(--long_reads "$LONG" --genome_size "$GSIZE" --sample_name sa_d6 --reference "$REF") ;;
    D7)  out+=(--long_reads "$LONG" --genome_size "$GSIZE" --sample_name sa_d7) ;;
    D8)  out+=(--short_reads_1 "$SR1" --short_reads_2 "$SR2" --sample_name sa_d8 --reference "$REF") ;;
    D9)  out+=(--short_reads_1 "$SR1" --short_reads_2 "$SR2" --sample_name sa_d9) ;;
    D10) out+=(--long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_d10 --reference "$REF" --platform pacbio --flye_mode nano-hq) ;;
    R1)  out+=(--mode reference --long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_r1 --reference "$REF") ;;
    R2)  out+=(--mode reference --long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_r2 --reference "$REF" --polisher nextpolish) ;;
    R3)  out+=(--mode reference --long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_r3 --reference "$REF" --polisher none) ;;
    R4)  out+=(--mode reference --long_reads "$LONG" --genome_size "$GSIZE" --sample_name sa_r4 --reference "$REF") ;;
    R5)  out+=(--mode reference --long_reads "$LONG" --genome_size "$GSIZE" --sample_name sa_r5 --reference "$REF" --polisher none) ;;
    R6)  out+=(--mode reference --long_reads "$LONG" --short_reads_1 "$SR1" --short_reads_2 "$SR2" --genome_size "$GSIZE" --sample_name sa_r6 --reference "$REF" --use_racon) ;;
    S1)  out+=(--samplesheet "$SS_DENOVO" --reference "$REF") ;;
    S2)  out+=(--samplesheet "$SS_DENOVO") ;;
    S3)  out+=(--mode reference --samplesheet "$SS_REFERENCE" --reference "$REF") ;;
    O1)  out+=(--long_reads "$MYCO_LONG" --short_reads_1 "$MYCO_SR1" --short_reads_2 "$MYCO_SR2" --genome_size "$MYCO_GSIZE" --sample_name sa_o1 --reference "$MYCO_REF") ;;
    *) echo "unknown test id: $id" >&2; return 1 ;;
  esac
}

# Desde 30/11/2026 o modo em lote (GTDB-Tk e CheckM2) é o PADRÃO, então a
# matriz sem flags extras já exercita os lotes. Os extras abaixo garantem que
# o modo por amostra (legado, --X_batch false) continua coberto, e que o
# agrupamento real (lote de 2 com várias amostras no samplesheet) também:
#   D1 -- denovo híbrido, os dois por amostra
#   D8 -- short-only, CheckM2 por amostra (GTDB-Tk em lote de 1)
#   D9 -- short-only, GTDB-Tk por amostra (CheckM2 em lote de 1)
#   S1 -- samplesheet: GTDB-Tk por amostra + CheckM2 em lotes de 2
#   S2 -- samplesheet: CheckM2 por amostra + GTDB-Tk em lotes de 2
#   S3 -- samplesheet modo reference, os dois por amostra
declare -A EXTRA_FLAGS=(
  [D1]="--gtdbtk_batch false --checkm2_batch false"
  [D5]="--target_coverage 100"
  [D8]="--checkm2_batch false"
  [D9]="--gtdbtk_batch false"
  [S1]="--gtdbtk_batch false --checkm2_batch_size 2 --target_coverage 50"
  [S2]="--checkm2_batch false --gtdbtk_batch_size 2"
  [S3]="--gtdbtk_batch false --checkm2_batch false"
)

echo "| id | descricao | status | duracao(s) | succeeded | failed | erro |" > "$SUMMARY"
echo "|---|---|---|---|---|---|---|" >> "$SUMMARY"

for id in "${TEST_IDS[@]}"; do
  echo "=== [$id] ${TEST_DESC[$id]} ==="
  args=()
  build_args "$id" args
  extra="${EXTRA_FLAGS[$id]:-}"

  outdir="test_run_${id}"
  workdir="work_test_${id}"
  logfile="$LOG_DIR/${id}.log"
  rm -rf "$outdir" "$workdir"

  stub_flag=()
  [[ $STUB_RUN -eq 1 ]] && stub_flag=(-stub-run)

  start_ts=$(date +%s)
  # shellcheck disable=SC2086
  nextflow run bacflow.nf -w "$workdir" --outdir "$outdir" "${stub_flag[@]}" "${args[@]}" $extra > "$logfile" 2>&1
  exit_code=$?
  end_ts=$(date +%s)
  duration=$(( end_ts - start_ts ))

  succeeded=$(grep -oE 'Succeeded[[:space:]]*:[[:space:]]*[0-9]+' "$logfile" | grep -oE '[0-9]+' | tail -1)
  failed=$(grep -oE 'Failed[[:space:]]*:[[:space:]]*[0-9]+' "$logfile" | grep -oE '[0-9]+' | tail -1)

  err_line="${extra:+extra: $extra}"
  [[ -z "$err_line" ]] && err_line="-"
  if [[ $exit_code -ne 0 ]]; then
    status="FAIL"
    fail_line=$(grep -m1 -E 'ERROR ~|Exception' "$logfile" | tr '|' '¦' | cut -c1-160)
    [[ -z "$fail_line" ]] && fail_line="(exit $exit_code, ver $logfile)"
    err_line="${extra:+[extra: $extra] }$fail_line"
  else
    status="PASS"
  fi

  # Exit 0 não basta: processos com errorStrategy 'ignore' (BAKTA, GTDB-Tk,
  # CheckM2, AMRFinder, ...) podem falhar sem derrubar o nextflow. No dataset
  # de teste tudo deveria rodar, então qualquer tarefa cuja ÚLTIMA tentativa
  # terminou FAILED vira FAIL do cenário. Tarefas que falharam e depois
  # completaram num retry (errorStrategy 'retry') não contam.
  ignored_failed=""
  trace="$outdir/pipeline_info/execution_trace.txt"
  if [[ $STUB_RUN -eq 0 && "$status" == "PASS" && -s "$trace" ]]; then
    ignored_failed=$(awk -F'\t' '
      NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
      { last[$h["name"]] = $h["status"] }
      END { for (n in last) if (last[n]=="FAILED") print n }' "$trace" | sort | paste -sd';' -)
    if [[ -n "$ignored_failed" ]]; then
      status="FAIL"
      err_line="${extra:+[extra: $extra] }tarefas falharam (ignoradas pelo nextflow): $(echo "$ignored_failed" | tr '|' '¦' | cut -c1-300)"
    fi
  elif [[ $STUB_RUN -eq 0 && "$status" == "PASS" ]]; then
    status="FAIL"
    err_line="${extra:+[extra: $extra] }execution_trace.txt ausente -- não dá pra verificar tarefas ignoradas"
  fi

  # O1's real invariant is "the pipeline doesn't crash when AMRFinder has no
  # organism match" -- it does NOT control what AMRFinderPlus's curated
  # organism list contains, and that list grows over time (confirmed
  # 2026-11-09: a db update added Mycoplasma/Mycoplasmoides, which made the
  # fallback path stop triggering for this dataset). Treating a match as FAIL
  # made this test flake on every unrelated db update instead of only on an
  # actual pipeline crash -- downgraded to an informational note; status
  # stays whatever the exit code already determined above.
  # Só chega aqui com PASS se nenhuma tarefa (inclusive AMRFinder) falhou --
  # antes, organism.txt vazio por AMRFinder sem base era lido como "fallback
  # confirmed" (falso positivo de 23/11/2026).
  if [[ "$id" == "O1" && "$status" == "PASS" ]]; then
    org_file="$outdir/sa_o1/taxonomy/amrfinder_organism/organism.txt"
    # MATCH_ORGANISM escreve só um \n quando não há match -- -s sozinho
    # tratava isso como match ("matched vazio"). Exige conteúdo não-branco.
    if [[ -n "$(tr -d '[:space:]' < "$org_file" 2>/dev/null)" ]]; then
      err_line="note: organism.txt matched '$(tr -d '\n' < "$org_file")' -- AMRFinder db now recognizes this organism, fallback path not exercised this run (not a bug)"
    else
      err_line="fallback confirmed: organism.txt empty as expected"
    fi
  fi

  printf "| %s | %s | %s | %s | %s | %s | %s |\n" \
    "$id" "${TEST_DESC[$id]}" "$status" "$duration" "${succeeded:-?}" "${failed:-0}" "$err_line" >> "$SUMMARY"

  echo "  -> $status (${duration}s), exit=$exit_code"

  if [[ "$status" == "FAIL" && $STOP_ON_FAIL -eq 1 ]]; then
    echo "Parando na primeira falha (--stop-on-fail): $id"
    break
  fi
done

echo
echo "Resumo final em $SUMMARY:"
cat "$SUMMARY"

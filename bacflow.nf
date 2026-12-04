#!/usr/bin/env nextflow
// bacflow — Pipeline Nextflow para montagem de genoma long-read com polimento híbrido
// By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
// At Fiocruz-PE
// Tue 16 Jun 2026 15:42 -03 (Primeira versão)
// Thu 02 Jul 2026 12:20 -03 (Montagem short-read-only via Unicycler; remoção do modo híbrido Unicycler; fix de amostras derrubadas silenciosamente no polishing)
nextflow.enable.dsl = 2

include { CHOPPER           } from './modules/local/chopper'
include { SEQKIT_DOWNSAMPLE } from './modules/local/seqkit_downsample'
include { RASUSA            } from './modules/local/rasusa'
include { FASTP             } from './modules/local/fastp'
include { FASTQC_RAW; FASTQC_TRIMMED } from './modules/local/fastqc'
include { NANOSTAT_RAW; NANOSTAT_TRIMMED } from './modules/local/nanostat'
include { NANOCOMP          } from './modules/local/nanocomp'
include { FLYE              } from './modules/local/flye'
include { UNICYCLER         } from './modules/local/unicycler'
include { RACON             } from './modules/local/racon'
include { MEDAKA            } from './modules/local/medaka'
include { POLYPOLISH        } from './modules/local/polypolish'
include { NEXTPOLISH        } from './modules/local/nextpolish'
include { QUAST; QUAST_PREPOLISH; QUAST_POSTPOLISH } from './modules/local/quast'
include { BUSCO; BUSCO_PREPOLISH; BUSCO_POSTPOLISH } from './modules/local/busco'
include { CHECKM2; CHECKM2_PREPOLISH; CHECKM2_POSTPOLISH; CHECKM2_BATCH; SPLIT_CHECKM2 } from './modules/local/checkm2'
include { MULTIQC } from './modules/local/multiqc'
include { SAMPLE_SUMMARY; DASHBOARD } from './modules/local/dashboard'
include { DNAAPLER_FLYE; DNAAPLER_UNICYCLER } from './modules/local/dnaapler'
include { BAKTA } from './modules/local/bakta'
include { GTDBTK; GTDBTK_BATCH; SPLIT_GTDBTK } from './modules/local/gtdbtk'
include { MATCH_ORGANISM; AMRFINDER_PREPOLISH; AMRFINDER_POSTPOLISH } from './modules/local/amrfinder'
include { ABRICATE } from './modules/local/abricate'

// ─── banner ──────────────────────────────────────────────────────────────────
// Plain text, no ANSI colors — this also gets written to .nextflow.log and any
// redirected run log, where color escape codes would just show up as garbage.
def bacflow_banner() {
    '''
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⡴⠃⠀⠀⠀⠀⠀⠀⠀
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⡾⠁⠀⠀⢀⡄⠀⠀⠀⠀
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠠⡄⠀⠀⠀⠀⠀⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣾⠃⠀⠀⢀⣾⠀⠀⠀⠀⠀
   ⠀⠀⠀⠀⠓⢦⠀⠀⠀⠀⠀⢹⡀⠀⠀⠀⣰⠃⠀⢀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢰⡿⠀⠀⠀⣼⡇⠀⠀⠀⠀⠀
   ⠀⠀⠀⠀⠀⠈⢧⣀⣀⣀⣀⣸⡇⠀⢀⡞⠁⠀⠀⣾⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢸⡇⠀⠀⠀⣿⠀⠀⠀⠀⠀⠀
   ⠀⠀⠀⠀⢀⣴⣾⣿⣿⣿⣿⣿⣿⡶⣾⣀⠀⠀⠀⣿⠀⠀⣄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢸⡇⠀⠀⠀⣿⠀⠀⠀⠀⠀⠀
   ⡄⠀⠀⣴⣿⣿⣿⣿⣿⣿⣿⠃⡄⠀⣿⣿⣿⣶⣴⡏⠀⠀⢸⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢸⣧⠀⠀⠀⣿⡀⠀⠀⠀⠀⠀
   ⠘⣆⣸⣿⣿⣿⣿⣿⣿⣿⣿⣴⣷⣶⣿⣿⣿⣿⣿⣿⣶⣤⣸⡇⠀⠀⢀⠔⠉⠀⠀⣠⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⣿⡀⠀⠀⣿⣇⠀⠀⠀⠀⠀
   ⠀⠈⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣶⣤⡋⠀⠀⠀⠀⡇⠀⠀⠀⣀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢻⣧⠀⠀⠸⣿⡄⠀⠀⠀⠀
   ⠀⠀⢿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣷⣤⡀⠀⣿⠀⢀⡴⠁⠀⠀⠀⠀⠀⠀⠀⢀⠀⠀⠀⠈⢿⣧⠀⠀⠙⣿⣆⠀⠀⠀
   ⠀⠀⠘⢿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣷⣯⣖⠃⠀⠀⠀⠀⣠⡴⠃⠀⠀⡼⠀⠀⠀⠀⠈⢿⣷⡄⠀⠈⢻⣷⡀⠀
   ⠀⢀⣀⣈⡿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣶⣤⣴⠾⠋⠀⠀⣠⠞⠁⠀⠀⠀⠀⠀⠀⠹⣿⣦⠀⠀⠹⣿⡀
   ⠚⠉⠁⠀⠀⣨⡿⢿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣷⣦⣀⢰⡇⠀⠀⠀⠀⢀⡞⠀⠀⠀⠈⢿⣧⠀⠀⢻⣇
   ⠀⠀⠀⠀⠚⠉⠀⠀⢸⠛⢿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣦⣀⠀⠀⡠⠊⠀⠀⠀⠀⠀⠈⣿⡆⠀⢸⣿
   ⠀⠀⠀⠀⠀⠀⠀⠀⡿⠀⠀⠉⠻⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣷⡿⠴⠒⠒⠒⠀⣠⠖⠂⢹⣷⠀⢸⣿
   ⠀⠀⠀⠀⠀⠀⢠⠞⠁⠀⠀⠀⠀⢸⡟⠻⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣤⡴⠖⠚⠋⠁⠀⠀⢸⣿⠀⣾⡏
   ⠀⠀⠀⠀⠀⠀⠘⠀⠀⠀⠀⠀⠀⠸⡇⠀⠈⣹⠿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⠀⠀⠀⠀⠀⠀⠀⠘⣿⣼⡿⠁
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠠⠶⠛⠛⠉⠁⠀⠈⣻⠿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⠋⠉⠙⠓⠢⣄⠀⢸⣿⡟⠁⠀
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠋⠀⠈⠹⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣀⣀⣀⣀⣀⣤⣶⣿⡟⠀⠀⠀
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡼⠀⠀⠀⠀⣿⢈⡿⠿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⠛⠛⠛⠛⠛⠛⠛⣹⣿⠃⠀⠀⠀
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠀⠀⠀⠀⢰⡟⠉⠀⢠⡾⠛⠻⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣿⣅⠀⠀⠀⠀⠀⠀⣰⣿⠋⠀⠀⠀⠀
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠨⠀⠀⢠⡏⠀⠀⠀⠀⣹⢻⠿⢿⣿⣿⣿⠿⠟⠋⠁⠙⠿⣷⣶⣤⣤⣴⣾⡿⠁⠀⠀⠀⠀⠀
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣠⠞⠀⠀⠀⠀⢀⠏⠈⢧⠀⢷⠀⠹⣆⠀⠀⠀⠀⠀⠈⠉⠙⠛⠉⠁⠀⠀⠀⠀⠀⠀⠀
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠁⠀⠀⠀⠀⣠⠋⠀⠀⠈⠁⢸⠀⠀⠙⢇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
   ⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠋⠀⠀⠀⠘⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀

██████╗   █████╗   ██████╗ ███████╗ ██╗       ██████╗  ██╗    ██╗
██╔══██╗ ██╔══██╗ ██╔════╝ ██╔════╝ ██║      ██╔═══██╗ ██║    ██║
██████╔╝ ███████║ ██║      █████╗   ██║      ██║   ██║ ██║ █╗ ██║
██╔══██╗ ██║  ██║ ██║      ██╔══╝   ██║      ██║   ██║ ██║███╗██║
██████╔╝ ██║  ██║ ╚██████╗ ██║      ███████╗ ╚██████╔╝ ╚███╔███╔╝
╚═════╝  ╚═╝  ╚═╝  ╚═════╝ ╚═╝      ╚══════╝  ╚═════╝   ╚══╝╚══╝

                    by João Pitta and Beatriz Toscano
'''
}

// ─── helpers ─────────────────────────────────────────────────────────────────

def platform_defaults(platform) {
    if (platform == 'ont') {
        return [flye_mode: 'nano-hq', medaka_model: 'r1041_e82_400bps_hac_g632']
    } else if (platform == 'pacbio') {
        return [flye_mode: 'pacbio-hifi', medaka_model: null]
    } else { // mgicyclone
        return [flye_mode: 'nano-raw', medaka_model: 'r941_min_hac_g507']
    }
}

def resolved_flye_mode(params) {
    params.flye_mode ?: platform_defaults(params.platform).flye_mode
}

def resolved_medaka_model(params) {
    params.medaka_model ?: platform_defaults(params.platform).medaka_model
}

def help_message() {
    log.info """
    ╔══════════════════════════════════════════════════════════╗
    ║              bacflow v${workflow.manifest.version}                    ║
    ║        Long-Read Genome Assembly Pipeline                ║
    ╚══════════════════════════════════════════════════════════╝

    Usage:
      nextflow run bacflow.nf [options]

    Input (single-sample):
      --long_reads FILE       Long reads FASTQ.GZ (required, unless assembling short-read-only)
      --genome_size SIZE      Genome size, e.g. 5m, 2.4g (required when --long_reads is given)
      --sample_name NAME      Output prefix [default: sample]
      --short_reads_1 FILE    Short reads R1 (required for short-read polishing; alone, without
                               --long_reads, triggers short-read-only assembly via Unicycler)
      --short_reads_2 FILE    Short reads R2

    Input (multi-sample):
      --samplesheet FILE      CSV with columns: sample,long_reads,short_reads_1,short_reads_2,genome_size
                               (long_reads may be left empty per-sample for short-read-only assembly;
                               a samplesheet can freely mix hybrid, long-only and short-only samples)

    Mode:
      --mode MODE             denovo | reference [default: denovo]
      --reference FILE        Reference FASTA (required for --mode reference; optional QUAST comparison in denovo)
                               In denovo mode, when omitted, BUSCO pre/post-polish runs instead
                               of reference-based QUAST comparison (gene completeness signal)
      --busco_lineage NAME    BUSCO lineage dataset [default: bacteria_odb10] (only used when --reference is not set)
      --checkm2_db PATH       Path to CheckM2 DIAMOND database [default: ~/checkm2_db/CheckM2_database/uniref100.KO.1.dmnd]
                               CheckM2 (completeness + contamination) always runs, regardless of --reference
      --bakta_db PATH         Path to the Bakta annotation database [default: ~/bakta_db/db]
                               Bakta (genome annotation) always runs on the final assembly, regardless of --reference
      --gtdbtk_db PATH        Path to the GTDB-Tk reference data [default: ~/gtdbtk_db/release232]
                               GTDB-Tk (taxonomic classification) always runs on the final assembly, regardless of --reference
      --amrfinder_db PATH     Path to the AMRFinderPlus database [default: ~/amrfinder_db/latest]
                               AMRFinderPlus always runs on the final assembly, regardless of --reference

    Assembler (automatic, no flag):
      Samples with --long_reads are assembled with Flye.
      Samples with only short reads are assembled with Unicycler (SPAdes-based, short-read-only).
      --mode reference always requires --long_reads.

    Platform:
      --platform PLATFORM     mgicyclone | ont | pacbio [default: mgicyclone]
      --flye_mode MODE        Override platform flye mode
      --medaka_model MODEL    Override platform medaka model

    Polishing:
      --use_racon             Enable Racon polishing before Medaka
      --polisher POLISHER     Short-read polisher: polypolish (default), nextpolish, none
      --nextpolish_rounds N   NextPolish rounds, 1-4 [default: 1] (only with --polisher nextpolish)

    Filtering:
      --min_quality N         chopper minimum Q-score [default: 10]
      --min_length N          chopper minimum read length bp [default: 500]
      --target_coverage N     rasusa target coverage (e.g. 100); takes priority over --downsample [default: 0 = disabled]
      --downsample N          Legacy: max reads after filtering via seqkit head (fixed count, not coverage-aware); 0 = no limit [default: 0]

    Taxonomy performance:
      --gtdbtk_batch BOOL     Classify GTDB-Tk in batches instead of one call per sample (pays the ~94GB database
                               load cost once per batch instead of once per sample); use --gtdbtk_batch false
                               for one call per sample [default: true]
      --gtdbtk_batch_size N   Samples per GTDB-Tk batch, only with --gtdbtk_batch [default: 20]
      --checkm2_batch BOOL    Run CheckM2 in batches instead of one call per sample (same idea as --gtdbtk_batch;
                               smaller absolute gain -- CheckM2's DB is ~2.9GB vs GTDB-Tk's ~94GB); use
                               --checkm2_batch false for one call per sample [default: true]
      --checkm2_batch_size N  Samples per CheckM2 batch, only with --checkm2_batch [default: 20]

    Database maintenance:
      --check_db_updates      Report local vs. latest remote version of each database (CheckM2/Bakta/GTDB-Tk/
                               AMRFinderPlus) and exit. Read-only, never downloads anything -- safe to run as the
                               first line of every PBS/batch job for reproducibility logging.
      --update_db             Force-update databases that are out of date and exit (does not run the pipeline).
                               Never run this automatically inside a batch job -- it's a deliberate manual step.
                               GTDB-Tk is NOT auto-updated (see scripts/update_db.sh for why).

    Resources:
      --t N                   Total CPUs [default: 8]
      --outdir DIR            Output directory [default: results]

    Profiles:
      -profile mamba          Use mamba (default)
      -profile conda          Use conda
      -profile micromamba     Use micromamba
    """.stripIndent()
}

// ─── parâmetros booleanos vindos da linha de comando ───────────────────────
// Nextflow 26.04: `--x false` chega como a STRING "false" (não Boolean), e
// string não-vazia é verdadeira no Groovy -- testado isoladamente em
// 30/11/2026. Não importava enquanto os flags de lote eram default false
// (só se passava o flag pra ligar); com lote como padrão, desligar via
// `--gtdbtk_batch false` precisa funcionar. Aceita true/false/yes/no/1/0;
// qualquer outro valor é erro explícito em vez de ligar em silêncio.
// 30/11/2026: usado em TODOS os flags booleanos (help, check_db_updates,
// update_db, use_racon, gtdbtk_batch, checkm2_batch) -- antes, por ex.,
// `--update_db false` disparava a atualização das bases e `--use_racon false`
// ligava o Racon.
def as_bool(name) {
    def v = params[name]
    if (v instanceof Boolean) return v
    def t = v.toString().trim().toLowerCase()
    if (t in ['true', 'yes', '1']) return true
    if (t in ['false', 'no', '0']) return false
    error "--${name}: valor inválido '${v}' (use true ou false)"
}

// ─── lotes determinísticos (GTDB-Tk/CheckM2 em modo batch) ───────────────────
// 30/11/2026: antes os lotes eram montados com .buffer(size:, remainder:true)
// na ordem de CHEGADA das amostras, que muda a cada execução -- a composição
// de cada lote mudava, o hash da tarefa mudava e o -resume rerodava TODOS os
// lotes de GTDB-Tk/CheckM2 (visto no passo 3, 27 amostras). Ordenar antes do
// buffer resolveria o cache mas viraria barreira (nenhum lote começa antes da
// amostra mais lenta) e uma amostra que caísse deslocaria todos os lotes
// seguintes. Em vez disso o lote de cada amostra é fixado pela posição dela
// no samplesheet (lote = posição / tamanho), dentro do "pool" de amostras que
// de fato chega naquele ponto do pipeline:
//   'long'  -- amostras com long_reads (rota Flye; modo reference é só isso)
//   'short' -- amostras só com short reads (rota Unicycler)
//   'all'   -- todas (GTDB-Tk roda nas duas rotas)
// groupKey(lote, tamanho_esperado) faz o groupTuple soltar cada lote assim
// que as amostras DELE chegam (mantém o paralelismo do buffer); se uma amostra
// falha antes (errorStrategy 'ignore'), só o lote dela fica incompleto e sai
// no fim via remainder:true (OBRIGATÓRIO -- sem ele o groupTuple descarta o
// grupo incompleto sem avisar). Dentro do lote a ordem também é fixada pela
// posição, senão a lista de amostras/arquivos mudaria de ordem e o hash junto.
// Testado isoladamente em Nextflow 26.04.6 (chegada embaralhada + amostra
// faltando) antes de entrar aqui.
def batch_order(pool) {
    def rows
    if (params.samplesheet) {
        rows = file(params.samplesheet).splitCsv(header: true)
            .collect { row -> [row.sample, row.long_reads ? true : false] }
    } else {
        rows = [[params.sample_name, params.long_reads ? true : false]]
    }
    return rows
        .findAll { r -> pool == 'all' || (pool == 'long' ? r[1] : !r[1]) }
        .collect { r -> r[0] }
}

def deterministic_batches(ch, size, pool) {
    def order = batch_order(pool)
    def idx = [:]
    order.eachWithIndex { s, i -> idx[s] = i }
    def n = order.size()
    return ch
        .map { s, f ->
            if (!idx.containsKey(s)) error "deterministic_batches: amostra '${s}' não está no plano de lotes (pool '${pool}')"
            def i = idx[s]
            def b = i.intdiv(size)
            tuple(groupKey(b, Math.min(size, n - b * size)), i, s, f)
        }
        .groupTuple(remainder: true)
        .map { k, is, ss, fs ->
            def t = [is, ss, fs].transpose().sort { e -> e[0] }
            tuple(t.collect { e -> e[1] }, t.collect { e -> e[2] })
        }
}

// ─── GTDB-Tk: por-amostra ou em lotes (--gtdbtk_batch) ───────────────────────
// Sub-workflow reusado pelos dois pontos de chamada (denovo e reference) --
// evita duplicar a lógica de lote/split nos dois lugares. Com
// --gtdbtk_batch false, GTDBTK por amostra (comportamento antigo); ligado
// (default desde 30/11/2026), agrupa em lotes de --gtdbtk_batch_size
// (default 20) via deterministic_batches() (definido logo acima).
workflow RUN_GTDBTK {
    take:
    ch_assemblies   // tuple(sample, path)

    main:
    def ch_out
    if (as_bool('gtdbtk_batch')) {
        def ch_batched = deterministic_batches(ch_assemblies, params.gtdbtk_batch_size as int, 'all')
        GTDBTK_BATCH(ch_batched)
        SPLIT_GTDBTK(GTDBTK_BATCH.out.report)
        ch_out = SPLIT_GTDBTK.out.split
            .flatMap { samples, dir -> samples.collect { s -> tuple(s, file("${dir}/${s}_gtdbtk")) } }
    } else {
        GTDBTK(ch_assemblies)
        ch_out = GTDBTK.out.report
    }

    emit:
    report = ch_out
}

// ─── CheckM2: por-amostra ou em lotes (--checkm2_batch) ──────────────────────
// Mesmo padrão de RUN_GTDBTK acima, mas em 3 variantes porque CheckM2 é
// chamado em 3 contextos diferentes no pipeline (CHECKM2/CHECKM2_PREPOLISH/
// CHECKM2_POSTPOLISH, cada um com seu próprio publishDir no caminho
// não-batch) -- o comando de fato rodado em modo batch é idêntico nos três,
// então CHECKM2_BATCH/SPLIT_CHECKM2 (modules/local/checkm2.nf) são
// compartilhados pelas 3 variantes.
workflow RUN_CHECKM2 {
    take:
    ch_assemblies   // tuple(sample, path)

    main:
    def ch_out
    if (as_bool('checkm2_batch')) {
        def ch_batched = deterministic_batches(ch_assemblies, params.checkm2_batch_size as int, 'short')
        CHECKM2_BATCH(ch_batched)
        SPLIT_CHECKM2(CHECKM2_BATCH.out.report, 'checkm2')
        ch_out = SPLIT_CHECKM2.out.split
            .flatMap { samples, dir -> samples.collect { s -> tuple(s, file("${dir}/${s}_checkm2")) } }
    } else {
        CHECKM2(ch_assemblies)
        ch_out = CHECKM2.out.report
    }

    emit:
    report = ch_out
}

workflow RUN_CHECKM2_PREPOLISH {
    take:
    ch_assemblies   // tuple(sample, path)

    main:
    def ch_out
    if (as_bool('checkm2_batch')) {
        def ch_batched = deterministic_batches(ch_assemblies, params.checkm2_batch_size as int, 'long')
        CHECKM2_BATCH(ch_batched)
        SPLIT_CHECKM2(CHECKM2_BATCH.out.report, 'checkm2_prepolish')
        ch_out = SPLIT_CHECKM2.out.split
            .flatMap { samples, dir -> samples.collect { s -> tuple(s, file("${dir}/${s}_checkm2")) } }
    } else {
        CHECKM2_PREPOLISH(ch_assemblies)
        ch_out = CHECKM2_PREPOLISH.out.report
    }

    emit:
    report = ch_out
}

workflow RUN_CHECKM2_POSTPOLISH {
    take:
    ch_assemblies   // tuple(sample, path)

    main:
    def ch_out
    if (as_bool('checkm2_batch')) {
        def ch_batched = deterministic_batches(ch_assemblies, params.checkm2_batch_size as int, 'long')
        CHECKM2_BATCH(ch_batched)
        SPLIT_CHECKM2(CHECKM2_BATCH.out.report, 'checkm2_postpolish')
        ch_out = SPLIT_CHECKM2.out.split
            .flatMap { samples, dir -> samples.collect { s -> tuple(s, file("${dir}/${s}_checkm2")) } }
    } else {
        CHECKM2_POSTPOLISH(ch_assemblies)
        ch_out = CHECKM2_POSTPOLISH.out.report
    }

    emit:
    report = ch_out
}

// ─── parse samplesheet ───────────────────────────────────────────────────────

def parse_samplesheet(csv_file) {
    Channel.fromPath(csv_file)
        .splitCsv(header: true)
        .map { row ->
            def sample     = row.sample
            def long_reads = row.long_reads ? file(row.long_reads) : null
            def r1         = row.short_reads_1 ? file(row.short_reads_1) : null
            def r2         = row.short_reads_2 ? file(row.short_reads_2) : null

            if (!long_reads && !(r1 && r2)) {
                error "Sample ${sample}: provide long_reads, or both short_reads_1 and short_reads_2"
            }
            if (!long_reads && params.mode == 'reference') {
                error "Sample ${sample}: --mode reference requires long_reads (short-read-only is not supported in reference mode)"
            }
            if (!long_reads) {
                log.warn "Sample ${sample}: no long_reads provided — assembling short-read-only with Unicycler."
            }

            def gsize = row.genome_size ?: params.genome_size
            if (long_reads && !gsize) error "genome_size missing for sample ${sample} (required when long_reads is provided)"

            [sample, long_reads, r1, r2, gsize]
        }
}

// ─── main workflow ───────────────────────────────────────────────────────────

workflow {

    log.info bacflow_banner()
    log.info "                               v${workflow.manifest.version}"

    if (as_bool('help')) { help_message(); exit 0 }

    // ── verificação/atualização de versão das bases ──────────────────────────
    // Desenhado em 09/11/2026 (motivação: release do banco AMRFinderPlus
    // 2026-10-29.1 passou batido). Curto-circuito igual ao --help acima: sai
    // antes de montar qualquer canal, nunca entra no meio de uma run.
    // --check_db_updates é só relatório (nunca baixa nada) -- uso recomendado
    // em produção: primeira linha de todo .pbs, sempre, sem risco. --update_db
    // dispara atualização de verdade e NUNCA deve rodar automático dentro de
    // um job em lote -- passo manual deliberado, rodado no head node antes de
    // submeter a run real (ver scripts/check_db_updates.sh e
    // scripts/update_db.sh para o porquê de cada banco ser tratado diferente).
    if (as_bool('check_db_updates')) {
        def proc = ['bash', "${projectDir}/scripts/check_db_updates.sh", '--db_root', params.db_root].execute()
        proc.waitForProcessOutput(System.out, System.err)
        exit proc.exitValue()
    }
    if (as_bool('update_db')) {
        def proc = ['bash', "${projectDir}/scripts/update_db.sh", '--db_root', params.db_root].execute()
        proc.waitForProcessOutput(System.out, System.err)
        exit proc.exitValue()
    }

    def max_cpus = Runtime.runtime.availableProcessors()
    if ((params.t as int) > max_cpus) {
        log.warn "Requested --t ${params.t} exceeds available CPUs (${max_cpus}) on this machine — capping to ${max_cpus}."
    }

    // ── database readiness preflight ─────────────────────────────────────────
    // install_envs.sh downloads CheckM2/Bakta (and GTDB-Tk, once wired into
    // the pipeline) in the background via download_databases.sh — a run
    // started before a download finishes would otherwise fail deep inside
    // CHECKM2/BAKTA with a confusing error, so check up front instead.
    def db_status_dir = "${projectDir}/db_status"
    ['checkm2', 'bakta', 'gtdbtk', 'amrfinder'].each { db ->
        if (!file("${db_status_dir}/${db}.done").exists()) {
            error "${db} database not ready yet (${db_status_dir}/${db}.done missing). " +
                  "It may still be downloading in the background — check logs/db_downloads.log, " +
                  "or run install_envs.sh if you haven't yet."
        }
    }

    // resolve platform defaults
    def flye_mode    = resolved_flye_mode(params)
    def medaka_model = resolved_medaka_model(params)

    // ── build input channel ──────────────────────────────────────────────────
    def ch_input
    if (params.samplesheet) {
        ch_input = parse_samplesheet(params.samplesheet)
    } else if (params.long_reads) {
        if (!params.genome_size) error "--genome_size is required when --long_reads is provided"
        def r1 = params.short_reads_1 ? file(params.short_reads_1) : null
        def r2 = params.short_reads_2 ? file(params.short_reads_2) : null
        ch_input = Channel.of([
            params.sample_name,
            file(params.long_reads),
            r1, r2,
            params.genome_size
        ])
    } else if (params.short_reads_1 && params.short_reads_2) {
        if (params.mode == 'reference') error "--mode reference requires --long_reads (short-read-only is not supported in reference mode)"
        log.warn "No --long_reads provided — assembling short-read-only with Unicycler."
        ch_input = Channel.of([
            params.sample_name,
            null,
            file(params.short_reads_1),
            file(params.short_reads_2),
            params.genome_size
        ])
    } else {
        error "Provide --long_reads, --short_reads_1/--short_reads_2, or --samplesheet"
    }

    // ch_input: [sample, long_reads, r1, r2, genome_size]
    // assembler is chosen automatically per sample: long_reads present → Flye,
    // long_reads absent (short-only) → Unicycler.
    def branched = ch_input.branch { s, lr, r1, r2, gs ->
        flye_path:      lr != null
        unicycler_path: lr == null
    }

    def ch_lr    = branched.flye_path.map { s, lr, r1, r2, gs -> tuple(s, lr) }
    def ch_gsize = branched.flye_path.map { s, lr, r1, r2, gs -> tuple(s, gs) }
    def ch_sr    = ch_input.map { s, lr, r1, r2, gs -> tuple(s, r1, r2) }
                           .filter  { s, r1, r2 -> r1 != null }

    // ── long-read QC (flye_path only) ────────────────────────────────────────
    // chopper no lugar do NanoFilt (avaliação de 12/11/2026): sucessor oficial
    // do mesmo autor, NanoFilt não recebe mais atualizações -- mesma semântica
    // de filtro (-q/-l), ver modules/local/chopper.nf.
    CHOPPER(ch_lr)
    def ch_lr_filtered = CHOPPER.out.reads

    // raw-vs-trimmed long-read QC, captured before downsampling (downsample is a
    // sampling reduction, not a quality change — not part of this comparison)
    NANOSTAT_RAW(ch_lr)
    NANOSTAT_TRIMMED(ch_lr_filtered)
    NANOCOMP(ch_lr.join(ch_lr_filtered))

    // rasusa (cobertura-alvo) tem prioridade sobre --downsample (contagem fixa
    // de reads) quando os dois são passados -- avaliação de 12/11/2026: seqkit
    // head pega as N PRIMEIRAS reads (não é amostra aleatória em Nanopore) e
    // não garante nenhuma cobertura real. --downsample continua disponível
    // como modo legado/mais simples. Ver modules/local/rasusa.nf.
    if ((params.target_coverage as int) > 0) {
        RASUSA(ch_lr_filtered.join(ch_gsize))
        ch_lr_filtered = RASUSA.out.reads
    } else if ((params.downsample as int) > 0) {
        SEQKIT_DOWNSAMPLE(ch_lr_filtered)
        ch_lr_filtered = SEQKIT_DOWNSAMPLE.out.reads
    }

    // ── short-read QC (any sample with short reads: hybrid polishing or short-only assembly) ──
    FASTQC_RAW(ch_sr)
    FASTP(ch_sr)
    def ch_sr_clean = FASTP.out.reads
    FASTQC_TRIMMED(ch_sr_clean)

    // ── reference channel for QUAST ──────────────────────────────────────────
    // .first() turns this into a value channel: QUAST_PREPOLISH/QUAST_POSTPOLISH/
    // QUAST are called once per sample, and without .first() a plain
    // Channel.fromPath (a queue channel with exactly one item) only pairs with
    // the FIRST sample's assembly to arrive -- every other sample's QUAST call
    // silently never fires (channel exhausted), which is the root cause of Bug
    // S1 (samplesheet mista + --reference): the starved sample vanishes from
    // ch_quast_pre_denovo/ch_quast_post_denovo and corrupts the downstream
    // join's tuple shape. Same risk existed in reference mode (ch_reference is
    // shared across both branches) even though it was not the scenario that
    // first exposed the bug.
    def ch_reference
    if (params.reference) {
        ch_reference = Channel.fromPath(params.reference).first()
    } else {
        ch_reference = Channel.value([])
    }

    // ── MultiQC — files fed into the final aggregator (FastQC, NanoStat, QUAST,
    // CheckM2; BUSCO and NanoComp are deliberately excluded, see multiqc.nf) ────
    def outdir_abs = file(params.outdir).toAbsolutePath().toString()
    def ch_multiqc_files = Channel.empty()
        .mix(FASTQC_RAW.out.reports)
        .mix(FASTQC_TRIMMED.out.reports)
        .mix(NANOSTAT_RAW.out.report)
        .mix(NANOSTAT_TRIMMED.out.report)

    // dashboard summary JSONs, accumulated across denovo/reference branches the
    // same way ch_multiqc_files is above — DASHBOARD is called once at the end
    def ch_summary_json = Channel.empty()

    // Bakta annotation output, accumulated the same way as ch_summary_json —
    // not consumed by anything yet (SAMPLE_SUMMARY/dashboard integration is a
    // separate follow-up item), just made available run-wide for that later.
    def ch_bakta_out = Channel.empty()

    // GTDB-Tk taxonomy output — same pattern as ch_bakta_out, not consumed
    // yet (feeds the AMRFinderPlus organism match and the dashboard later).
    def ch_gtdbtk_out = Channel.empty()

    // AMRFinderPlus reports — pre-polish (nucleotide-only baseline) and
    // post-polish (full mode, organism-aware). Not consumed by anything yet
    // (SAMPLE_SUMMARY/dashboard integration is item 7) — made available
    // run-wide for that, same pattern as ch_bakta_out/ch_gtdbtk_out.
    def ch_amrfinder_pre_out = Channel.empty()
    def ch_amrfinder_post_out = Channel.empty()

    // VFDB virulence factors via abricate — broader taxonomic coverage for
    // virulence specifically than AMRFinderPlus's curated organism list (see
    // modules/local/abricate.nf). Same scope as ch_bakta_out/ch_gtdbtk_out.
    def ch_abricate_out = Channel.empty()

    // ─────────────────────────────────────────────────────────────────────────
    // DENOVO MODE
    // ─────────────────────────────────────────────────────────────────────────
    if (params.mode == 'denovo') {

        // ── Flye path (every sample with long reads, hybrid or long-only) ───────
        def ch_flye_input = ch_lr_filtered.join(ch_gsize)
        FLYE(ch_flye_input, flye_mode)
        def ch_draft_flye = FLYE.out.assembly

        if (as_bool('use_racon')) {
            RACON(ch_lr_filtered.join(ch_draft_flye))
            ch_draft_flye = RACON.out.assembly
        }

        // Medaka (skip for PacBio)
        if (params.platform != 'pacbio') {
            MEDAKA(ch_lr_filtered.join(ch_draft_flye), medaka_model)
            ch_draft_flye = MEDAKA.out.assembly
        }

        // QC de montagem pré-polish — logo após Racon/Medaka, antes do polimento
        // com short reads (compara com QUAST_POSTPOLISH mais abaixo)
        QUAST_PREPOLISH(ch_draft_flye, ch_reference)

        // BUSCO só entra quando não há --reference: sem referência, a contiguidade
        // do QUAST não muda com o polish (ele corrige erro de base, não estrutura),
        // então a completude gênica do BUSCO é o sinal real de melhora
        if (!params.reference) {
            BUSCO_PREPOLISH(ch_draft_flye)
        }

        // CheckM2 roda sempre, com ou sem --reference: mede completude E
        // contaminação — a contaminação é uma dimensão que nem QUAST nem BUSCO
        // cobrem, então vale a pena mesmo quando a montagem já está bem avaliada
        // pelos outros dois
        // Filtro antes do CheckM2 em lote (--checkm2_batch, default desde
        // 30/11/2026): uma única montagem vazia (0 contigs -- genoma sem
        // cobertura suficiente) faz o CheckM2 explodir pro LOTE INTEIRO, não
        // só pra amostra ruim (bug do próprio CheckM2 1.1.0 ao tentar logar
        // "skipping bin de 0 bytes": NameError: name 'f' is not defined --
        // ver incidente do Áurea Inova 2, 03/12/2026, lote-canário).
        // QUAST/BUSCO continuam recebendo ch_draft_flye sem filtro, de
        // propósito: já falham sozinhos (por amostra, errorStrategy
        // 'ignore') sem envenenar o lote, e é esse FAILED que alimenta a
        // seção "Assemblies not completed" do dashboard -- filtrar aqui
        // também apagaria esse sinal.
        def ch_draft_flye_nonempty = ch_draft_flye.filter { s, fasta -> fasta.size() > 0 }
        RUN_CHECKM2_PREPOLISH(ch_draft_flye_nonempty)
        def ch_checkm2_prepolish_flye = RUN_CHECKM2_PREPOLISH.out.report
        ch_multiqc_files = ch_multiqc_files.mix(QUAST_PREPOLISH.out.report, ch_checkm2_prepolish_flye)

        // short-read polishing — only for flye_path samples that actually have
        // short reads. join(remainder:true) + branch + mix so that samples
        // without short reads pass through untouched instead of being silently
        // dropped by a plain inner join() (previous behavior; see README history).
        // remainder:true also emits entries from ch_sr_clean with no match in
        // ch_draft_flye (asm=null) — e.g. unicycler_path (short-only) samples,
        // which have no Flye assembly at all — so those need filtering out here
        // instead of leaking into POLYPOLISH/NEXTPOLISH with a null path.
        // r1/r2 are wrapped as a single nested value before the join so the
        // join's own tuple arity stays fixed at (sample, asm, sr) even when
        // ch_sr_clean never emits a single item for the whole run (pure
        // long-read-only runs) — join(remainder:true) can't infer the right-hand
        // tuple shape from zero observed items, so without the wrapper it pads
        // with the wrong number of nulls and breaks the downstream destructuring.
        def ch_sr_wrapped = ch_sr_clean.map { s, r1, r2 -> tuple(s, [r1, r2]) }
        def ch_flye_joined = ch_draft_flye.join(ch_sr_wrapped, remainder: true)
            .filter { s, asm, sr -> asm != null }
            .map { s, asm, sr ->
                def (r1, r2) = (sr instanceof List) ? sr : [null, null]
                tuple(s, asm, r1, r2)
            }
        def polish_branch = ch_flye_joined.branch { s, asm, r1, r2 ->
            to_polish:   r1 != null && params.polisher != 'none'
            passthrough: !(r1 != null && params.polisher != 'none')
        }

        def ch_draft_flye_final
        if (params.polisher == 'polypolish') {
            POLYPOLISH(polish_branch.to_polish.map { s, asm, r1, r2 -> tuple(s, asm, r1, r2) })
            ch_draft_flye_final = POLYPOLISH.out.assembly
                .mix(polish_branch.passthrough.map { s, asm, r1, r2 -> tuple(s, asm) })
        } else if (params.polisher == 'nextpolish') {
            NEXTPOLISH(polish_branch.to_polish.map { s, asm, r1, r2 -> tuple(s, asm, r1, r2) }, params.nextpolish_rounds)
            ch_draft_flye_final = NEXTPOLISH.out.assembly
                .mix(polish_branch.passthrough.map { s, asm, r1, r2 -> tuple(s, asm) })
        } else {
            ch_draft_flye_final = ch_draft_flye
        }

        // QC de montagem pós-polish — mesmo caminho do QUAST_PREPOLISH acima,
        // após Polypolish/NextPolish (ou inalterado, se a amostra não tinha
        // short reads ou --polisher none — nesse caso pré e pós ficam idênticos,
        // o que é a informação correta: nenhum polimento foi aplicado)
        QUAST_POSTPOLISH(ch_draft_flye_final, ch_reference)

        if (!params.reference) {
            BUSCO_POSTPOLISH(ch_draft_flye_final)
        }

        def ch_draft_flye_final_nonempty = ch_draft_flye_final.filter { s, fasta -> fasta.size() > 0 }
        RUN_CHECKM2_POSTPOLISH(ch_draft_flye_final_nonempty)
        def ch_checkm2_postpolish_flye = RUN_CHECKM2_POSTPOLISH.out.report
        ch_multiqc_files = ch_multiqc_files.mix(QUAST_POSTPOLISH.out.report, ch_checkm2_postpolish_flye)

        // Reorientação de contigs circulares (dnaapler) -- depois do QC
        // pós-polish de propósito: reorientação não muda conteúdo da
        // sequência, só o ponto de início/fita, então QUAST/CheckM2 acima
        // são indiferentes à ordem. join() com FLYE.out.info (mesmo universo
        // de amostras de ch_draft_flye_final -- ambos vêm da mesma chamada
        // FLYE) pra saber quais contigs são de fato circulares. Usa a versão
        // já filtrada (sem montagem vazia) pelo mesmo motivo do CheckM2
        // acima -- GTDB-Tk roda em lote mais abaixo (ch_draft_annot) e tem o
        // MESMO bug de envenenar o lote inteiro com 1 montagem vazia.
        DNAAPLER_FLYE(ch_draft_flye_final_nonempty.join(FLYE.out.info))
        def ch_draft_flye_reoriented = DNAAPLER_FLYE.out.assembly

        // ── Unicycler path (short-read-only samples) ────────────────────────────
        def ch_uni_input = branched.unicycler_path
            .map { s, lr, r1, r2, gs -> tuple(s) }
            .join(ch_sr_clean)
        UNICYCLER(ch_uni_input)
        def ch_draft_uni = UNICYCLER.out.assembly
        // never polished further — Unicycler already incorporates the short reads,
        // então não há estado "pré-polish" real pra comparar — QUAST único, como antes
        QUAST(ch_draft_uni, ch_reference)

        // idem BUSCO: chamada única (sem antes/depois), só quando não há --reference
        if (!params.reference) {
            BUSCO(ch_draft_uni)
        }

        // Filtro antes do CheckM2/GTDB-Tk em lote: uma montagem vazia (0
        // contigs -- cobertura insuficiente, ex. 115005_S73 no Áurea Inova
        // 2, ~0.3x) faz o CheckM2 (bug próprio do CheckM2 1.1.0, NameError
        // ao logar "skipping bin de 0 bytes") e o GTDB-Tk (Prodigal falha no
        // genoma vazio + falha secundária de limpeza de tmpdir em NFS)
        // explodirem pro LOTE INTEIRO (--checkm2_batch/--gtdbtk_batch,
        // default desde 30/11/2026), não só pra amostra ruim -- descoberto
        // no lote-canário do Áurea Inova 2, 03/12/2026. QUAST/BUSCO acima
        // continuam recebendo ch_draft_uni sem filtro, de propósito: já
        // falham sozinhos (por amostra, errorStrategy 'ignore', sem
        // envenenar o lote) e é esse FAILED (de QUAST) que alimenta a seção
        // "Assemblies not completed" do dashboard -- filtrar aqui também
        // apagaria esse sinal e a amostra desapareceria sem nenhum aviso.
        def ch_draft_uni_nonempty = ch_draft_uni.filter { s, fasta -> fasta.size() > 0 }

        // CheckM2 roda sempre, chamada única (sem antes/depois), como o QUAST único
        RUN_CHECKM2(ch_draft_uni_nonempty)
        def ch_checkm2_uni = RUN_CHECKM2.out.report
        ch_multiqc_files = ch_multiqc_files.mix(QUAST.out.report, ch_checkm2_uni)

        // Mesma reorientação de contigs circulares da rota Flye acima, mas
        // lendo a circularidade direto do header do próprio FASTA do
        // Unicycler ('circular=true') -- ver modules/local/dnaapler.nf. Usa
        // a versão filtrada: alimenta ch_draft_annot mais abaixo, de onde
        // vem o lote do GTDB-Tk -- mesmo motivo do filtro do CheckM2 acima.
        DNAAPLER_UNICYCLER(ch_draft_uni_nonempty)
        def ch_draft_uni_reoriented = DNAAPLER_UNICYCLER.out.assembly

        // ── annotation (final assembly, both paths) ──────────────────────────
        // Bakta runs once on the final assembly regardless of path — same
        // "merge both paths via mix()" reasoning as SAMPLE_SUMMARY below,
        // since flye_path and unicycler_path are not mutually exclusive within
        // denovo mode. Usa a versão já reorientada (dnaapler) das duas rotas
        // -- importante rodar isso ANTES da anotação, já que reorientar
        // depois invalidaria as coordenadas dos genes já anotados.
        def ch_draft_annot = ch_draft_flye_reoriented.mix(ch_draft_uni_reoriented)

        BAKTA(ch_draft_annot)
        ch_bakta_out = ch_bakta_out.mix(BAKTA.out.report)

        RUN_GTDBTK(ch_draft_annot)
        ch_gtdbtk_out = ch_gtdbtk_out.mix(RUN_GTDBTK.out.report)

        ABRICATE(ch_draft_annot)
        ch_abricate_out = ch_abricate_out.mix(ABRICATE.out.report)

        // ── AMR (final assembly) ──────────────────────────────────────────────
        // Pre-polish nucleotide-only baseline — Flye path only, mirrors
        // QUAST_PREPOLISH (Unicycler has no equivalent "pre" state).
        AMRFINDER_PREPOLISH(ch_draft_flye)
        ch_amrfinder_pre_out = ch_amrfinder_pre_out.mix(AMRFINDER_PREPOLISH.out.report)

        // Full mode (protein+GFF from Bakta, organism from GTDB-Tk) — both
        // paths merged, same scope as BAKTA/GTDBTK above (no pre/post split
        // needed here, only the nucleotide-only baseline above needs one).
        MATCH_ORGANISM(ch_gtdbtk_out)
        def ch_organism = MATCH_ORGANISM.out.organism.map { s, f -> tuple(s, f.text.trim()) }
        // remainder:true -- GTDB-Tk/MATCH_ORGANISM carry errorStrategy 'ignore'
        // (see above), so a sample can have Bakta annotation with no organism
        // match purely because GTDB-Tk failed on it, not because AMRFinderPlus's
        // db genuinely has no match. Still run AMRFinderPlus against the
        // generic database for it (org_arg in amrfinder.nf already handles ''
        // the same way as "no match found") instead of silently dropping AMR
        // for that sample entirely. Only bakta is required here -- without an
        // assembly annotation there is nothing for AMRFinderPlus to run on.
        def ch_bakta_organism = ch_bakta_out.join(ch_organism, remainder: true)
            .filter { s, bakta, organism -> bakta != null }
            .map { s, bakta, organism -> tuple(s, bakta, organism ?: '') }
        AMRFINDER_POSTPOLISH(ch_bakta_organism)
        ch_amrfinder_post_out = ch_amrfinder_post_out.mix(AMRFINDER_POSTPOLISH.out.report)

        // ── dashboard summary (per sample) ───────────────────────────────────
        // flye_path and unicycler_path are not mutually exclusive within denovo
        // mode (a samplesheet can mix both), so — same reasoning as the QUAST/
        // BUSCO/CHECKM2 calls above — SAMPLE_SUMMARY is called ONCE on a channel
        // that merges both paths via mix(), rather than once per path.
        def ch_summary_meta_flye = branched.flye_path.map { s, lr, r1, r2, gs ->
            tuple(s, r1 != null ? 'hybrid' : 'long_only', 'flye')
        }
        def ch_summary_meta_uni = branched.unicycler_path.map { s, lr, r1, r2, gs ->
            tuple(s, 'short_only', 'unicycler')
        }
        def ch_summary_meta = ch_summary_meta_flye.mix(ch_summary_meta_uni)

        // Unicycler has no separate polish step: QUAST/BUSCO/CHECKM2 there are
        // single calls, fed as both pre and post so the dashboard can render
        // "no comparison" for those samples instead of a fake delta.
        def ch_quast_pre_denovo   = QUAST_PREPOLISH.out.report.mix(QUAST.out.report)
        def ch_quast_post_denovo  = QUAST_POSTPOLISH.out.report.mix(QUAST.out.report)
        def ch_checkm2_pre_denovo  = ch_checkm2_prepolish_flye.mix(ch_checkm2_uni)
        def ch_checkm2_post_denovo = ch_checkm2_postpolish_flye.mix(ch_checkm2_uni)

        // BUSCO only exists at all when !params.reference (global toggle, not
        // per-sample) — when it doesn't run, feed [] so SAMPLE_SUMMARY's busco
        // input stages no files and the script omits --busco-pre/--busco-post
        def ch_busco_pre_denovo  = Channel.empty()
        def ch_busco_post_denovo = Channel.empty()
        if (!params.reference) {
            ch_busco_pre_denovo  = BUSCO_PREPOLISH.out.report.mix(BUSCO.out.report)
            ch_busco_post_denovo = BUSCO_POSTPOLISH.out.report.mix(BUSCO.out.report)
        }

        // Only ch_summary_meta/quast are treated as always-present here: quast
        // is the one thing SAMPLE_SUMMARY cannot degrade without (it's the
        // foundation every verdict is built from), and ch_summary_meta comes
        // straight from branched.*_path, not from a process, so it can't be
        // "ignored". Every process-derived channel below -- CheckM2, BUSCO,
        // GTDB-Tk, Bakta, organism match, AMRFinderPlus (pre and post),
        // abricate/VFDB -- carries errorStrategy 'ignore', so any one of them
        // can legitimately be missing for a given sample; remainder:true +
        // ?: [] on all of them stops a single such failure from silently
        // corrupting this join's tuple shape and crashing the whole session
        // (MissingMethodException on this closure -- the "Bug S1" class of
        // failure from the bacflow Notion doc, first seen on CheckM2 via
        // Projeto Ivano and generalized here to every optional field).
        def ch_summary_input_denovo = ch_summary_meta
            .join(ch_quast_pre_denovo)
            .join(ch_quast_post_denovo)
            .join(ch_checkm2_pre_denovo,  remainder: true)
            .join(ch_checkm2_post_denovo, remainder: true)
            .join(ch_busco_pre_denovo,  remainder: true)
            .join(ch_busco_post_denovo, remainder: true)
            .join(ch_gtdbtk_out,         remainder: true)
            .join(ch_bakta_out,          remainder: true)
            .join(ch_organism,           remainder: true)
            .join(ch_amrfinder_pre_out,  remainder: true)
            .join(ch_amrfinder_post_out, remainder: true)
            .join(ch_abricate_out,       remainder: true)
            .map { s, input_type, assembler, qpre, qpost, cpre, cpost, bpre, bpost, gtdbtk, bakta, organism, amrpre, amrpost, vfdb ->
                tuple(s, input_type, assembler, qpre, qpost, bpre ?: [], bpost ?: [], cpre ?: [], cpost ?: [],
                      gtdbtk ?: [], bakta ?: [], organism ?: '', amrpre ?: [], amrpost ?: [], vfdb ?: [])
            }

        SAMPLE_SUMMARY(ch_summary_input_denovo)
        ch_summary_json = ch_summary_json.mix(SAMPLE_SUMMARY.out.json)

    // ─────────────────────────────────────────────────────────────────────────
    // REFERENCE MODE
    // ─────────────────────────────────────────────────────────────────────────
    } else if (params.mode == 'reference') {

        if (!params.reference) error "--reference is required in reference mode"

        def ch_ref_file = Channel.fromPath(params.reference)

        // combine per-sample lr with the reference draft — cross join (not
        // keyed), since the reference file has no sample name and is the
        // same for every sample in the run, whether from --reference or a
        // --samplesheet (a by:0 keyed combine against params.sample_name
        // only ever matched the single-sample CLI case by coincidence — with
        // a samplesheet no row's sample name ever equals params.sample_name,
        // so MEDAKA silently never ran for any sample)
        def ch_medaka_input = ch_lr_filtered.combine(ch_ref_file)

        MEDAKA(ch_medaka_input, medaka_model)
        def ch_draft = MEDAKA.out.assembly
        // captured before ch_draft gets reassigned by the polish step below —
        // AMRFINDER_PREPOLISH needs this exact pre-polish state later.
        def ch_draft_prepolish = ch_draft

        // QC de montagem pré-polish — logo após o Medaka, antes do polimento
        // com short reads (compara com QUAST_POSTPOLISH mais abaixo)
        QUAST_PREPOLISH(ch_draft, ch_reference)

        // CheckM2 roda sempre (não é condicionado a --reference como o BUSCO —
        // modo reference sempre tem --reference, mas CheckM2 mede contaminação,
        // uma dimensão que o QUAST baseado em referência não cobre)
        RUN_CHECKM2_PREPOLISH(ch_draft)
        def ch_checkm2_pre_ref = RUN_CHECKM2_PREPOLISH.out.report
        ch_multiqc_files = ch_multiqc_files.mix(QUAST_PREPOLISH.out.report, ch_checkm2_pre_ref)

        // short-read polishing — same join(remainder:true)+wrap+branch fix as
        // v0.9.1 in denovo mode: a plain inner join here silently dropped any
        // sample with no short reads (and ALL samples when ch_sr_clean was
        // entirely empty for the whole run) from POLYPOLISH onward instead of
        // just passing them through unpolished. Variable names kept distinct
        // from the denovo block's (ch_sr_wrapped/ch_flye_joined/polish_branch)
        // even though the two are mutually exclusive branches, since this
        // Nextflow version has shown sensitivity to repeated `def` in the same
        // workflow scope (see the 17/07 "Channel already defined" fix).
        def ch_ref_sr_wrapped = ch_sr_clean.map { s, r1, r2 -> tuple(s, [r1, r2]) }
        def ch_ref_joined = ch_draft.join(ch_ref_sr_wrapped, remainder: true)
            .filter { s, asm, sr -> asm != null }
            .map { s, asm, sr ->
                def (r1, r2) = (sr instanceof List) ? sr : [null, null]
                tuple(s, asm, r1, r2)
            }
        def polish_branch_ref = ch_ref_joined.branch { s, asm, r1, r2 ->
            to_polish:   r1 != null && params.polisher != 'none'
            passthrough: !(r1 != null && params.polisher != 'none')
        }

        if (params.polisher == 'polypolish') {
            POLYPOLISH(polish_branch_ref.to_polish.map { s, asm, r1, r2 -> tuple(s, asm, r1, r2) })
            ch_draft = POLYPOLISH.out.assembly
                .mix(polish_branch_ref.passthrough.map { s, asm, r1, r2 -> tuple(s, asm) })
        } else if (params.polisher == 'nextpolish') {
            NEXTPOLISH(polish_branch_ref.to_polish.map { s, asm, r1, r2 -> tuple(s, asm, r1, r2) }, params.nextpolish_rounds)
            ch_draft = NEXTPOLISH.out.assembly
                .mix(polish_branch_ref.passthrough.map { s, asm, r1, r2 -> tuple(s, asm) })
        }

        // QC de montagem pós-polish — idêntico ao pré-polish se nenhum polimento
        // foi aplicado (--polisher none ou sem short reads), o que é a informação
        // correta nesse caso
        QUAST_POSTPOLISH(ch_draft, ch_reference)

        RUN_CHECKM2_POSTPOLISH(ch_draft)
        def ch_checkm2_post_ref = RUN_CHECKM2_POSTPOLISH.out.report
        ch_multiqc_files = ch_multiqc_files.mix(QUAST_POSTPOLISH.out.report, ch_checkm2_post_ref)

        // ── annotation (final assembly) ───────────────────────────────────────
        BAKTA(ch_draft)
        ch_bakta_out = ch_bakta_out.mix(BAKTA.out.report)

        RUN_GTDBTK(ch_draft)
        ch_gtdbtk_out = ch_gtdbtk_out.mix(RUN_GTDBTK.out.report)

        ABRICATE(ch_draft)
        ch_abricate_out = ch_abricate_out.mix(ABRICATE.out.report)

        // ── AMR (final assembly) ──────────────────────────────────────────────
        AMRFINDER_PREPOLISH(ch_draft_prepolish)
        ch_amrfinder_pre_out = ch_amrfinder_pre_out.mix(AMRFINDER_PREPOLISH.out.report)

        MATCH_ORGANISM(ch_gtdbtk_out)
        def ch_organism_ref = MATCH_ORGANISM.out.organism.map { s, f -> tuple(s, f.text.trim()) }
        // remainder:true -- same reasoning as the denovo branch above: GTDB-Tk
        // can fail (errorStrategy 'ignore') without Bakta failing, and
        // AMRFinderPlus should still run against the generic database rather
        // than being silently skipped for that sample.
        def ch_bakta_organism_ref = ch_bakta_out.join(ch_organism_ref, remainder: true)
            .filter { s, bakta, organism -> bakta != null }
            .map { s, bakta, organism -> tuple(s, bakta, organism ?: '') }
        AMRFINDER_POSTPOLISH(ch_bakta_organism_ref)
        ch_amrfinder_post_out = ch_amrfinder_post_out.mix(AMRFINDER_POSTPOLISH.out.report)

        // ── dashboard summary (per sample) ───────────────────────────────────
        // reference mode requires long_reads for every sample (validated in
        // parse_samplesheet / the single-sample branches above), so there is no
        // unicycler_path here and no busco (has_reference is always true).
        def ch_summary_meta_ref = ch_input.map { s, lr, r1, r2, gs ->
            tuple(s, r1 != null ? 'hybrid' : 'long_only', 'reference')
        }
        // Same remainder:true + ?: [] treatment as the denovo branch above --
        // only ch_summary_meta_ref/quast stay required; every other join here
        // feeds from a process with errorStrategy 'ignore' and can legitimately
        // be missing for a sample (this is also where the CheckM2/SAMPLE_SUMMARY
        // incident from Projeto Ivano happened, job 46123 -- see bacflow Notion
        // doc -- reference mode had the plain checkm2 joins denovo already got
        // fixed first, generalized here to every optional field + mode).
        def ch_summary_input_ref = ch_summary_meta_ref
            .join(QUAST_PREPOLISH.out.report)
            .join(QUAST_POSTPOLISH.out.report)
            .join(ch_checkm2_pre_ref,  remainder: true)
            .join(ch_checkm2_post_ref, remainder: true)
            .join(ch_gtdbtk_out,         remainder: true)
            .join(ch_bakta_out,          remainder: true)
            .join(ch_organism_ref,       remainder: true)
            .join(ch_amrfinder_pre_out,  remainder: true)
            .join(ch_amrfinder_post_out, remainder: true)
            .join(ch_abricate_out,       remainder: true)
            .map { s, input_type, assembler, qpre, qpost, cpre, cpost, gtdbtk, bakta, organism, amrpre, amrpost, vfdb ->
                tuple(s, input_type, assembler, qpre, qpost, [], [], cpre ?: [], cpost ?: [],
                      gtdbtk ?: [], bakta ?: [], organism ?: '', amrpre ?: [], amrpost ?: [], vfdb ?: [])
            }

        SAMPLE_SUMMARY(ch_summary_input_ref)
        ch_summary_json = ch_summary_json.mix(SAMPLE_SUMMARY.out.json)

    } else {
        error "Unknown --mode '${params.mode}'. Use 'denovo' or 'reference'."
    }

    // Bakta/GTDB-Tk/AMRFinderPlus/abricate mixed in here too — MultiQC doesn't
    // parse these itself (it scans outdir_abs directly, see multiqc.nf), but
    // ch_multiqc_files.collect() is what MULTIQC waits on before starting, and
    // without these five it could fire before annotation/taxonomy/AMR finish
    // publishing, making the report's file counts inconsistent run to run.
    ch_multiqc_files = ch_multiqc_files
        .mix(ch_bakta_out, ch_gtdbtk_out, ch_amrfinder_pre_out, ch_amrfinder_post_out, ch_abricate_out)

    MULTIQC(ch_multiqc_files.collect(), outdir_abs)
    // DASHBOARD takes MULTIQC.out.plots (multiqc --export: one flat PNG per
    // plot) so it can embed the real MultiQC charts as <img> tags, genuinely
    // copied into dashboard.html -- not a link to multiqc_report.html, and not
    // the whole interactive report in an iframe either (some charts didn't
    // render that way for João, even after fixing the blob-URL blank-screen
    // bug). This also makes DASHBOARD wait for MULTIQC to finish, intended here.
    DASHBOARD(ch_summary_json.collect(), workflow.commitId ?: 'n/d', workflow.nextflow.version.toString(), outdir_abs, MULTIQC.out.plots)
}

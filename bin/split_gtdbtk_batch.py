#!/usr/bin/env python3
# By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
# At Fiocruz-PE
#
# Separa o summary.tsv combinado produzido por GTDBTK_BATCH (--gtdbtk_batch) de
# volta em um arquivo por amostra, no mesmo formato que o processo GTDBTK
# por-amostra já produzia (<sample>.bac120.summary.tsv) -- assim
# MATCH_ORGANISM/SAMPLE_SUMMARY não precisam saber se o lote rodou em modo
# batch ou não (modules/local/gtdbtk.nf).
import argparse
import csv
import os


def read_rows(path):
    if not path or not os.path.isfile(path):
        return None, {}
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        rows = {row[0]: row for row in reader if row}
    return header, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch-dir", required=True)
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    # bac120 cobre o caso real do bacflow (genomas bacterianos); ar53 é lido
    # também por segurança, caso classify_wf alguma vez classifique um genoma
    # como arqueal -- um genoma só aparece num dos dois summary.tsv, nunca nos
    # dois (comportamento do próprio GTDB-Tk).
    bac_header, bac_rows = read_rows(os.path.join(args.batch_dir, "batch.bac120.summary.tsv"))
    ar_header, ar_rows = read_rows(os.path.join(args.batch_dir, "batch.ar53.summary.tsv"))
    header = bac_header or ar_header or ["user_genome"]

    for sample in args.samples:
        sample_dir = os.path.join(args.out, f"{sample}_gtdbtk")
        os.makedirs(sample_dir, exist_ok=True)
        out_path = os.path.join(sample_dir, f"{sample}.bac120.summary.tsv")
        row = bac_rows.get(sample) or ar_rows.get(sample)
        with open(out_path, "w", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(header)
            # Amostra sem linha no summary (ex: genoma não classificável) --
            # fica só o header, mesmo contrato de "sem match" que
            # gtdb_to_amrfinder_organism.py já trata hoje.
            if row:
                writer.writerow(row)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
# At Fiocruz-PE
#
# Separa o quality_report.tsv combinado produzido por CHECKM2_BATCH
# (--checkm2_batch) de volta em um arquivo por amostra, no mesmo formato que
# os processos CHECKM2/CHECKM2_PREPOLISH/CHECKM2_POSTPOLISH por-amostra já
# produziam -- assim bin/summarize_sample.py (parse_checkm2()) não precisa
# saber se o lote rodou em modo batch ou não. Mesmo padrão de
# bin/split_gtdbtk_batch.py (modules/local/gtdbtk.nf), adaptado: CheckM2 usa
# "Name" (coluna 1) como chave em vez de "user_genome" do GTDB-Tk, e só tem
# um summary por lote (sem distinção bac120/ar53).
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

    header, rows = read_rows(os.path.join(args.batch_dir, "quality_report.tsv"))
    header = header or ["Name", "Completeness", "Contamination"]

    for sample in args.samples:
        sample_dir = os.path.join(args.out, f"{sample}_checkm2")
        os.makedirs(sample_dir, exist_ok=True)
        out_path = os.path.join(sample_dir, "quality_report.tsv")
        row = rows.get(sample)
        with open(out_path, "w", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(header)
            # Amostra sem linha no quality_report.tsv (ex: genoma rejeitado
            # pelo CheckM2) -- fica só o header, mesmo contrato de
            # checkm2_missing que bin/summarize_sample.py /
            # bin/generate_dashboard.py já tratam hoje (ver build_alert_notes
            # em bin/generate_dashboard.py).
            if row:
                writer.writerow(row)


if __name__ == "__main__":
    main()

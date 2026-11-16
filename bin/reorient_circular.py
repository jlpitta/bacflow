#!/usr/bin/env python3
# By João Pitta (jlpitta82@gmail.com) and Beatriz Toscano (beatriz.melo@fiocruz.br)
# At Fiocruz-PE
"""Reorient circular contigs with dnaapler, skipping fragmented/linear ones.

dnaapler (https://github.com/gbouras13/dnaapler) only knows a contig is
circular when fed a GFA; at this point in bacflow only FASTA is available
(the polishers don't preserve GFA). This wrapper builds dnaapler's --ignore
list (non-circular contigs) from whatever circularity info the upstream
assembler already exposes on its own -- Flye's assembly_info.txt 'circ.'
column, or Unicycler's own 'circular=true' FASTA header tag -- so dnaapler
never rotates a fragment that isn't actually a closed loop.
"""
import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def fasta_ids(fasta_path):
    ids = []
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return ids


def circular_ids_from_flye_info(flye_info_path):
    """Flye assembly_info.txt: seq_name, length, cov., circ. (Y/N), ..."""
    circular = set()
    with open(flye_info_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.lstrip("#").startswith("seq_name"):
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                continue
            seq_name, circ_flag = fields[0], fields[3]
            if circ_flag.strip().upper() == "Y":
                circular.add(seq_name)
    return circular


def circular_ids_from_unicycler_headers(fasta_path):
    """Unicycler tags completed circular replicons directly in the FASTA
    header (assembly_graph_segment.py: '... circular=true')."""
    circular = set()
    with open(fasta_path) as fh:
        for line in fh:
            if line.startswith(">") and "circular=true" in line:
                circular.add(line[1:].split()[0])
    return circular


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--mode", required=True, choices=["flye", "unicycler"])
    parser.add_argument(
        "--flye-info", dest="flye_info", help="Flye assembly_info.txt (required for --mode flye)"
    )
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--threads", default="1")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    if args.mode == "flye" and not args.flye_info:
        parser.error("--flye-info é obrigatório com --mode flye")

    all_ids = set(fasta_ids(args.assembly))

    if args.mode == "flye":
        circular = circular_ids_from_flye_info(args.flye_info)
    else:
        circular = circular_ids_from_unicycler_headers(args.assembly)

    # Só confia num ID circular se ele também existir de fato no FASTA final
    # -- se algum passo no meio do caminho tivesse renomeado contigs (não é
    # o comportamento esperado de medaka_consensus/polypolish/nextpolish,
    # mas não custa checar), o default seguro é NÃO reorientar esse contig,
    # nunca assumir que ele ainda é circular.
    circular &= all_ids
    non_circular = all_ids - circular

    if not circular:
        print(
            f"[{args.prefix}] nenhum contig circular identificado -- copiando sem reorientar.",
            file=sys.stderr,
        )
        shutil.copy(args.assembly, args.out)
        return

    print(
        f"[{args.prefix}] circular: {sorted(circular)} | ignorados (não circular): {sorted(non_circular)}",
        file=sys.stderr,
    )

    with tempfile.TemporaryDirectory() as tmpdir:
        cmd = [
            "dnaapler", "all",
            "--input", args.assembly,
            "--output", tmpdir,
            "--prefix", args.prefix,
            "--threads", str(args.threads),
            "--force",
        ]
        if non_circular:
            cmd += ["--ignore", ",".join(sorted(non_circular))]

        subprocess.run(cmd, check=True)

        reoriented = Path(tmpdir) / f"{args.prefix}_reoriented.fasta"
        shutil.copy(reoriented, args.out)


if __name__ == "__main__":
    main()

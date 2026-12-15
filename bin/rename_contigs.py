#!/usr/bin/env python3
"""
Checks a finished assembly and renames its contigs to contig_1, contig_2, ...
for an --input_type assembly run (annotate only, no reads).

Why rename: assemblers name contigs however they like ("NODE_1_length_5234_cov_
31.2", "tig00000001 len=5234", an accession with a description). Prokka stops at
37 characters per contig name, and the results page matches the annotation, the
map and the tables to a contig by one short name, as it does for Flye's
contig_N. The original name is kept in contigs.tsv, so nothing is lost.

What it does:
  - reads FASTA or FASTA.gz (told apart by content, not the file name), any line
    width, blank lines allowed
  - upper-cases the bases (soft-masked lower case means nothing to Prokka, CheckM
    or skani) and re-wraps at 80
  - numbers the contigs longest first (ties keep file order), like Flye
  - writes contigs.tsv: contig, original_name, length, gc

It stops with a plain message, rather than passing a bad file on, when the file
is empty, isn't FASTA, holds protein or alignment gaps (anything outside the
IUPAC DNA letters), or is more than --max-bases (default 50 Mb, the same cap as
--genome_size: no bacterial genome is bigger). Records with no sequence are
dropped with a warning. gc is the share of G+C among A/C/G/T, in percent, 2
decimals (N and other ambiguity codes are left out of both counts).

Pure standard library. Usage:

  rename_contigs.py --sample S --in assembly.fasta[.gz] --out assembly.fasta \\
      --table contigs.tsv [--max-bases 50000000]
"""
import argparse
import gzip
import sys

# IUPAC nucleotide codes. U, '-', '.' and '*' are left out on purpose: RNA,
# alignments and protein all mean the wrong file was given
ALLOWED = set('ACGTRYKMSWBDHVN')
WRAP = 80


def fail(sample, message):
    sys.exit(f"Sample '{sample}': {message}")


def open_text(path):
    with open(path, 'rb') as fh:
        gzipped = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt') if gzipped else open(path, 'rt')


def read_records(sample, path, max_bases):
    """[(original_name, sequence)] in file order."""
    records = []
    name = None
    parts = []
    total = 0
    skipped = 0

    def finish():
        nonlocal skipped
        if name is None:
            return
        seq = ''.join(parts)
        if seq:
            records.append((name, seq))
        else:
            skipped += 1
            print(f"Sample '{sample}': record '{name}' has no sequence, dropped", file=sys.stderr)

    try:
        with open_text(path) as fh:
            for lineno, line in enumerate(fh, 1):
                line = line.strip()
                if not line:
                    continue
                if line.startswith('>'):
                    finish()
                    header = line[1:].strip()
                    name = header.split()[0] if header else f'record_{len(records) + skipped + 1}'
                    parts = []
                    continue
                if name is None:
                    fail(sample, f"isn't a FASTA file: it should start with a '>' header line, but line {lineno} is '{line[:40]}'")
                seq = line.upper()
                bad = set(seq) - ALLOWED
                if bad:
                    shown = ' '.join(repr(c) for c in sorted(bad)[:5])
                    fail(sample, f"contig '{name}' has characters that aren't DNA bases ({shown}, line {lineno}). "
                                 "An assembly run needs nucleotide FASTA: not protein, RNA or an alignment")
                parts.append(seq)
                total += len(seq)
                if total > max_bases:
                    fail(sample, f"the sequence is over {max_bases:,} bases, bigger than any bacterial genome. "
                                 "This pipeline annotates bacteria")
            finish()
    except (OSError, EOFError, UnicodeDecodeError) as err:
        fail(sample, f"couldn't read the file ({err}); is it a damaged or truncated download?")
    return records


def gc_percent(seq):
    gc = seq.count('G') + seq.count('C')
    acgt = gc + seq.count('A') + seq.count('T')
    return f"{100 * gc / acgt:.2f}" if acgt else 'NA'


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--sample', required=True)
    ap.add_argument('--in', dest='src', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--table', required=True)
    ap.add_argument('--max-bases', type=int, default=50_000_000)
    args = ap.parse_args()

    records = read_records(args.sample, args.src, args.max_bases)
    if not records:
        fail(args.sample, 'the file has no sequences in it')

    # longest first; sorted() is stable, so equal lengths keep file order
    records.sort(key=lambda rec: -len(rec[1]))

    with open(args.out, 'w') as fasta, open(args.table, 'w') as table:
        table.write('contig\toriginal_name\tlength\tgc\n')
        for i, (original, seq) in enumerate(records, 1):
            contig = f'contig_{i}'
            fasta.write(f'>{contig}\n')
            for start in range(0, len(seq), WRAP):
                fasta.write(seq[start:start + WRAP] + '\n')
            table.write(f'{contig}\t{original}\t{len(seq)}\t{gc_percent(seq)}\n')

    names = [original for original, _ in records]
    if len(set(names)) < len(names):
        print(f"Sample '{args.sample}': some contig names appear more than once in the input; "
              "contigs.tsv lists each under its original name", file=sys.stderr)
    print(f"Sample '{args.sample}': {len(records)} contigs, {sum(len(s) for _, s in records):,} bases", file=sys.stderr)


if __name__ == '__main__':
    main()

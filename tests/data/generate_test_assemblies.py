#!/usr/bin/env python3
"""Build the tiny finished assemblies used by `-profile test --input_type assembly`
(tests/data/assemblies/).

Not run as part of the pipeline -- a one-off generator, like
generate_synthetic_reads.py, re-run only if the fixtures need to change. They
are made to look like what other assemblers hand over, so RENAME_CONTIGS has
something to clean up:

  sample_a  the type-strain snapshot's first genome (sample_a's synthetic
            genome), cut into a short contig followed by the long one, with
            SPAdes-style names, 60-column lines and a lower-case stretch. Comes
            out as contig_1 (the long one) + contig_2, and ~99-100% ANI in the
            species check, like the reads run
  sample_b  a different random genome (no hit in the snapshot), one contig
            with a Flye/Canu-style header, gzipped, 70-column lines

Run from tests/data/:

    python3 generate_test_assemblies.py
"""
import gzip
import os
import random

SNAPSHOT_GENOME = 'typestrains/genomes/TEST_000001.1.fna.gz'
OUT = 'assemblies'


def read_single_fasta(path):
    with gzip.open(path, 'rt') as fh:
        return ''.join(line.strip() for line in fh if not line.startswith('>'))


def wrap(seq, width):
    return '\n'.join(seq[i:i + width] for i in range(0, len(seq), width))


def main():
    os.makedirs(OUT, exist_ok=True)

    genome = read_single_fasta(SNAPSHOT_GENOME)
    cut = 6000
    short, long_ = genome[:cut], genome[cut:]
    # a lower-case (soft-masked) stretch inside the long contig
    long_ = long_[:1000] + long_[1000:1200].lower() + long_[1200:]
    with open(f'{OUT}/sample_a.fasta', 'w') as fh:
        # the short contig first: the long one has to come out as contig_1
        fh.write(f'>NODE_2_length_{len(short)}_cov_8.2\n{wrap(short, 60)}\n')
        fh.write(f'>NODE_1_length_{len(long_)}_cov_31.5\n{wrap(long_, 60)}\n')

    rng = random.Random(1)
    other = ''.join(rng.choice('ACGT') for _ in range(25000))
    with gzip.open(f'{OUT}/sample_b.fa.gz', 'wt') as fh:
        fh.write(f'>tig00000001 len={len(other)} reads=410 circular=true\n{wrap(other, 70)}\n')


if __name__ == '__main__':
    main()

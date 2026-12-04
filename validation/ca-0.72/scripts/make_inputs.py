"""Write the alignments compared between S3det -G reference and ca::mjca (deterministic).

Each FASTA file is the single input of both implementations: S3det reads it directly and the R
comparison script turns it into one factor per position, with the states present as levels.
Usage: python3 -I make_inputs.py <output_dir>
"""
import random
import sys
from pathlib import Path


def fasta(path, seqs):
    path.write_text(''.join(f'>s{i}\n{s}\n' for i, s in enumerate(seqs)))


def by_columns(cols):
    return [''.join(c[i] for c in cols) for i in range(len(cols[0]))]


def fixture160():
    # Same alignment as unequal_groups() in tests/test_regressions.py.
    rng = random.Random(7)
    cols = []
    for p in range(160):
        cols.append('KKKVVVVVV' if p % 4 in (0, 1) else 'KKKKKKVVV' if p % 4 == 2
                    else ''.join(rng.choice('KV') for _ in range(9)))
    return by_columns(cols)


def synthetic(seed, n, q, states, groups, noise):
    # Group-specific states with per-cell noise; constant columns are redrawn (same as the earlier NumPy check).
    rng = random.Random(seed)
    alphabet = 'ACDEFGHIKL'[:states]
    member = [i % groups for i in range(n)]
    cols = []
    while len(cols) < q:
        base = [rng.choice(alphabet) for _ in range(groups)]
        col = ''.join(rng.choice(alphabet) if rng.random() < noise else base[member[i]] for i in range(n))
        if len(set(col)) > 1:
            cols.append(col)
    return by_columns(cols)


out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
fasta(out / '01_fixture_N9_Q160.fa', fixture160())
# Regression-test case: lambda = 0.42, 0.26, 0.21, 0.12 with 1/Q = 0.25; more samples than indicator columns.
fasta(out / '02_small_N12_Q4.fa', by_columns(['KKKKVVVVVVVV', 'KKKKKKKKVVVV', 'KVKVKVKVKVKK', 'KKVVKKVVKVVV']))
# Exact ties: three symmetric groups give lambda = 0.4, 0.4, 0.1, 0.1 (1/Q = 0.067).
fasta(out / '03_ties_N9_Q15.fa', by_columns(['KKKVVVVVV', 'VVVKKKVVV', 'VVVVVVKKK'] * 4 +
                                            ['KVVKVVKVV', 'VKVVKVVKV', 'VVKVVKVVK']))
params = [(4, 12, 2, 2, 0.3), (6, 40, 3, 3, 0.4), (9, 300, 4, 3, 0.5), (9, 25, 2, 3, 0.6),
          (11, 80, 5, 4, 0.5), (30, 4, 2, 3, 0.2), (25, 6, 3, 5, 0.3), (8, 1000, 2, 2, 0.45)]
for seed, (n, q, st, gr, noise) in enumerate(params):
    fasta(out / f'{seed + 4:02d}_synthetic_N{n}_Q{q}_S{st}.fa', synthetic(seed, n, q, st, gr, noise))
print('\n'.join(sorted(p.name for p in out.glob('*.fa'))))

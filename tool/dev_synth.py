#!/usr/bin/env python3
"""Make an explicitly reference-derived DEVELOPMENT fixture; never run by the tool."""
import argparse
import gzip
import math
from pathlib import Path
import random

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('reference_dir', type=Path)
    ap.add_argument('out_dir', type=Path)
    ap.add_argument('--bases', type=int, default=2700000000)
    ap.add_argument('--length', type=int, default=300)
    args = ap.parse_args()
    rng = random.Random(710932)
    records, weights = [], []
    abundance = [0.1, 0.3, 1.0, 3.0, 0.2, 0.5, 1.5, 2.5]
    for i, path in enumerate(sorted(args.reference_dir.glob('*.fna'))):
        seqs = []
        for line in path.read_text().splitlines():
            if line.startswith('>'):
                seqs.append('')
            elif seqs:
                seqs[-1] += line.strip().upper()
        for seq in seqs:
            if len(seq) >= 1000:
                records.append(seq)
                weights.append(len(seq) * abundance[i % len(abundance)])
    if not records:
        raise ValueError('No development reference sequences')
    cumulative, running = [], 0.0
    for weight in weights:
        running += weight
        cumulative.append(running)
    import bisect
    trans = str.maketrans('ACGT', 'TGCA')
    args.out_dir.mkdir(parents=True, exist_ok=True)
    n = args.bases // (2 * args.length)
    actual = [0] * len(records)
    with gzip.open(args.out_dir / 'r1.fq.gz', 'wt', compresslevel=1) as f, gzip.open(args.out_dir / 'r2.fq.gz', 'wt', compresslevel=1) as g:
        for i in range(n):
            ri = bisect.bisect(cumulative, rng.random() * running)
            seq = records[ri]
            pos = rng.randrange(len(seq))
            insert = max(args.length + 30, int(rng.gauss(args.length * 1.45, 60)))
            frag = seq[pos:pos + insert]
            if len(frag) < insert:
                frag += seq[:insert - len(frag)]
            if rng.random() < .5:
                frag = frag.translate(trans)[::-1]
            actual[ri] += args.length * 2
            for mate, handle, read in [(0, f, frag[:args.length]), (1, g, frag[-args.length:].translate(trans)[::-1])]:
                read = list(read)
                q = list('D' * len(read))
                p = .002 if mate == 0 else .004
                at = -1
                while True:
                    at += 1 + int(math.log(max(1e-16, rng.random())) / math.log1p(-p))
                    if at >= len(read):
                        break
                    old = read[at]
                    read[at] = rng.choice([c for c in 'ACGT' if c != old])
                    q[at] = '5' if rng.random() < .65 else 'D'
                if rng.random() < .005:
                    for j in range(max(0, len(read) - 35), len(read)):
                        q[j] = '/'
                        if rng.random() < .1:
                            read[j] = rng.choice('ACGT')
                handle.write(f'@sim_{i}/{mate+1}\n'+''.join(read)+'\n+\n'+''.join(q)+'\n')
            if i and i % 500000 == 0:
                print(f'{i}/{n} pairs', flush=True)
    (args.out_dir / 'manifest.tsv').write_text('sample\ttech\tfiles\nsynthetic\tillumina\tr1.fq.gz,r2.fq.gz\n')
    (args.out_dir / 'generation.txt').write_text('\n'.join(f'{i}\t{len(s)}\t{b}\t{b/len(s):.2f}x' for i, (s,b) in enumerate(zip(records,actual)))+'\n')

if __name__ == '__main__':
    main()

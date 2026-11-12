#!/usr/bin/env python3
"""Original end-to-end checks with synthetic genomes; no external evaluators."""
import gzip
import os
from pathlib import Path
import random
import subprocess
import sys

def rc(s):
    return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]

def read_fasta(path):
    records = []
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            records.append('')
        elif line:
            records[-1] += line
    return records

def main():
    root = Path(__file__).resolve().parent
    work = Path(sys.argv[1]).resolve()
    work.mkdir(parents=True, exist_ok=True)
    rng = random.Random(732101)
    genomes = [''.join(rng.choices('ACGT', k=n)) for n in (33001, 41777)]
    shared = genomes[0][4300:5150]
    genomes[1] = genomes[1][:11100] + shared + genomes[1][11950:]
    genomes[1] = genomes[1][:23000] + genomes[1][5100:5900] + genomes[1][23800:]
    reads = [[], []]
    for gi, genome in enumerate(genomes):
        for p in range(0, len(genome), 17 if gi == 0 else 7):
            frag = (genome + genome)[p:p + 237]
            for mate, seq in enumerate((frag[:151], rc(frag[-151:]))):
                reads[mate].append(f'@gen{gi}_{p}/{mate+1}\n{seq}\n+\n'+('I'*len(seq))+'\n')
    for mate in range(2):
        data = ''.join(reads[mate])
        (work / f'reads {mate+1}.fastq').write_text(data)
        with gzip.open(work / f'reads {mate+1}.fastq.gz', 'wt') as out:
            out.write(data)
    normal = []
    for tech, threads in [('plain', 1), ('gzip', 8)]:
        suffix = '.gz' if tech == 'gzip' else ''
        manifest = work / f'{tech}.tsv'
        manifest.write_bytes(('sample\ttech\tfiles\r\nfixture\tillumina\treads 1.fastq'+suffix+',reads 2.fastq'+suffix+'\r\n').encode())
        out = work / f'{tech}.fa'
        with (work / f'{tech}.log').open('w') as log:
            subprocess.run([str(root / 'run.sh'), str(manifest), str(out), str(threads)], check=True, stderr=log)
        contigs = read_fasta(out)
        assert contigs and sum(map(len, contigs)) > 69000, (tech, sum(map(len, contigs)))
        for seq in contigs:
            assert len(seq) >= 500
            assert any(seq in genome+genome or rc(seq) in genome+genome for genome in genomes), f'Incorrect synthetic contig: {len(seq)} bases'
        normal.append(sorted(min(seq, rc(seq)) for seq in contigs))
    assert normal[0] == normal[1], 'Assemblies differ between one and eight threads or plain/gzip input'
    print('PASS: exact synthetic sequence, repeats, circular genomes, paired reads, gzip/plain paths with spaces, CRLF manifest, 1/8 thread agreement')

if __name__ == '__main__':
    main()

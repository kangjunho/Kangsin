#!/usr/bin/env python3
"""Synthetic FASTQ and paired-end sanity checks. Python 3.9+, standard library."""
import argparse, gzip, itertools, random
from pathlib import Path

def generate():
    rng = random.Random(42)
    root = Path('demo_fastq')
    root.mkdir(exist_ok=False)
    for sample in ('Case01_T','Case01_N'):
        for mate in (1,2):
            with gzip.open(root / f'{sample}_R{mate}.fastq.gz','wt') as out:
                for i in range(100):
                    seq = ''.join(rng.choices('ACGT', k=50))
                    qual = 'I'*50
                    if sample == 'Case01_T' and mate == 2:
                        qual = 'I'*40 + '+'*10
                    out.write(f'@{sample}:{i}/{mate}\n{seq}\n+\n{qual}\n')
    print('Created demo_fastq. Synthetic records for file QC only.')

def records(path, mate):
    with gzip.open(path,'rt',encoding='ascii') as f:
        for i,header in enumerate(f,1):
            seq,plus,qual = [f.readline().rstrip('\r\n') for _ in range(3)]
            fields = header.rstrip().split()
            if not header.startswith('@') or not plus.startswith('+') or not seq or len(seq)!=len(qual):
                raise ValueError(f'{path} record {i}: invalid four-line FASTQ')
            key = fields[0][1:]
            if key.endswith(('/1','/2')):
                if key[-1]!=str(mate):
                    raise ValueError(f'{path} record {i}: reversed mate')
                key = key[:-2]
            if len(fields)>1 and fields[1].startswith(('1:','2:')) and fields[1][0]!=str(mate):
                raise ValueError(f'{path} record {i}: mate label mismatch')
            if not key or any(not 33<=ord(q)<=126 for q in qual):
                raise ValueError(f'{path} record {i}: invalid ID or quality')
            yield key, len(seq), sum(ord(q)-33>=30 for q in qual), seq.upper().count('N')

def check(a,b):
    if Path(a).samefile(b):
        raise ValueError('R1 and R2 must be different files')
    totals = [[0,0,0],[0,0,0]]
    n = 0
    for n,pair in enumerate(itertools.zip_longest(records(a,1),records(b,2)),1):
        if None in pair or pair[0][0]!=pair[1][0]:
            raise ValueError(f'pair {n}: count or ID mismatch')
        for j,r in enumerate(pair):
            for k,v in enumerate(r[1:]):
                totals[j][k]+=v
    if not n:
        raise ValueError('empty FASTQ')
    for j,(bp,q30,ns) in enumerate(totals,1):
        print(f'R{j} pairs={n} bases={bp} Q30={100*q30/bp:.2f}% N={100*ns/bp:.2f}%')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--demo',action='store_true')
    parser.add_argument('files',nargs='*')
    args=parser.parse_args()
    if args.demo and not args.files:
        generate()
    elif not args.demo and len(args.files)==2:
        check(*args.files)
    else:
        parser.error('use --demo or R1.fastq.gz R2.fastq.gz')

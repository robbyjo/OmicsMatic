"""Prepare deterministic quantitative-trait software controls for the sparse SBayesR workflow."""
import argparse
from array import array
import math
from pathlib import Path
import struct
import sys

HEADER = 'Chrom ID GenPos PhysPos A1 A2 A2Freq Index WindStart WindEnd WindSize WindWidth N SamplVar LDsum'


def real_chromosome(prefix, dest):
    """Simulate summary effects as R times 16 fixed coefficients over the complete public chromosome 22."""
    if sys.byteorder != 'little' or array('I').itemsize != 4 or array('f').itemsize != 4:
        raise ValueError('Use a little-endian platform with 32-bit unsigned integers and floats')
    with Path(str(prefix)+'.info').open() as info:
        header = info.readline().split()
        rows = [dict(zip(header, line.split(), strict=True)) for line in info]
    if len(rows) != 16734 or header != HEADER.split():
        raise ValueError('Expected the complete public band_ukb_10k_hm3 chromosome 22')
    causal = {k*len(rows)//17: (-1)**k*(0.035+k%3*0.006) for k in range(1,17)}
    with Path(str(prefix)+'.bin').open('rb') as binary, dest.open('x', newline='\n') as out:
        out.write('SNP A1 A2 freq b se p N\n')
        for snp in rows:
            n = int(snp['WindSize'])
            indices = array('I'); indices.fromfile(binary,n)
            values = array('f'); values.fromfile(binary,n)
            marginal = math.fsum(r*causal[i] for i,r in zip(indices,values) if i in causal)
            af = float(snp['A2Freq'])
            scale = math.sqrt(2*af*(1-af))
            b = marginal/scale
            se = math.sqrt((1-marginal**2)/10000)/scale
            p = math.erfc(abs(b/se)/math.sqrt(2))
            out.write(f"{snp['ID']} {snp['A1']} {snp['A2']} {af:.12g} {b:.12g} {se:.12g} {p:.12g} 10000\n")
        if binary.read(1):
            raise ValueError('Unexpected trailing sparse LD bytes')


def all_chromosomes(dest):
    """Small independent axes for testing an entire 22-chromosome request, allele flips and exclusions."""
    dest.mkdir()
    ref = dest/'reference'
    ref.mkdir()
    with (dest/'simulation.ma').open('x',newline='\n') as gwas:
        gwas.write('SNP A1 A2 freq b se p N\n')
        for c in range(1,23):
            prefix = ref/f'band_chr{c}.ldm.sparse'
            with Path(str(prefix)+'.info').open('x',newline='\n') as info, Path(str(prefix)+'.bin').open('xb') as binary:
                info.write(HEADER+'\n')
                for i in range(256):
                    snp = f'test_{c}_{i}'
                    info.write(f'{c} {snp} 0 {1000+i} A G 0.4 {i} {i} {i} 1 0 10000 0.0 1.0\n')
                    binary.write(struct.pack('<If',i,1.0))
                    if i == 254:
                        continue
                    a1,a2 = ('G','A') if i%3 == 0 else ('A','G')
                    af = 0.6 if a1=='G' else 0.4
                    if i == 255:
                        a1,a2 = 'C','T'
                    b = (0.14 if i%2 else -0.16) if i%31 == 0 else 0.0
                    if a1=='G':
                        b = -b
                    se = 1/math.sqrt(10000*2*af*(1-af))
                    p = math.erfc(abs(b/se)/math.sqrt(2))
                    gwas.write(f'{snp} {a1} {a2} {af} {b} {se:.12g} {p:.12g} 10000\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='mode',required=True)
    real = sub.add_parser('chr22')
    real.add_argument('prefix',type=Path)
    real.add_argument('output_ma',type=Path)
    sub.add_parser('all').add_argument('directory',type=Path)
    args = parser.parse_args()
    if args.mode == 'chr22':
        real_chromosome(args.prefix,args.output_ma)
    else:
        all_chromosomes(args.directory)

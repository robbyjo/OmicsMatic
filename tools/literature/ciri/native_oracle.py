"""Run the v1.1.3 Python 2.7 implementation on existing aligned human libraries."""
from __future__ import print_function

import argparse
import json
import os

from CIRIquant import circ


def main():
    parser = argparse.ArgumentParser()
    for name in ('circles', 'junction', 'genome', 'out'):
        parser.add_argument('--' + name, required=True)
    parser.add_argument('--anchor', type=int, required=True)
    parser.add_argument('--library', type=int, required=True)
    parser.add_argument('--no-fsj', action='store_true')
    args = parser.parse_args()
    os.mkdir(args.out)
    circles = circ.load_bed(args.circles)
    candidates = circ.proc_denovo_bam(args.junction, 1, circles, args.anchor, args.library)
    back, forward = circ.proc_genome_bam(args.genome, 1, circles, candidates, args.anchor, args.out, args.no_fsj)
    levels = circ.expression_level(circles, back, forward)
    circ.output_bsj_ids(back, os.path.join(args.out, 'bsj-ids.tsv'))
    total, mapped = circ.bam_stat(args.genome)
    with open(os.path.join(args.out, 'expected.json'), 'w') as stream:
        json.dump(dict(total=total, mapped=mapped, circles=levels), stream, sort_keys=True)


if __name__ == '__main__':
    main()

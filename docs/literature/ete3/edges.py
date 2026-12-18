# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare unrooted bipartitions, edge lengths and support labels using ETE."""
from pathlib import Path
import json
import sys
from ete3 import Tree


def metrics(path):
    tree = Tree(str(path))
    tips = set(tree.get_leaf_names())
    if len(tips) != len(tree):
        raise ValueError("Duplicate Newick label")
    lengths = {}
    supports = {}
    for node in tree.iter_descendants():
        left = set(node.get_leaf_names())
        right = tips - left
        key = min(tuple(sorted(left)), tuple(sorted(right)))
        lengths[key] = lengths.get(key, 0.0) + node.dist
        if min(len(left), len(right)) >= 2:
            if key in supports and node.support != supports[key]:
                raise ValueError("Incompatible annotations across the root")
            supports[key] = node.support
    return tips, lengths, supports


def differences(a, b):
    keys = a.keys() & b.keys()
    return dict(shared=len(keys), only_run=len(a)-len(keys), only_archive=len(b)-len(keys),
                changed=sum(a[k] != b[k] for k in keys),
                max_difference=max((abs(a[k] - b[k]) for k in keys), default=0.0))


if __name__ == "__main__":
    folder, reference = map(Path, sys.argv[1:])
    results = {}
    for original in sorted(folder.glob("NOV*.nw")):
        new = reference / original.stem / "tree.nwk"
        nt, nl, ns = metrics(new)
        ot, ol, os = metrics(original)
        if nt != ot:
            raise ValueError(original)
        results[original.stem] = dict(tips=len(ot), lengths=differences(nl, ol),
                                      supports=differences(ns, os))
    print(json.dumps(results, indent=2))

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.BitSet;
import java.util.List;
import java.util.Map;
import org.jlinalg.genetics.PlinkBedDataset.Sample;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** PLINK 2 greedy kinship pruning order on the exact, user-selected conflict graph. */
final class PlinkKingPrune {
    private final BitSet[] edges;
    private final int[] degree;

    PlinkKingPrune(int size) {
        edges = new BitSet[size];
        degree = new int[size];
        for (int i = 0; i < size; i++) edges[i] = new BitSet();
    }

    void flag(int a, int b) {
        edges[a].set(b);
        edges[b].set(a);
        degree[a]++;
        degree[b]++;
    }

    // Protect the first leaf. If there are no leaves, break maximum-degree ties in FAM order.
    private int next() {
        int maximum = 0, drop = -1;
        for (int i = 0; i < edges.length; i++) {
            if (degree[i] == 1) return edges[i].nextSetBit(0);
            if (degree[i] > maximum) {
                maximum = degree[i];
                drop = i;
            }
        }
        return drop;
    }

    void write(Path dir, List<Sample> samples, Map<String,Object> manifest) throws IOException {
        BitSet removed = new BitSet();
        try (var trace = output(dir, "pruning.tsv", "STEP", "FID", "IID", "DEGREE")) {
            for (int v; (v = next()) >= 0;) {
                Sample s = samples.get(v);
                removed.set(v);
                trace.printRecord(removed.cardinality(), s.familyId(), s.individualId(), degree[v]);
                for (int w = edges[v].nextSetBit(0); w >= 0; w = edges[v].nextSetBit(w + 1)) {
                    edges[w].clear(v);
                    degree[w]--;
                }
                degree[v] = 0;
                edges[v].clear();
            }
        }
        try (var keep = output(dir, "keep.tsv", "FID", "IID");
             var drop = output(dir, "remove.tsv", "FID", "IID")) {
            for (int i = 0; i < samples.size(); i++) {
                Sample s = samples.get(i);
                (removed.get(i) ? drop : keep).printRecord(s.familyId(), s.individualId());
            }
        }
        manifest.put("kept", samples.size() - removed.cardinality());
        manifest.put("removed", removed.cardinality());
    }
}

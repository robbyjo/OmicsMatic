/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.ChainLiftover;

/** All-hit point projection. The interval engine rejects multiple qualifying hits. */
final class GwasLiftoverIndex {
    private record Block(long start, long end, String dest, long origin, boolean reverse, long score, long chain) {}
    record Hit(String chrom, long position, String strand, long score, long chain) {}
    private static final class Chrom {
        private final List<Block> blocks = new ArrayList<>();
        private long[] rightmost;
        void sort() {
            blocks.sort(Comparator.comparingLong(Block::start));
            rightmost = new long[blocks.size()];
            long end = 0;
            for (int i = 0; i < blocks.size(); i++) rightmost[i] = end = Math.max(end, blocks.get(i).end);
        }
        List<Hit> hits(long pos, String strand) {
            int lo = 0, hi = blocks.size();
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (blocks.get(mid).start <= pos) lo = mid+1;
                else hi = mid;
            }
            var found = new ArrayList<Hit>();
            for (int i = lo - 1; i >= 0 && rightmost[i] > pos; i--) {
                Block b = blocks.get(i);
                if (pos >= b.end) continue;
                long delta = pos - b.start;
                long target = b.reverse ? b.origin - delta : b.origin + delta;
                String orientation = b.reverse ? (strand.equals("+") ? "-" : "+") : strand;
                found.add(new Hit(b.dest,target,orientation,b.score,b.chain));
            }
            found.sort(Comparator.comparingLong(Hit::score).reversed().thenComparingLong(Hit::chain));
            return found;
        }
    }

    private final Map<String,Chrom> chromosomes = new HashMap<>();
    final ChainLiftover.ChainSummary summary;

    GwasLiftoverIndex(Path path) throws IOException {
        summary = ChainLiftover.inspect(path);
        try (var reader = FollowupSupport.textReader(path)) {
            String line, target = null;
            Chrom current = null;
            long start = 0, q = 0, length = 0, score = 0, chain = 0;
            boolean reverse = false;
            long blocks = 0;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] x = line.strip().split("\\s+");
                if (x[0].equals("chain")) {
                    current = chromosomes.computeIfAbsent(x[2], k -> new Chrom());
                    start = Long.parseLong(x[5]);
                    target = x[7];
                    length = Long.parseLong(x[8]);
                    reverse = x[9].equals("-");
                    q = Long.parseLong(x[10]);
                    score = Long.parseLong(x[1]);
                    chain = Long.parseLong(x[12]);
                } else {
                    long n = Long.parseLong(x[0]);
                    current.blocks.add(new Block(start, Math.addExact(start,n),target,reverse ? length-1-q : q,
                            reverse,score,chain));
                    if (x.length == 3) {
                        start = Math.addExact(start+n,Long.parseLong(x[1]));
                        q = Math.addExact(q+n,Long.parseLong(x[2]));
                    }
                    blocks++;
                }
            }
            if (blocks != summary.blocks()) throw new IOException("Chain changed while reading");
        }
        chromosomes.values().forEach(Chrom::sort);
    }

    boolean known(String chrom) { return chromosomes.containsKey(chrom); }

    List<Hit> lookup(String chrom, long pos, String strand) {
        var source = chromosomes.get(chrom);
        return source == null ? List.of() : source.hits(pos,strand);
    }
}

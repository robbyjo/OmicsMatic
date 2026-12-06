/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.cli.PlotsrBlocks.Block;

/** Propagates a focal interval on syntenic anchors in both directions of a genome chain. */
final class PlotsrRegion {
    private PlotsrRegion() { }
    private static final Pattern REGION = Pattern.compile("([^:]+):([^:]+):(\\d+)-(\\d+)");
    private record Span(String chr, long start, long end) { }

    static Set<String> select(String reg, boolean extend, List<PlotsrGenomes.Genome> genomes, List<List<Block>> pairs) throws IOException {
        var match = REGION.matcher(reg);
        if (!match.matches()) throw new IOException("Expected --reg GenomeID:ChromosomeID:Start-End");
        String genome = match.group(1);
        int focal = -1;
        for (int i=0; i<genomes.size(); i++) if (genomes.get(i).id().equals(genome)) focal=i;
        if (focal<0) throw new IOException("Unknown genome in --reg: " + genome);
        var origin = new Span(match.group(2),Long.parseLong(match.group(3)),Long.parseLong(match.group(4)));
        if (origin.start<1 || origin.end<origin.start || origin.end>genomes.get(focal).lengths().getOrDefault(origin.chr,0L)) throw new IOException("Requested region is outside its chromosome bounds: " + reg);
        var anchors = new ArrayList<List<Block>>(Collections.nCopies(pairs.size(),null));
        Span current = origin;
        for (int i=focal-1; i>=0; i--) {
            var chain = overlap(pairs.get(i),current,true);
            anchors.set(i,chain);
            current = span(chain,false);
        }
        current = origin;
        for (int i=focal; i<pairs.size(); i++) {
            var chain = overlap(pairs.get(i),current,false);
            anchors.set(i,chain);
            current = span(chain,true);
        }
        long low = origin.start, high = origin.end;
        if (extend) {
            for (var chain : anchors) for (Block b : chain) {
                low = Math.min(low,Math.min(Math.min(b.a0(),b.a1()),Math.min(b.b0(),b.b1())));
                high = Math.max(high,Math.max(Math.max(b.a0(),b.a1()),Math.max(b.b0(),b.b1())));
            }
        }
        for (int i=0; i<pairs.size(); i++) {
            List<Block> chain = anchors.get(i);
            Span a = span(chain,false), b = span(chain,true);
            var output = new ArrayList<Block>();
            if (extend) {
                for (Block row : chain) if (!row.a().equals(a.chr) || !row.b().equals(b.chr)) throw new IOException("Ambiguous chromosome partner in --reg --rtr; supply a unique chain of syntenic anchors.");
                a = new Span(a.chr,low,high);
                b = new Span(b.chr,low,high);
                for (Block row : pairs.get(i)) {
                    if (row.syn() && intersects(row,a) && intersects(row.axesSwapped(),b)) {
                        Block clipped = trim(row,low,high);
                        output.add(trim(clipped.axesSwapped(),low,high).axesSwapped());
                    }
                }
            } else output.addAll(chain);
            for (Block row : pairs.get(i)) {
                if (!row.syn() && row.a().equals(a.chr) && row.b().equals(b.chr) &&
                    row.a0()>=a.start && row.a1()<=a.end && row.b0()>=b.start && row.b1()<=b.end) output.add(row);
            }
            output.sort(PlotsrBlocks.REFERENCE);
            pairs.set(i,output);
        }
        Set<String> visible = new HashSet<>();
        for (Block row : pairs.get(0)) visible.add(row.a());
        return visible;
    }

    private static Span span(List<Block> blocks, boolean query) {
        Block first = blocks.get(0);
        long start=Long.MAX_VALUE, end=Long.MIN_VALUE;
        for (Block b : blocks) {
            start = Math.min(start,query ? b.b0() : b.a0());
            end = Math.max(end,query ? b.b1() : b.a1());
        }
        return new Span(query ? first.b() : first.a(),start,end);
    }

    private static List<Block> overlap(List<Block> blocks, Span interval, boolean reverse) throws IOException {
        var selected = new ArrayList<Block>();
        for (Block b : blocks) {
            if (!b.syn()) continue;
            Block target = reverse ? b.axesSwapped() : b;
            if (!intersects(target,interval)) continue;
            Block clipped = trim(target,interval.start,interval.end);
            selected.add(reverse ? clipped.axesSwapped() : clipped);
        }
        if (selected.isEmpty()) throw new IOException("No overlapping SYN anchors on " + interval.chr + " between " + interval.start + " and " + interval.end + ". Check the region and filtering options.");
        return selected;
    }

    private static boolean intersects(Block block, Span interval) {
        return block.a().equals(interval.chr) && block.a0()<=interval.end && block.a1()>=interval.start;
    }

    private static Block trim(Block b, long lower, long upper) throws IOException {
        long left=b.a0(), right=b.a1(), otherLeft=b.b0(), otherRight=b.b1();
        // Upstream truncates each interpolation separately, including when both ends change.
        if (left<lower) {
            if (right==left) throw new IOException("Zero-length interpolation anchor");
            double fraction = (double)(right-lower)/(right-left);
            otherLeft = (long)(otherRight-(otherRight-otherLeft)*fraction);
            left=lower;
        }
        if (right>upper) {
            if (right==left) throw new IOException("Zero-length interpolation anchor");
            double fraction=(double)(upper-left)/(right-left);
            otherRight = (long)(otherLeft+(otherRight-otherLeft)*fraction);
            right=upper;
        }
        return b.coordinates(left,right,otherLeft,otherRight);
    }
}

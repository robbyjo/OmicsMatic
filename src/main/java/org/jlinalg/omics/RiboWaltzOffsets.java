/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import java.util.*;

/** Read-length stratification, end periodicity and two-stage riboWaltz 2.0 offset estimation. */
public final class RiboWaltzOffsets {
    private RiboWaltzOffsets() {}

    public record Read(String sample, String transcript, int end5, int end3, int length, int cdsStart, int cdsStop) {}

    public record Offset(int length, double totalPercentage, double sitePercentage, boolean aroundSite,
                         Integer tentative5, Integer tentative3, int corrected5, int corrected3) {
        public boolean usable() { return corrected5 >= 3 && length - corrected3 >= 4; }
    }

    public record Estimate(String end, int distance, List<Offset> offsets) {}

    /** Counts for one sample and length. Each endpoint's frame denominator uses its own CDS overlap. */
    public static final class LengthGroup {
        private long total, spanning;
        private final long[] frames5 = new long[3], frames3 = new long[3];
        private final NavigableMap<Integer,Long> hist5 = new TreeMap<>(), hist3 = new TreeMap<>();
        public long total() { return total; }
        public long spanning() { return spanning; }
        public long frame5(int frame) { return frames5[frame]; }
        public long frame3(int frame) { return frames3[frame]; }

        public void observe(Read read, boolean start, int flanking) {
            total++;
            if (read.cdsStart() != 0) {
                countEnd(frames5, read.end5(), read);
                countEnd(frames3, read.end3(), read);
            }
            int anchor = start ? read.cdsStart() : read.cdsStop() - 5;
            int d5 = read.end5() - anchor, d3 = read.end3() - anchor;
            if (d5 <= -flanking && d3 >= flanking - 1) {
                spanning++;
                hist5.merge(d5, 1L, Long::sum);
                hist3.merge(d3, 1L, Long::sum);
            }
        }

        private static void countEnd(long[] frames, int end, Read read) {
            if (end >= read.cdsStart() && end <= read.cdsStop()) frames[(end-read.cdsStart()) % 3]++;
        }

        public boolean periodic(double threshold) {
            return passes(frames5,threshold) && passes(frames3,threshold);
        }

        private static boolean passes(long[] frames, double threshold) {
            long n = frames[0]+frames[1]+frames[2];
            long peak = Math.max(frames[0],Math.max(frames[1],frames[2]));
            return n>0 && (double)peak/n*100 >= threshold;
        }
    }

    private record Peaks(Integer five, Integer three) {}
    private record Mode(Integer distance, double support) {}

    public static Estimate estimate(NavigableMap<Integer,LengthGroup> groups, String extremity) {
        if (!Set.of("auto","5end","3end").contains(extremity))
            throw new IllegalArgumentException("Choose auto, 5end or 3end for --extremity");
        long n = 0, spanning = 0;
        int shortest = Integer.MAX_VALUE;
        for (var entry : groups.entrySet()) {
            var g = entry.getValue();
            n += g.total;
            spanning += g.spanning;
            if (g.spanning>0) shortest=Math.min(shortest,entry.getKey());
        }
        if (spanning==0) throw new IllegalArgumentException("No retained read spans the selected anchor and flanks. Check coordinates, --start, --flanking and length filtering");
        Map<Integer,Peaks> peaks = new HashMap<>();
        Map<Integer,Double> weights5 = new HashMap<>(), weights3 = new HashMap<>();
        for (var entry : groups.entrySet()) {
            var g = entry.getValue();
            var p = new Peaks(tentative(g.hist5),tentative(g.hist3));
            peaks.put(entry.getKey(),p);
            // The release selects both consensus tables using the nonmissing 5' tentative-offset mask.
            if (p.five()!=null) {
                double percentage = 100*((double)g.spanning/spanning);
                weights5.merge(p.five(),percentage,Double::sum);
                weights3.merge(p.three(),percentage,Double::sum);
            }
        }
        Mode five = mode(weights5), three = mode(weights3);
        boolean use3 = extremity.equals("3end");
        if (extremity.equals("auto")) {
            if (three.support()>five.support()) {
                if (three.distance()==null) throw new IllegalArgumentException("The winning 3' offset is undefined in the original auto rule. Inspect adjacent end positions or specify --extremity 5end");
                use3=three.distance()<=shortest-2;
            } else use3=five.distance()>shortest-1;
        }
        Integer best = use3 ? three.distance() : five.distance();
        if (best==null) throw new IllegalArgumentException("The selected end has no defined consensus. Check footprint distributions or select a supported end");
        var offsets = new ArrayList<Offset>();
        for (var entry : groups.entrySet()) {
            int length = entry.getKey();
            var g = entry.getValue();
            var p = peaks.get(length);
            int adjusted = corrected(use3?g.hist3:g.hist5,best,use3);
            int c5 = use3 ? length-1-adjusted : Math.abs(adjusted);
            int c3 = use3 ? adjusted : Math.abs(c5-length+1);
            offsets.add(new Offset(length,percentage(g.total,n),percentage(g.spanning,spanning),g.spanning>0,
                p.five()==null ? null : Math.abs(p.five()),p.three(),c5,c3));
        }
        return new Estimate(use3?"3end":"5end",Math.abs(best),List.copyOf(offsets));
    }
    private static double percentage(long count,long total) {
        return Math.rint(((double)count/total)*100*1000)/1000;
    }

    // A temporary peak needs two observed neighbors. Tied heights use the smaller signed distance.
    private static Integer tentative(NavigableMap<Integer,Long> counts) {
        Integer best = null;
        long height = 0;
        for (var e : counts.entrySet()) {
            int x=e.getKey();
            Long left=counts.get(x-1),right=counts.get(x+1);
            if (left!=null && right!=null && e.getValue()>left && e.getValue()>right && e.getValue()>height) {
                best=x;
                height=e.getValue();
            }
        }
        return best;
    }

    private static Mode mode(Map<Integer,Double> weights) {
        if (weights.isEmpty()) throw new IllegalArgumentException("No usable tentative 5' peak. The original estimator needs both neighboring distances. Inspect reads near the anchor");
        double maximum=Collections.max(weights.values());
        var top=weights.entrySet().stream().filter(e->e.getValue()==maximum).toList();
        if (top.size()!=1) throw new IllegalArgumentException("Multiple equally supported consensus offsets. The original estimator cannot choose a scalar offset. Inspect the sample or apply externally established offsets");
        return new Mode(top.get(0).getKey(),maximum);
    }

    private static int corrected(NavigableMap<Integer,Long> counts, int best, boolean use3) {
        if (counts.isEmpty()) return best;
        // Source pads the left above its first count and pads the right only at the 5' end.
        int left=counts.firstKey(),right=counts.lastKey(),closest=best;
        long minDistance=Long.MAX_VALUE;
        for (var e : counts.entrySet()) {
            int x=e.getKey();
            if (x==left || use3 && x==right) continue;
            if (e.getValue()<=counts.getOrDefault(x-1,0L) || e.getValue()<=counts.getOrDefault(x+1,0L)) continue;
            long gap=Math.abs((long)x-best);
            if (gap<minDistance) { minDistance=gap; closest=x; }
        }
        return closest;
    }
}

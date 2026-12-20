/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import jdistlib.Beta;
import jdistlib.HyperGeometric;

/** Fixed-score CentriMo tests on observed best-site midpoint counts. */
final class CentrimoWindows {
    private CentrimoWindows() {}

    record Counts(double[] bins, int total) {}
    record Region(int first, int width, double sites, double logP, double logAdjusted) {
        int last() { return first + width - 1; }
    }
    record Result(List<Region> regions, long tests, int minWidth, int maxWidth) {}

    static double logTail(double sites, int total, double binProbability) throws IOException {
        if (sites < -1e-8 || sites > total + 1e-8)
            throw new IOException("Window counts exceed the eligible sequence total; use full-precision best-site counts");
        if (sites <= 0 || total == 0 || binProbability == 1) return 0;
        sites = Math.min(sites, total);
        return Beta.cumulative(binProbability, sites, total - sites + 1, true, true);
    }

    // Same small-product linearization and large-product cap as MEME Suite's LOGEV.
    static double adjust(double logP, long tests) {
        double logProduct = logP + Math.log(tests);
        if (logProduct < -13.8155105579643) return logProduct;
        if (logProduct > 4.60517018598809 || logP >= 0) return 0;
        double noHit = Math.log(tests) > 4.60517018598809
                ? Math.log1p(-1e-6) * Math.exp(logProduct + 13.8155105579643)
                : tests * Math.log1p(-Math.exp(logP));
        return Math.log(-Math.expm1(noHit));
    }

    static double logFisher(double sites, int total, double controlSites, int controlTotal) {
        int observed = (int)Math.round(sites);
        int control = (int)Math.round(controlSites);
        if (total == 0 || controlTotal == 0 || (long)observed * controlTotal < (long)control * total)
            return 0;
        return HyperGeometric.cumulative(observed - 1.0, total, controlTotal, (double)observed + control, false, true);
    }

    static double[] prefix(double[] bins) {
        double[] sums = new double[bins.length + 1];
        for (int j = 0; j < bins.length; j++) sums[j+1] = sums[j] + bins[j];
        return sums;
    }

    static Result test(Counts primary, int requestedMin, int requestedMax, boolean local,
            int motifs, double evalue, List<String> warnings) throws IOException {
        int n = primary.bins.length;
        if (n <= 2) {
            warnings.add("Too few attainable midpoint bins for a positive, non-full-width window with this parity.");
            return new Result(List.of(), 0, 0, 0);
        }
        int max = requestedMax == 0 ? n-1 : Math.min(requestedMax, n-1);
        int min = requestedMin == 0 ? 1 : requestedMin;
        if (requestedMax >= n) warnings.add("Maximum region width clipped to " + max + " to leave at least one flanking bin.");
        if (requestedMin != 0 && min >= max) {
            min = max - 1;
            warnings.add("Minimum region width reduced to " + min + " before parity adjustment.");
        }
        if (min % 2 != n % 2) min++;
        if (max % 2 != n % 2) max--;
        if (min < 1 || max < min) {
            warnings.add("No window has the required midpoint parity at these width limits.");
            return new Result(List.of(), 0, min, max);
        }
        long widths = max - min + 1L;
        long tests = local ? widths * (2L*n + 2 - min - max) / 2 : (max-min)/2 + 1L;
        if (tests > 2000000) throw new IOException("More than 2,000,000 windows; narrow the width bounds or use central mode");
        if (primary.total == 0) {
            warnings.add("No primary sequence had a qualifying best site.");
            return new Result(List.of(), tests, min, max);
        }
        double[] sums = prefix(primary.bins);
        double cutoff = Math.min(0, Math.log(evalue) - Math.log(motifs));
        List<Region> passed = new ArrayList<>();
        double ignoredSites = -1;
        for (int width = min; width <= max; width += local ? 1 : 2) {
            int start = local ? 0 : (n-width)/2;
            int finalStart = local ? n-width : start;
            for (int i = start; i <= finalStart; i++) {
                double sites = sums[i+width] - sums[i];
                if (sites <= ignoredSites) continue;
                double logP = logTail(sites, primary.total, (double)width/n);
                double adjusted = adjust(logP, tests);
                if (adjusted <= cutoff) passed.add(new Region(i, width, sites, logP, adjusted));
                else ignoredSites = sites;
            }
        }
        passed.sort(Comparator.comparingDouble(Region::logAdjusted)
                .thenComparingInt(Region::width).thenComparingInt(Region::first));
        BitSet used = new BitSet(n);
        List<Region> selected = new ArrayList<>();
        for (Region r : passed) {
            int overlap = used.nextSetBit(r.first);
            if (overlap >= 0 && overlap <= r.last()) continue;
            selected.add(r);
            used.set(r.first, r.last()+1);
        }
        if (selected.isEmpty()) warnings.add("No tested window met the specified E-value threshold.");
        return new Result(selected, tests, min, max);
    }
}

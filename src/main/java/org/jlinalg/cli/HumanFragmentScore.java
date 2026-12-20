/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;

/**
 * Score a supplied human peptide candidate against an already conditioned centroid spectrum.
 * Kong et al. 2017, doi:10.1038/nmeth.4256, Online Methods (4) and (5), define the observed-mass
 * window and the product of two factorials and two intensity sums. Use natural logs, as in
 * Nesvilab PTM-Shepherd's Spectrum.getHyper for ordinary positive series sums above one.
 * Closed endpoints, exact positive input intensities and overlap handling are explicit local choices.
 */
final class HumanFragmentScore {
    private HumanFragmentScore() {}

    record Ion(char series, int ordinal, int charge, double mz) {
        Ion {
            if (series != 'b' && series != 'y')
                throw new IllegalArgumentException("Use b or y for the ion series.");
            if (ordinal < 1 || charge < 1 || !positive(mz))
                throw new IllegalArgumentException("Supply positive ion ordinals, charges and finite m/z values.");
        }
    }

    private record Label(char series, int ordinal, int charge) {}

    /** Zero-based observed index. Both signed errors are observed minus theoretical. */
    record Hit(int peakIndex, Ion ion, double observedMz, double intensity, double errorDa,
               double errorPpm, int peakCandidates, int ionCandidates) {
        boolean unique() { return peakCandidates == 1 && ionCandidates == 1; }
    }

    /** Counts and sums include only isolated one-to-one pairs, even when strict scoring is withheld. */
    record Result(String status, double score, int bCount, int yCount, double bIntensity, double yIntensity,
                  List<Hit> hits) {
        Result { hits = List.copyOf(hits); }
        boolean scored() { return Double.isFinite(score); }
    }

    private static final Comparator<Ion> ORDER = Comparator.comparingDouble(Ion::mz)
            .thenComparingInt(Ion::series).thenComparingInt(Ion::ordinal).thenComparingInt(Ion::charge);

    private static boolean positive(double x) { return x > 0 && Double.isFinite(x); }

    private static int firstAtLeast(Ion[] ions, double lower) {
        int left = 0;
        int right = ions.length;
        while (left < right) {
            int mid = (left + right) >>> 1;
            if (ions[mid].mz() < lower) left = mid + 1;
            else right = mid;
        }
        return left;
    }

    private static double logFactorial(int n) {
        double value = 0;
        for (int i = 2; i <= n; i++) value += Math.log(i);
        return value;
    }

    static Result score(double[] mz, double[] intensity, List<Ion> ions, double tolerance, boolean ppm) {
        return score(mz, intensity, ions, tolerance, ppm, false);
    }

    /**
     * Callers supply only charge-compatible ions. Preserve all in-window pairs, including exact
     * ties. A peak matching several ions, or an ion matching several peaks, rules out every pair
     * involving that peak or ion. Never iteratively reassign a peak after dropping a competitor.
     */
    static Result score(double[] mz, double[] intensity, List<Ion> ions, double tolerance,
                        boolean ppm, boolean uniqueOnly) {
        if (mz == null || intensity == null || mz.length != intensity.length || ions == null)
            throw new IllegalArgumentException("Supply paired m/z and intensity arrays and theoretical ions.");
        if (!positive(tolerance))
            throw new IllegalArgumentException("Supply a finite positive fragment tolerance.");
        Ion[] sorted = ions.toArray(Ion[]::new);
        var labels = new HashSet<Label>();
        for (Ion ion : sorted) {
            if (ion == null || !labels.add(new Label(ion.series(), ion.ordinal(), ion.charge())))
                throw new IllegalArgumentException("Missing ion or duplicate series, ordinal and charge.");
        }
        Arrays.sort(sorted, ORDER);

        // A contiguous range per peak suffices. Count both endpoints before accepting any pair.
        int[] first = new int[mz.length];
        int[] end = new int[mz.length];
        int[] multiplicity = new int[sorted.length];
        for (int p = 0; p < mz.length; p++) {
            if (!positive(mz[p]) || !positive(intensity[p]) || (p > 0 && mz[p] <= mz[p - 1]))
                throw new IllegalArgumentException("Use strictly increasing positive centroid m/z and positive "
                        + "intensities, all finite. Check peak index " + p + ".");
            double radius = ppm ? mz[p] * (tolerance / 1_000_000.0) : tolerance;
            double upper = mz[p] + radius;
            if (!positive(radius) || !Double.isFinite(upper))
                throw new IllegalArgumentException("Fragment tolerance window is outside the numeric range.");
            first[p] = firstAtLeast(sorted, mz[p] - radius);
            int i = first[p];
            while (i < sorted.length && sorted[i].mz() <= upper) multiplicity[i++]++;
            end[p] = i;
        }
        var hits = new ArrayList<Hit>();
        int b = 0, y = 0;
        double sumB = 0, sumY = 0;
        boolean ambiguous = false;
        for (int p = 0; p < mz.length; p++) {
            for (int i = first[p]; i < end[p]; i++) {
                Ion ion = sorted[i];
                double error = mz[p] - ion.mz();
                double relative = (error / mz[p]) * 1_000_000.0;
                if (!Double.isFinite(relative))
                    throw new IllegalArgumentException("Fragment ppm error is outside the numeric range.");
                Hit hit = new Hit(p, ion, mz[p], intensity[p], error, relative, end[p] - first[p], multiplicity[i]);
                hits.add(hit);
                if (!hit.unique()) ambiguous = true;
                else if (ion.series() == 'b') {
                    b++;
                    sumB += intensity[p];
                } else {
                    y++;
                    sumY += intensity[p];
                }
            }
        }
        if (!Double.isFinite(sumB) || !Double.isFinite(sumY))
            throw new IllegalArgumentException("Matched intensity sum overflow. Check intensity units.");
        String status;
        double score = Double.NaN;
        if (ambiguous && !uniqueOnly) status = "AMBIGUOUS";
        else if (b == 0 && y == 0) status = "NO_MATCH";
        else if (b == 0) status = "MISSING_B";
        else if (y == 0) status = "MISSING_Y";
        else {
            status = ambiguous ? "UNIQUE_ONLY" : "OK";
            score = logFactorial(b) + logFactorial(y) + Math.log(sumB) + Math.log(sumY);
        }
        return new Result(status, score, b, y, sumB, sumY, hits);
    }
}

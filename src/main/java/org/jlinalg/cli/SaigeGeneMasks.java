/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Native membership/count calculation for the pinned original 1.5.2 gene path.
 * SKAT, SKAT-O, SPA, PCG and mixed-model estimation remain upstream algorithms.
 */
final class SaigeGeneMasks {
    private SaigeGeneMasks() { }

    enum Weights { BETA_1_25, EQUAL, CUSTOM_NONNEGATIVE }

    record Settings(List<String> annotations, List<Double> maximumMafs,
                    double minimumMaf, double minimumMac, double maximumMissing,
                    double collapseMac, Weights weights, double zeroCutoff, double zeroMac,
                    double minimumBurdenMac) {
        Settings {
            annotations = List.copyOf(annotations);
            maximumMafs = List.copyOf(maximumMafs);
            if (annotations.isEmpty() || annotations.size() > 64
                    || new HashSet<>(annotations).size() != annotations.size())
                throw new IllegalArgumentException("Require 1..64 distinct literal annotation masks");
            for (String mask : annotations) {
                if (mask == null || mask.isEmpty() || mask.equals("Cauchy")
                        || mask.indexOf(':') >= 0 || mask.indexOf(',') >= 0
                        || mask.chars().anyMatch(c -> Character.isISOControl(c) || c == ' ')
                        || Arrays.stream(mask.split(";", -1)).anyMatch(String::isEmpty))
                    throw new IllegalArgumentException("Require literal semicolon-union annotations; no source colon alias or ambiguous Cauchy label");
            }
            if (maximumMafs.isEmpty() || maximumMafs.size() > 64)
                throw new IllegalArgumentException("Require 1..64 explicit MAF bounds");
            double previous = -1;
            for (double maf : maximumMafs) {
                if (!Double.isFinite(maf) || maf <= 0 || maf > .5 || maf <= previous)
                    throw new IllegalArgumentException("MAF bounds must be strictly increasing in (0,0.5]");
                previous = maf;
            }
            finite(minimumMaf, 0, .5, "minimum MAF");
            finite(minimumMac, 0, 2000000, "minimum MAC");
            finite(maximumMissing, 0, 1, "maximum missingness");
            finite(collapseMac, 0, 2000000, "collapse MAC");
            finite(zeroCutoff, 0, 2, "dosage cleanup");
            finite(zeroMac, 0, 2000000, "cleanup MAC");
            finite(minimumBurdenMac, 0, 2000000, "minimum burden MAC");
            Objects.requireNonNull(weights);
        }
    }

    record Member(String id, String annotation, String originalWeight,
                  SaigeGenotypes.Calls calls) { }

    record Mask(String annotation, double maximumMaf, List<String> rare, List<String> ultraRare,
                double minorCount, double caseMinorCount, double controlMinorCount,
                double burdenSelectionMac, boolean nonzeroCollapsedDosage, String omission) {
        Mask { rare = List.copyOf(rare); ultraRare = List.copyOf(ultraRare); }
        boolean hasTestComponent() { return !rare.isEmpty() || nonzeroCollapsedDosage; }
    }

    /** Members arrive in original source genomic order; no ID deduplication or repair. */
    static List<Mask> calculate(List<Member> members, Settings settings, int samples,
                                int[] binary) throws IOException {
        if (samples < 1 || binary != null && binary.length != samples)
            throw new IOException("Gene cohort must be nonempty and match declared binary outcomes");
        if (binary != null) for (int y : binary)
            if (y != 0 && y != 1) throw new IOException("Gene outcomes must be explicit 0/1");
        var seen = new HashSet<String>();
        for (Member member : members) {
            if (member.id() == null || !seen.add(member.id()) || member.annotation() == null)
                throw new IOException("Original gene analysis refuses duplicate variant IDs; format inspection alone does not admit analysis");
            if (member.calls().summary().samples() != samples)
                throw new IOException("Gene member cohort differs");
        }
        boolean customized = settings.weights() == Weights.EQUAL;
        double[] weights = new double[members.size()];
        if (settings.weights() == Weights.CUSTOM_NONNEGATIVE) {
            for (int i = 0; i < members.size(); i++) {
                try { weights[i] = Double.parseDouble(members.get(i).originalWeight()); }
                catch (RuntimeException failure) { throw new IOException("Custom gene weights must be finite original numeric tokens", failure); }
                if (!Double.isFinite(weights[i]) || weights[i] < 0)
                    throw new IOException("This qualified gene profile requires nonnegative finite weights; signed original-source failure is retained separately");
                customized |= weights[i] != 0;
            }
        } else if (customized) Arrays.fill(weights, 1);

        var output = new ArrayList<Mask>();
        for (String annotation : settings.annotations()) {
            Set<String> labels = new HashSet<>(Arrays.asList(annotation.split(";", -1)));
            for (double maxMaf : settings.maximumMafs()) {
                var rare = new ArrayList<String>();
                var ultra = new ArrayList<String>();
                double[] collapsed = new double[samples], unweighted = new double[samples];
                double total = 0, cases = 0, controls = 0, burdenCount = 0;
                for (int k = 0; k < members.size(); k++) {
                    Member member = members.get(k);
                    var stats = member.calls().summary();
                    double maf = Math.min(stats.frequency(), 1 - stats.frequency());
                    double mac = Math.min(stats.alleleCount(), 2.0 * samples - stats.alleleCount());
                    if (!labels.contains(member.annotation())
                            || !SaigeGenotypes.passesGroupQc(stats, settings.minimumMaf(),
                            settings.minimumMac(), settings.maximumMissing()) || maf > maxMaf
                            || maf > settings.maximumMafs().get(settings.maximumMafs().size() - 1)) continue;
                    double[] dosage = member.calls().minorDosages();
                    if (mac <= settings.collapseMac()) {
                        ultra.add(member.id());
                        for (int i = 0; i < samples; i++) {
                            collapsed[i] = Math.max(collapsed[i], (customized ? weights[k] : 1) * dosage[i]);
                            if (customized) unweighted[i] = Math.max(unweighted[i], dosage[i]);
                        }
                    } else {
                        rare.add(member.id());
                        total += mac;
                        for (int i = 0; i < samples; i++) {
                            burdenCount += dosage[i];
                            if (binary != null) { if (binary[i] == 1) cases += dosage[i]; else controls += dosage[i]; }
                        }
                    }
                }
                double collapsedCount = accumulate(collapsed);
                double collapsedFrequency = collapsedCount / samples / 2;
                if (!Double.isFinite(collapsedFrequency) || collapsedFrequency > 1)
                    throw new IOException("Original weighted ultra-rare dosage lies outside this qualified diploid numerical profile; no rescaling performed");
                boolean nonzero = Arrays.stream(collapsed).anyMatch(v -> v != 0);
                if (nonzero) {
                    // Main.cpp keeps pre-cleanup MAF for its final collapsed MAC.
                    // It nevertheless runs imputeGenoAndFlip on the collapsed vector
                    // before case/control counts. Preserve both source quantities.
                    double collapsedMac = Math.min(collapsedFrequency, 1 - collapsedFrequency) * 2 * samples;
                    boolean flip = collapsedFrequency > .5;
                    boolean cleanup = settings.zeroCutoff() > 0 && collapsedMac <= settings.zeroMac();
                    total += collapsedMac;
                    for (int i = 0; i < samples; i++) {
                        boolean originallyNonzero = collapsed[i] != 0;
                        double value = flip ? 2 - collapsed[i] : collapsed[i];
                        if (cleanup && value <= settings.zeroCutoff()) value = 0;
                        if (originallyNonzero) burdenCount += customized ? unweighted[i] : value;
                        if (binary != null) { if (binary[i] == 1) cases += value; else controls += value; }
                    }
                }
                double burdenFrequency = burdenCount / (2 * samples);
                double selection = burdenFrequency > 1 ? samples
                        : Math.min(burdenFrequency, 1 - burdenFrequency) * 2 * samples;
                String omission = rare.isEmpty() && !nonzero ? "empty-or-zero-collapsed-mask" : "";
                output.add(new Mask(annotation, maxMaf, rare, ultra, total,
                        binary == null ? Double.NaN : cases, binary == null ? Double.NaN : controls,
                        selection, nonzero, omission));
            }
        }
        return List.copyOf(output);
    }

    /** Original Armadillo arrayops::accumulate uses even/odd accumulators. */
    private static double accumulate(double[] values) {
        double even = 0, odd = 0;
        for (int i = 0; i < values.length; i++) if ((i & 1) == 0) even += values[i]; else odd += values[i];
        return even + odd;
    }

    private static void finite(double value, double min, double max, String name) {
        if (!Double.isFinite(value) || value < min || value > max)
            throw new IllegalArgumentException("Invalid original gene " + name);
    }
}

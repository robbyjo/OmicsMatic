/*
 * Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later
 */
package org.jlinalg.genetics;

/** Exact biallelic autosomal HWE test for hard additive calls. */
public final class HardyWeinberg {
    private HardyWeinberg() { }

    public static Result calculate(double[] dosage, int[] groups, int selectedGroup) {
        int homRef = 0;
        int heterozygous = 0;
        int homAlt = 0;
        for (int index = 0; index < dosage.length; index++) {
            if (groups != null && selectedGroup >= 0
                    && groups[index] != selectedGroup) continue;
            double value = dosage[index];
            if (!Double.isFinite(value)) continue;
            long call = Math.round(value);
            if (Math.abs(value - call) > 1e-8 || call < 0 || call > 2)
                return new Result(Double.NaN, 0, "non-hard-call");
            if (call == 0) homRef++;
            else if (call == 1) heterozygous++;
            else homAlt++;
        }
        int samples = homRef + heterozygous + homAlt;
        if (samples == 0) return new Result(Double.NaN, 0, "no-calls");
        return new Result(exact(homRef, heterozygous, homAlt, false),
            samples, "exact-hard-calls");
    }

    /** Probability-ordering exact test retaining the strict floating-point comparison in SNPHWE. */
    public static double exactStrict(int hom0, int heterozygotes, int hom1) {
        if (hom0 < 0 || heterozygotes < 0 || hom1 < 0) throw new IllegalArgumentException("Negative genotype count");
        if (hom0 == 0 && hom1 == 0 && heterozygotes == 0) return Double.NaN;
        return exact(hom0, heterozygotes, hom1, true);
    }

    private static double exact(int firstHomozygotes, int heterozygotes,
            int secondHomozygotes, boolean strict) {
        int rareHomozygotes = Math.min(firstHomozygotes, secondHomozygotes);
        int rareCopies = 2 * rareHomozygotes + heterozygotes;
        int genotypes = firstHomozygotes + heterozygotes + secondHomozygotes;
        double[] probabilities = new double[rareCopies + 1];
        int midpoint = (int) ((long) rareCopies * (2L * genotypes - rareCopies)
            / (2L * genotypes));
        if ((midpoint & 1) != (rareCopies & 1)) midpoint++;
        int heterozygote = midpoint;
        int rare = (rareCopies - midpoint) / 2;
        int common = genotypes - heterozygote - rare;
        probabilities[midpoint] = 1.0;
        double sum = 1.0;
        while (heterozygote > 1) {
            double value = probabilities[heterozygote]
                * heterozygote * (heterozygote - 1.0)
                / (4.0 * (rare + 1.0) * (common + 1.0));
            probabilities[heterozygote - 2] = value;
            sum += value;
            heterozygote -= 2;
            rare++;
            common++;
        }
        heterozygote = midpoint;
        rare = (rareCopies - midpoint) / 2;
        common = genotypes - heterozygote - rare;
        while (heterozygote <= rareCopies - 2) {
            double value = probabilities[heterozygote]
                * 4.0 * rare * common
                / ((heterozygote + 2.0) * (heterozygote + 1.0));
            probabilities[heterozygote + 2] = value;
            sum += value;
            heterozygote += 2;
            rare--;
            common--;
        }
        if (strict) {
            double tail = 0;
            for (double mass : probabilities) {
                if (mass <= probabilities[heterozygotes]) tail += mass / sum;
            }
            return Math.min(1.0, tail);
        }
        for (int index = 0; index < probabilities.length; index++)
            probabilities[index] /= sum;
        double observed = probabilities[heterozygotes];
        double p = 0.0;
        for (double probability : probabilities)
            if (probability <= observed * (1 + 1e-12)) p += probability;
        return Math.min(1.0, p);
    }

    public record Result(double pValue, int samples, String method) { }
}

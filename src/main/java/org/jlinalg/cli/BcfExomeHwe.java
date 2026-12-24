/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/**
 * Conditional autosomal HWE for biallelic complete diploid GT counts.
 * Follows BCFtools 1.10.2 plugins/fill-tags.c (calc_hwe), Wigginton et al.
 * 2005, PMID 15789306. Reuse one instance per serial stream or worker.
 */
final class BcfExomeHwe {
    // Only one parity of heterozygote counts is possible, so store slot h / 2.
    private double[] mass = new double[16];

    double test(int homRef, int het, int homAlt) {
        if (homRef < 0 || het < 0 || homAlt < 0)
            throw new IllegalArgumentException("Negative diploid genotype count");
        long copies = 2L * ((long) homRef + het + homAlt);
        if (copies > Integer.MAX_VALUE)
            throw new IllegalArgumentException("Allele count exceeds the BCFtools 1.10.2 range");
        int rare = 2 * Math.min(homRef, homAlt) + het;
        // The plugin sets HWE to 1 even at all-missing sites. Evaluate missingness separately.
        if (rare < 2) return 1.0;

        int common = (int) copies - rare;
        int center = (int) ((double) rare * common / copies);
        center += (rare ^ center) & 1;
        int lo = center / 2, hi = lo;
        if (mass.length <= rare / 2)
            mass = new double[Math.max(rare / 2 + 1, mass.length + mass.length / 2)];
        mass[lo] = 1.0;
        double total = 1.0;

        // Evaluate the two recurrences in release order, stopping once the
        // remaining tail is identically zero in double arithmetic.
        for (int h = center; h >= 2; h -= 2) {
            double weight = mass[lo] * h * (h - 1.0)
                    / (4.0 * ((rare - h) / 2 + 1.0) * ((common - h) / 2 + 1.0));
            if (weight == 0) break;
            mass[--lo] = weight;
            total += weight;
        }
        for (int h = center; h < rare; h += 2) {
            double weight = mass[hi] * 4.0 * ((rare - h) / 2) * ((common - h) / 2)
                    / ((h + 2.0) * (h + 1.0));
            if (weight == 0) break;
            mass[++hi] = weight;
            total += weight;
        }
        int observed = het / 2;
        if (observed < lo || observed > hi) return 0.0;
        // Compare normalized masses without a tolerance, then round once to INFO/Float.
        double boundary = mass[observed] / total;
        double p = 0;
        for (int i = lo; i <= hi; i++) {
            double value = mass[i] / total;
            if (value <= boundary) p += value;
        }
        return (float) Math.min(1.0, p);
    }
}

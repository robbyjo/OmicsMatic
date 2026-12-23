/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.Set;

/** REGENIE step-2 coding of PLINK hard calls and imputed BGEN dosages on human chromosome X. */
public final class RegenieX {
    public enum Region { PAR1, NONPAR, PAR2, LEGACY_X }
    public static final Set<String> PROFILES = Set.of("2.2.4", "3.1.1", "3.2.2", "3.2.5", "4.1.3");

    private RegenieX() {}

    /** One-based BIM coordinates. The non-PAR endpoints are inclusive. */
    public static Region region(String build, int position) {
        if (position < 1) throw new IllegalArgumentException("Require positive chromosome X positions");
        return switch (build) {
            case "b37" -> position < 2699521 ? Region.PAR1 : position > 154931043 ? Region.PAR2 : Region.NONPAR;
            case "b38" -> position < 2781480 ? Region.PAR1 : position > 155701382 ? Region.PAR2 : Region.NONPAR;
            default -> throw new IllegalArgumentException("Specify --genome-build b37 or b38 for chromosome X");
        };
    }

    /** Allele counts use ploidy even when regression retains compensated male dosages. */
    public record Counts(Region region, int observed, int males, int maleHeterozygotes, long alleleNumber,
                         double alleleCount, double mac, double frequency, double meanDosage) {}

    /**
     * Update a caller-owned buffer of oriented 0/1/2 dosages in place. Missing calls remain NaN.
     * Sex codes are PLINK FAM 1 male, 2 female, 0 unknown. Unknown is treated as diploid.
     * The two older profiles account for male ploidy over the entire chromosome.
     */
    public static Counts code(String build, int position, String profile, boolean skipCompensation,
                              byte[] sex, double[] dosage) {
        return code(build, position, profile, skipCompensation, sex, dosage, true);
    }

    /** BGEN input is an expected count. A dosage of one does not establish heterozygosity. */
    public static Counts expected(String build, int position, String profile, boolean skipCompensation,
                                  byte[] sex, double[] dosage) {
        return code(build, position, profile, skipCompensation, sex, dosage, false);
    }

    private static Counts code(String build, int position, String profile, boolean skipCompensation,
                               byte[] sex, double[] dosage, boolean hardCalls) {
        if (build == null) throw new IllegalArgumentException("Specify --genome-build b37 or b38 for chromosome X");
        if (!PROFILES.contains(profile) || skipCompensation && !"4.1.3".equals(profile))
            throw new IllegalArgumentException("Check --x-profile. Only 4.1.3 supports --skip-dosage-comp true");
        if (sex.length != dosage.length) throw new IllegalArgumentException("Expected matched FAM sex and dosage vectors");
        Region region = region(build, position);
        if (profile.equals("2.2.4") || profile.equals("3.1.1")) region = Region.LEGACY_X;
        boolean haploid = region == Region.NONPAR || region == Region.LEGACY_X;
        int called = 0, males = 0, het = 0;
        double ac = 0, sum = 0;
        for (int i = 0; i < dosage.length; i++) {
            if (sex[i] < 0 || sex[i] > 2)
                throw new IllegalArgumentException("Check FAM sex for chromosome X. Require 0, 1 or 2");
            double g = dosage[i];
            if (Double.isNaN(g)) continue;
            if (!Double.isFinite(g) || g < 0 || g > 2)
                throw new IllegalArgumentException("Expected diploid-coded genotype dosage in [0,2]");
            if (hardCalls && g != 0 && g != 1 && g != 2)
                throw new IllegalArgumentException("Expected diploid-coded BED calls on chromosome X");
            called++;
            boolean male = sex[i] == 1;
            if (male) males++;
            if (male && haploid) {
                if (hardCalls && g == 1) het++;
                ac += g / 2;
                if (skipCompensation) dosage[i] = g / 2;
            } else ac += g;
            sum += dosage[i];
        }
        long an = 2L * called - (haploid ? males : 0);
        double frequency = called == 0 ? Double.NaN : sum / (skipCompensation ? an : 2.0 * called);
        return new Counts(region, called, males, het, an, ac, Math.min(ac, an - ac), frequency,
                called == 0 ? Double.NaN : sum / called);
    }
}

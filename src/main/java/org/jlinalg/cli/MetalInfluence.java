/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.MetalPooling.*;

/** Compare refitted primary results in the full analysis's canonical allele orientation. */
final class MetalInfluence {
    private MetalInfluence() {}

    private static final String[] HEADER = ("MarkerName status Allele1 Allele2 full_cohorts retained_cohorts "
            + "full_effect retained_effect delta_effect full_z retained_z delta_z "
            + "full_log10P retained_log10P delta_log10P full_Q retained_Q full_I2 retained_I2 sign_change").split(" ");

    record Counts(int retained, int omitted, int reversals, int complements) {}

    // Keep only the full fit's sufficient report fields between refits.
    private record Estimate(String id, String alleles, boolean complement, int cohorts,
                            double effect, double z, double logP, double q, double i2) {
        static Estimate of(Marker m) throws IOException {
            double z = m.pooledZ(), q = m.correctedQ();
            int df = m.cohorts() - 1;
            return new Estimate(m.id, m.alleles, m.complement, m.cohorts(), m.estimate(),
                    z, log10P(z), q, df > 0 && q > df ? 100 * ((q - df) / q) : 0);
        }

        String allele(int index) {
            if (alleles.isEmpty()) return NA;
            char base = alleles.charAt(index);
            return String.valueOf(complement ? other(base) : base);
        }
    }

    static final class Baseline {
        private final Map<String,Estimate> full = new LinkedHashMap<>();
        private final boolean stderr;

        Baseline(Map<String,Marker> markers, boolean stderr) throws IOException {
            this.stderr = stderr;
            for (var e : markers.entrySet()) full.put(e.getKey(), Estimate.of(e.getValue()));
        }

        Counts compare(Map<String,Marker> panel, Path dir) throws IOException {
            int retained = 0, reversals = 0, complements = 0;
            try (var table = VariantScoreAnalysis.output(dir, "comparison.tsv", HEADER)) {
                for (var e : full.entrySet()) {
                    Estimate a = e.getValue();
                    Marker marker = panel.get(e.getKey());
                    if (marker == null) {
                        table.printRecord(a.id, "OMITTED_ONLY", a.allele(0), a.allele(1), a.cohorts, 0,
                                stderr ? a.effect : NA, NA, NA, a.z, NA, NA, a.logP, NA, NA,
                                a.q, NA, a.i2, NA, NA);
                        continue;
                    }
                    Estimate b = Estimate.of(marker);
                    if (!a.id.equals(b.id) || !a.alleles.equals(b.alleles) || b.cohorts > a.cohorts)
                        throw new IOException("Inconsistent marker or allele orientation for " + a.id);
                    boolean flip = a.z < 0 && b.z > 0 || a.z > 0 && b.z < 0;
                    if (flip) reversals++;
                    if (b.complement != a.complement) complements++;
                    retained++;
                    table.printRecord(a.id, "RETAINED", a.allele(0), a.allele(1), a.cohorts, b.cohorts,
                            stderr ? a.effect : NA, stderr ? b.effect : NA,
                            stderr ? finite(b.effect - a.effect, "effect difference") : NA,
                            a.z, b.z, finite(b.z - a.z, "Z difference"), a.logP, b.logP,
                            finite(b.logP - a.logP, "log10 P difference"), a.q, b.q, a.i2, b.i2, flip);
                }
            }
            if (retained != panel.size()) throw new IOException("Unexpected new markers in the restricted fit");
            return new Counts(retained, full.size() - retained, reversals, complements);
        }
    }
}

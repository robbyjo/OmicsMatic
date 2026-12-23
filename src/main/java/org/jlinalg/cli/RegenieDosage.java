/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.jlinalg.genetics.RegenieX;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** Summarize the analyzed samples before imputation or regression mutates the marker vector. */
final class RegenieDosage {
    private RegenieDosage() {}

    static TableWriter open(Path dir, boolean binary) throws IOException {
        var header = new ArrayList<>(List.of("CHROM", "GENPOS", "ID", "BITS", "N_OBSERVED", "AN", "AC",
                "MAC", "A1FREQ", "MEAN_DOSAGE", "POSTERIOR_VARIANCE_SUM", "INFO"));
        if (binary) header.addAll(List.of("N_CASES", "N_CONTROLS", "A1FREQ_CASES", "A1FREQ_CONTROLS"));
        return VariantScoreAnalysis.output(dir, "dosages.tsv", header.toArray(String[]::new));
    }

    static int chromosome(String raw) throws IOException {
        String s = raw.startsWith("chr") ? raw.substring(3) : raw;
        if (s.equals("X")) return 23;
        if (s.matches("0?[1-9]|1[0-9]|2[0-3]")) return Integer.parseInt(s);
        throw new IOException("BGEN requires chromosome 1-22 or X. Check " + raw);
    }

    static Object field(double v) { return Double.isNaN(v) ? "NA" : v; }

    // The posterior variance is always on the original diploid scale. In particular
    // upstream keeps 2*n here even when male dosage compensation is disabled.
    static double info(int n, double frequency, double variance) throws IOException {
        if (n == 0) return Double.NaN;
        if (!(frequency >= 0 && frequency <= 1) || !Double.isFinite(variance))
            throw new IOException("Check BGEN dosage frequency and posterior variance");
        if (frequency == 0 || frequency == 1) return 1;
        return 1 - variance / (2.0 * n * frequency * (1 - frequency));
    }

    static double audit(TableWriter output, int chr, RegenieBgen.Marker marker, String id, int observed,
                        double ac, double mac, double frequency, double mean, RegenieX.Counts counts,
                        boolean skip, RegenieQtData data, double[] g, double[] variance,
                        boolean binary) throws IOException {
        boolean hemizygous = skip && counts != null && (counts.region() == RegenieX.Region.NONPAR
                || counts.region() == RegenieX.Region.LEGACY_X);
        double uncertainty = 0, caseSum = 0, controlSum = 0;
        int cases = 0;
        long caseAN = 0, controlAN = 0;
        for (int i = 0; i < g.length; i++) {
            if (Double.isNaN(g[i])) continue;
            uncertainty += variance[i];
            if (!binary) continue;
            int copies = hemizygous && data.sex()[i] == 1 ? 1 : 2;
            if (data.y()[i] == 1) {
                cases++;
                caseSum += g[i];
                caseAN += copies;
            } else {
                controlSum += g[i];
                controlAN += copies;
            }
        }
        double info = info(observed, frequency, uncertainty);
        var row = new ArrayList<>(List.<Object>of(chr, marker.position(), id, marker.bits(),
                observed, counts == null ? 2L * observed : counts.alleleNumber(),
                counts == null ? ac : counts.alleleCount(), mac, field(frequency), field(mean), uncertainty, field(info)));
        if (binary) row.addAll(List.of(cases, observed - cases, field(caseSum / caseAN), field(controlSum / controlAN)));
        output.printRecord(row.toArray());
        return info;
    }
}

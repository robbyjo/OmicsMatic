/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset.Sample;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Stream the upper triangle in FAM order, without a quadratic result buffer. */
final class PlinkGenomeReport {
    private final PlinkGenomePanel panel;
    private final PlinkGenome.Options options;
    private final List<Sample> samples;
    private long unresolved, outside, outOfRange, flagged, written, noPpc, noRatio;

    PlinkGenomeReport(PlinkGenomePanel panel, PlinkGenome.Options options, List<Sample> samples) {
        this.panel = panel;
        this.options = options;
        this.samples = samples;
    }

    void write(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        int n = samples.size();
        long total = (long)n * (n - 1) / 2;
        long start = total * (options.part() - 1) / options.parts();
        long end = total * options.part() / options.parts();
        manifest.put("total_pairs", total);
        manifest.put("first_pair_zero_based", start);
        manifest.put("end_pair_exclusive", end);
        manifest.put("mode", options.mode().name());
        manifest.put("include_nonfounders_in_frequencies", options.nonfounders());
        manifest.put("ppc_gap_bp", options.gap());
        long row = 0;
        try (var table = output(dir, "pairs.tsv", "FID1", "IID1", "FID2", "IID2", "N", "IBS0", "IBS1", "IBS2",
                "Z0", "Z1", "Z2", "PI_HAT", "DST", "PPC", "RATIO", "HOMHOM", "HETHET", "STATUS", "FLAG")) {
            for (int i = 0; i < n - 1 && row < end; i++) {
                int from = (int)Math.min(n, i + 1L + Math.max(0L, start - row));
                int until = (int)Math.min(n, i + 1L + end - row);
                for (int j = from; j < until; j++) emit(i, j, table);
                row += n - 1 - i;
            }
        }
        manifest.put("pairs_scanned", end - start);
        manifest.put("pairs_unresolved", unresolved);
        manifest.put("pairs_outside_bounds", outside);
        manifest.put("pairs_flagged_in_bounds", flagged);
        manifest.put("pairs_written", written);
        manifest.put("pairs_written_without_ppc", noPpc);
        manifest.put("pairs_written_without_ratio", noRatio);
        if (options.parts() > 1) warnings.add("Part " + options.part() + " of " + options.parts()
                + ". Check matching inputs and settings and combine all parts in order.");
        if (unresolved == end - start && options.parts() == 1)
            throw new Unavailable("No estimable pairs. Check genotype overlap and frequency markers");
        if (unresolved > 0) warnings.add(unresolved + " pairs have no estimate. Check jointly called sites "
                + "and numerical validity. UNRESOLVED rows bypass filters and must never be treated as unrelated.");
        if (outOfRange > 0) warnings.add(outOfRange + " unbounded estimates are outside [0,1]. "
                + "Do not interpret them as probabilities. Review the frequency cohort and marker set.");
        if (noPpc > 0 || noRatio > 0) warnings.add("Among reported pairs, " + noPpc + " had no PPC events and "
                + noRatio + " had no thinned opposite homozygotes. Leave undefined PPC and RATIO as NA.");
        if (written == 0) warnings.add("No pairs met the report filters. Review the bounds and threshold.");
    }

    private void emit(int i, int j, TableWriter out) throws IOException {
        var count = panel.counts(i, j);
        int n = count.n();
        var z = panel.moments.estimate(n, count.zero(), count.one(), options.mode());
        String flag = "NA";
        if (z == null) {
            unresolved++;
        } else {
            if (z.pi() < 0 || z.pi() > 1) outOfRange++;
            if (z.pi() < options.min() || z.pi() > options.max()) { outside++; return; }
            if (options.cutoff() != null) {
                boolean pass = options.flag(z.pi());
                if (pass) flagged++;
                else if (options.flaggedOnly()) return;
                flag = pass ? "yes" : "no";
            }
        }
        var ppc = panel.thin(i, j);
        int hom = ppc.opposite(), het = ppc.sharedHet();
        if (hom == 0) noRatio++;
        if (hom + het == 0) noPpc++;
        Sample a = samples.get(i), b = samples.get(j);
        out.printRecord(a.familyId(), a.individualId(), b.familyId(), b.individualId(),
                n, count.zero(), count.one(), count.two(),
                z == null ? "NA" : z.z0(), z == null ? "NA" : z.z1(),
                z == null ? "NA" : z.z2(), z == null ? "NA" : z.pi(),
                n == 0 ? "NA" : 1 - (count.one() + 2 * count.zero()) / (2.0 * n),
                hom + het == 0 ? "NA" : PlinkGenomeIbd.ppc(hom, het),
                hom == 0 ? "NA" : (double)het / hom, hom, het, z == null ? "UNRESOLVED" : "OK", flag);
        written++;
    }
}

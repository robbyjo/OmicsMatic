/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/** A separate variant filter before the LD windows are constructed. */
record PruneMaf(BigDecimal cutoff, boolean strict, boolean plink1) {
    private static final double SMALL_EPSILON = 0x1.0p-44;

    static PruneMaf parse(Map<String,String> options) {
        boolean strict = options.containsKey("maf-gt");
        if (!strict && !options.containsKey("maf")) return null;
        if (strict && (options.containsKey("maf") || !"native".equals(options.get("engine"))))
            throw new IllegalArgumentException("Choose --maf, or --maf-gt alone with --engine native");
        boolean plink1 = "plink1".equals(options.get("engine"));
        String value = options.get(strict ? "maf-gt" : "maf");
        if (value.length() > 64 || !value.matches("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?"))
            throw new IllegalArgumentException("Supply a finite decimal minor allele frequency from 0 through 0.5");
        BigDecimal cutoff = new BigDecimal(value);
        int half = cutoff.compareTo(BigDecimal.valueOf(.5));
        if (half > 0 || (strict && half == 0) || (cutoff.doubleValue() == 0 && (plink1 || cutoff.signum() != 0)))
            throw new IllegalArgumentException("Require MAF from 0 through 0.5. PLINK 1 requires >0 and --maf-gt requires <0.5");
        return new PruneMaf(cutoff, strict, plink1);
    }

    BufferedWriter open(Path directory, Map<String,Object> manifest) throws IOException {
        manifest.put("maf_minimum", cutoff.toString());
        manifest.put("maf_rule", strict ? "strictly greater, exact counts" : "PLINK inclusive");
        var writer = Files.newBufferedWriter(directory.resolve("maf.tsv"));
        try {
            writer.write("SNP\tcalled\tminor_count\tmaf\tfilter_frequency\tdecision\n");
            return writer;
        } catch (IOException ex) {
            writer.close();
            throw ex;
        }
    }

    boolean passes(BufferedWriter writer, String id, int called, long allele2) throws IOException {
        long total = 2L * called, minor = Math.min(allele2, total - allele2);
        double maf = (double) minor / total;
        // PLINK 2 plink2_filter.cc ComputeAlleleFreqs / GetTypedFreq / EnforceFreqConstraints.
        // BIM A2 is REF. Taking the complement before comparison matters at rare cutoffs.
        double ref = plink1 ? (double) allele2 / total : allele2 * (1.0 / total);
        double frequency = called == 0 ? .5 : Math.min(ref, 1.0 - ref);
        boolean pass = strict
                ? called > 0 && BigDecimal.valueOf(minor).compareTo(cutoff.multiply(BigDecimal.valueOf(total))) > 0
                : frequency >= cutoff.doubleValue() * (1.0 - SMALL_EPSILON);
        String status = called == 0 ? (pass ? "PASS_UNOBSERVED" : "UNOBSERVED")
                : pass ? "PASS" : strict ? "AT_OR_BELOW_MAF" : "BELOW_MAF";
        writer.write(id + "\t" + called + "\t" + (called == 0 ? "NA" : minor) + "\t"
                + (called == 0 ? "NA" : maf) + "\t" + (strict ? "NA" : frequency) + "\t" + status + "\n");
        return pass;
    }

    void report(int before, int after, int uncalled, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        manifest.put("maf_excluded", before - after);
        manifest.put("maf_unobserved", uncalled);
        manifest.put("markers_entering_ld", after);
        if (after == 0)
            throw new IOException("No markers pass the frequency filter. Check founder selection, allele counts and cutoff");
        warnings.add("Check maf.tsv. Filtered " + (before - after) + " of " + before
                + " selected markers before LD. Neither prune list includes frequency exclusions.");
        if (uncalled > 0) warnings.add("WARNING. " + uncalled + " markers have no observed founder calls. "
                + (strict ? "Excluded them from the strict comparison."
                : "PLINK uses 0.5 for filtering only. Review these rows before using any isolated markers."));
    }

    List<PlinkLdInputs.Marker> select(PlinkLdInputs input, Path dir, Map<String,Object> manifest,
                                     List<String> warnings) throws IOException {
        var selected = new ArrayList<PlinkLdInputs.Marker>();
        int uncalled = 0;
        try (var audit = open(dir, manifest)) {
            for (var marker : input.markers()) {
                if (marker.bp() <= 0) throw new IOException("Check BIM position for " + marker.id());
                var f = input.encoded(marker).frequencies();
                if (f.called() == 0) uncalled++;
                if (passes(audit, marker.id(), f.called(), f.allele2Count())) selected.add(marker);
            }
        }
        report(input.markers().size(), selected.size(), uncalled, manifest, warnings);
        return selected;
    }
}

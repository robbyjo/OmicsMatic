/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

/** Streaming summaries of validated haploid/diploid GT fields in merged sample order. */
final class BcfMergeMetrics {
    private static final int SNV = 1, INDEL = 2;
    private static final class Counts {
        long diploid, heterozygous, haploid, partial, missing;
    }

    private final List<String> samples;
    private final Counts[] counts;
    private long sites, snv, indel, mixed, referenceOnly, noCalls, withPartial, withMissing;

    BcfMergeMetrics(List<String> samples) {
        this.samples = List.copyOf(samples);
        counts = new Counts[samples.size()];
        for (int i = 0; i < counts.length; i++) counts[i] = new Counts();
    }

    void add(String ref, List<String> alts, List<String> genotypes) {
        if (genotypes.size() != counts.length)
            throw new IllegalArgumentException("Expected one genotype per merged sample");
        int observed = 0;
        boolean anyCall = false, partial = false, missing = false;
        int sample = 0;
        for (String gt : genotypes) {
            Counts c = counts[sample++];
            int sep = gt.indexOf('/');
            if (sep < 0) sep = gt.indexOf('|');
            int a = allele(gt, 0, sep < 0 ? gt.length() : sep);
            int b = sep < 0 ? -1 : allele(gt, sep + 1, gt.length());
            if (a < 0 && b < 0) {
                missing = true;
                c.missing++;
                continue;
            }

            // A partial call can establish a nonreference site but not heterozygosity.
            anyCall = true;
            if (a > 0) observed |= variantClass(ref, alts.get(a - 1));
            if (b > 0) observed |= variantClass(ref, alts.get(b - 1));
            if (sep < 0) {
                c.haploid++;
            } else if (a < 0 || b < 0) {
                partial = true;
                c.partial++;
            } else {
                c.diploid++;
                if (a != b) c.heterozygous++;
            }
        }

        sites++;
        if (partial) withPartial++;
        if (missing) withMissing++;
        if (!anyCall) noCalls++;
        else if (observed == 0) referenceOnly++;
        else if (observed == SNV) snv++;
        else if (observed == INDEL) indel++;
        else mixed++;
    }

    private static int allele(String gt, int start, int end) {
        return gt.charAt(start) == '.' ? -1 : Integer.parseInt(gt, start, end, 10);
    }

    private static int variantClass(String ref, String alt) {
        // The merge accepts only SNVs and simple indels. Padding preserves length differences.
        return ref.length() == alt.length() ? SNV : INDEL;
    }

    void write(Path dir) throws IOException {
        try (var w = Files.newBufferedWriter(dir.resolve("heterozygosity.tsv"))) {
            w.write("sample\tcalled_diploid\theterozygous\theterozygosity\tcalled_haploid\tpartial\tmissing\n");
            for (int i = 0; i < counts.length; i++) {
                Counts c = counts[i];
                String fraction = c.diploid == 0 ? "NA" : Double.toString((double)c.heterozygous / c.diploid);
                w.write(samples.get(i) + "\t" + c.diploid + "\t" + c.heterozygous + "\t" + fraction
                        + "\t" + c.haploid + "\t" + c.partial + "\t" + c.missing + "\n");
            }
        }
        Files.writeString(dir.resolve("variant-counts.tsv"),
                "sites\tobserved_nonref\tsnv\tindel\tmixed\treference_only\tno_called_alleles\tsites_with_partial\tsites_with_missing\n"
                + sites + "\t" + (snv + indel + mixed) + "\t" + snv + "\t" + indel + "\t" + mixed
                + "\t" + referenceOnly + "\t" + noCalls + "\t" + withPartial + "\t" + withMissing + "\n");
    }
}

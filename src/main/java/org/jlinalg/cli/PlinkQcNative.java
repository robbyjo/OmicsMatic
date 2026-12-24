/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.Map;
import java.util.Set;

import org.jlinalg.cli.PlinkQcInputs.Id;
import org.jlinalg.cli.PlinkQcInputs.Variant;
import org.jlinalg.cli.PlinkQcReports.Frequency;
import org.jlinalg.cli.PlinkQcReports.Hwe;
import org.jlinalg.cli.PlinkQcReports.Missing;

/** Streaming QC of an admitted SNP-major BED snapshot. Every mask uses staged identities. */
final class PlinkQcNative {
    record SampleStats(Map<Id,Missing> counts, Map<Id,String> failures) {}
    record VariantStats(Map<String,Missing> missing, Map<String,Frequency> frequency, Map<String,Hwe> hwe,
                        Set<String> passMissing, Set<String> passFrequency, Set<String> passHwe) {}

    private final PlinkQcInputs.Prepared input;
    private final PlinkQcPipeline.Settings settings;
    private final Path directory, output;
    private final Double chromosomeLimit;
    private final long start = System.nanoTime();

    PlinkQcNative(PlinkQcInputs.Prepared input, PlinkQcPipeline.Settings settings,
                  Path directory, Path output, Double chromosomeLimit) {
        this.input = input;
        this.settings = settings;
        this.directory = directory;
        this.output = output;
        this.chromosomeLimit = chromosomeLimit;
    }

    private void checkTime() throws IOException {
        if (System.nanoTime() - start >= settings.timeout() * 1_000_000_000L)
            throw new IOException("Native QC exceeded --timeout-seconds. Review the panel size or increase the limit.");
    }

    void reportLimit(String name) throws IOException {
        if (Files.size(output.resolve(name)) > settings.reportBytes())
            throw new IOException(name + " exceeds --maximum-report-mib");
    }

    private int[] indices(Set<Id> people) {
        return people.stream().mapToInt(id -> input.samples().get(id).ordinal()).toArray();
    }

    private static int call(byte[] row, int index) {
        return (row[index >>> 2] >>> (2 * (index & 3))) & 3;
    }

    @FunctionalInterface
    private interface RowReader {
        void visit(Variant variant, byte[] row) throws IOException;
    }

    private void scan(Set<String> variants, RowReader reader) throws IOException {
        byte[] row = new byte[(int)((input.samples().size() + 3L) / 4)];
        try (var bed = new BufferedInputStream(Files.newInputStream(directory.resolve("input.bed")))) {
            if (bed.read() != 0x6c || bed.read() != 0x1b || bed.read() != 1)
                throw new IOException("Expected SNP-major BED snapshot");
            int ordinal = 0;
            for (var variant : input.variants().values()) {
                checkTime();
                if (ordinal++ != variant.ordinal() || bed.readNBytes(row, 0, row.length) != row.length)
                    throw new IOException("BED row order or length differs from BIM");
                if (variants.contains(variant.staged())) reader.visit(variant, row);
            }
            if (bed.read() != -1) throw new IOException("Unexpected trailing bytes in BED");
        }
        checkTime();
    }

    private static final class Chromosome {
        int markers;
        final int[] missing;
        Chromosome(int n) { missing = new int[n]; }
    }

    SampleStats sampleStats(Set<Id> people, Set<String> variants, boolean finalPass) throws IOException {
        int[] selected = indices(people), total = new int[people.size()];
        var chromosomes = new LinkedHashMap<String,Chromosome>();
        scan(variants, (variant, row) -> {
            var block = chromosomeLimit == null ? null :
                    chromosomes.computeIfAbsent(variant.chromosome(), key -> new Chromosome(people.size()));
            if (block != null) block.markers++;
            for (int i = 0; i < selected.length; i++) {
                if (call(row, selected[i]) == 1) {
                    total[i]++;
                    if (block != null) block.missing[i]++;
                }
            }
        });
        var counts = new LinkedHashMap<Id,Missing>();
        var failures = new LinkedHashMap<Id,String>();
        int index = 0;
        for (Id id : people) {
            var count = new Missing(total[index++], variants.size());
            counts.put(id, count);
            if (count.fraction() > settings.mind()) failures.put(id, "SAMPLE_MISSINGNESS");
        }
        if (chromosomeLimit != null) {
            String name = "chromosome-missingness.tsv";
            try (var writer = Files.newBufferedWriter(output.resolve(name),
                    finalPass ? StandardOpenOption.APPEND : StandardOpenOption.CREATE_NEW)) {
                if (!finalPass) writer.write("stage\tchromosome\tfid\tiid\tmissing\topportunities\tfailed\n");
                for (var entry : chromosomes.entrySet()) {
                    var block = entry.getValue();
                    index = 0;
                    for (Id id : people) {
                        int missing = block.missing[index++];
                        boolean failed = missing / (double)block.markers > chromosomeLimit;
                        var original = input.samples().get(id).original();
                        writer.write((finalPass ? "final" : "decision") + "\t" + entry.getKey() + "\t"
                                + original.fid() + "\t" + original.iid() + "\t" + missing + "\t"
                                + block.markers + "\t" + failed + "\n");
                        if (failed) failures.merge(id, "CHROMOSOME_MISSINGNESS",
                                (prior, reason) -> prior.equals("SAMPLE_MISSINGNESS") ? prior + ";" + reason : prior);
                    }
                    writer.flush();
                    reportLimit(name);
                    checkTime();
                }
            }
        }
        return new SampleStats(counts, failures);
    }

    VariantStats variantStats(Set<Id> people, Set<String> variants, Set<Id> frequency, Set<Id> hardy,
                              boolean finalPass) throws IOException {
        var data = new VariantStats(new LinkedHashMap<>(), new LinkedHashMap<>(), new LinkedHashMap<>(),
                new LinkedHashSet<>(), new LinkedHashSet<>(), new LinkedHashSet<>());
        int[] selected = indices(people), reference = indices(frequency), test = indices(hardy);
        String name = "hwe-native.tsv";
        try (var writer = hardy.isEmpty() ? null : Files.newBufferedWriter(output.resolve(name),
                finalPass ? StandardOpenOption.APPEND : StandardOpenOption.CREATE_NEW)) {
            if (writer != null && !finalPass)
                writer.write("stage\tvariant\thom_a1\thet\thom_a2\tp\tlog_p\tlog_threshold\texcess_het\n");
            scan(variants, (variant, row) -> {
                String id = variant.staged();
                int nMissing = 0;
                for (int index : selected) if (call(row, index) == 1) nMissing++;
                var missing = new Missing(nMissing, selected.length);
                data.missing().put(id, missing);
                if (missing.fraction() <= settings.geno()) data.passMissing().add(id);
                else if (!finalPass) return;

                long ac = 0, an = 0;
                for (int index : reference) {
                    int code = call(row, index);
                    if (code == 1) continue;
                    ac += code == 0 ? 2 : code == 2 ? 1 : 0;
                    an += 2;
                }
                var freq = new Frequency(variant.a1(), variant.a2(), ac, an - ac);
                data.frequency().put(id, freq);
                if (freq.minorCount() >= settings.mac() &&
                        (settings.maf() == 0 || freq.minorFrequency() >= settings.maf())) data.passFrequency().add(id);
                else if (!finalPass) return;
                if (writer == null) return;

                int aa = 0, ab = 0, bb = 0;
                for (int index : test) {
                    switch (call(row, index)) {
                        case 0 -> aa++;
                        case 2 -> ab++;
                        case 3 -> bb++;
                    }
                }
                var result = PlinkQcHwe.test(aa, ab, bb, settings.hweMode().equals("midp"));
                var hwe = new Hwe(variant.a1(), variant.a2(), aa, ab, bb, Double.toString(result.p()), true);
                data.hwe().put(id, hwe);
                long n = hwe.called(), allele = 2L * aa + ab;
                boolean excess = 2L * n * ab > allele * (2L * n - allele);
                double threshold = Math.log(settings.hweP()) - n * settings.hweK() * Math.log(10);
                boolean passes = settings.hweK() == 0 && result.p() >= Double.MIN_NORMAL
                        ? result.p() >= settings.hweP() : result.logP() >= threshold;
                // Zero calls are routed through the explicit unreportable policy in the pipeline.
                if (n == 0 || (settings.keepFewHet() && !excess) || passes) data.passHwe().add(id);
                writer.write((finalPass ? "final" : "decision") + "\t" + variant.original() + "\t"
                        + aa + "\t" + ab + "\t" + bb + "\t" + result.p() + "\t" + result.logP()
                        + "\t" + threshold + "\t" + excess + "\n");
            });
        }
        if (!hardy.isEmpty()) reportLimit(name);
        return data;
    }

    void export(Set<Id> people, Set<String> variants) throws IOException {
        int[] selected = indices(people);
        byte[] subset = new byte[(int)((selected.length + 3L) / 4)];
        // The common exporter verifies every retained call and restores the original FAM fields.
        try (var fam = Files.newBufferedWriter(directory.resolve("final-genotypes.fam"));
             var bim = Files.newBufferedWriter(directory.resolve("final-genotypes.bim"));
             var bed = new BufferedOutputStream(Files.newOutputStream(directory.resolve("final-genotypes.bed")))) {
            for (var id : people) fam.write(id.fid() + " " + id.iid() + " 0 0 0 -9\n");
            bed.write(new byte[]{0x6c, 0x1b, 1});
            scan(variants, (variant, row) -> {
                bim.write(variant.chromosome() + " " + variant.staged() + " " + variant.cm() + " "
                        + variant.bp() + " " + variant.a1() + " " + variant.a2() + "\n");
                Arrays.fill(subset, (byte)0);
                for (int i = 0; i < selected.length; i++)
                    subset[i >>> 2] |= (byte)(call(row, selected[i]) << (2 * (i & 3)));
                bed.write(subset);
            });
        }
    }
}

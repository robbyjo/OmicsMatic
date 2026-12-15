/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.util.ArrayDeque;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;

/** Windowed nucleotide diversity using the chromosome-copy denominator of VCFtools 0.1.16. */
final class VcftoolsPiWindows {
    private VcftoolsPiWindows() {}

    static final String HELP = """
            vcftools pi-windows --input FILE.vcf[.gz] [--keep SAMPLES.txt] --window BP [--step BP] --out NEW_DIR
              Write windows.tsv with CHROM, BIN_START, BIN_END, N_VARIANTS and PI. Use grouped chromosomes
              and ascending positions. Unspecified GT fields default to diploid missing. Partial calls retain
              observed alleles. Haploid sites are skipped. Fixed sites and unlisted positions contribute
              the full selected chromosome count. Only windows containing polymorphism are written.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "keep", "window", "step", "out"));
            return VariantScoreAnalysis.execute("VCFtools", "pi-windows", opts, out, err, (dir, manifest, warnings) -> {
                var geometry = VcftoolsWindows.fromOptions(opts);
                var input = AnalysisFileSupport.input(opts, "input");
                var keep = opts.containsKey("keep") ? AnalysisFileSupport.input(opts, "keep") : null;
                Set<String> samples = keep == null ? null : VcftoolsCli.readKeep(keep.path());
                try (var in = FollowupSupport.textReader(input.path());
                     var output = Files.newBufferedWriter(dir.resolve("windows.tsv"))) {
                    var stats = analyze(in, output, samples, geometry);
                    manifest.put("selected_individuals", stats.selected);
                    manifest.put("records", stats.records);
                    manifest.put("polymorphic_records", stats.polymorphic);
                    manifest.put("skipped_haploid_sites", stats.haploid);
                    manifest.put("fixed_or_uncalled_records", stats.records - stats.polymorphic - stats.haploid);
                    manifest.put("reported_windows", stats.windows);
                    if (stats.haploid > 0)
                        warnings.add("Skipped " + stats.haploid + " sites with haploid or unspecified-ploidy GT among selected samples. Supply diploid calls where biologically appropriate.");
                    if (stats.polymorphic == 0)
                        warnings.add("No selected diploid site had two observed alleles. The windowed diversity table has its header only.");
                }
                input.check();
                manifest.put("input_sha256", input.sha256());
                if (keep != null) {
                    keep.check();
                    manifest.put("sample_list_sha256", keep.sha256());
                }
                manifest.put("window_bp", geometry.size());
                manifest.put("effective_step_bp", geometry.step());
                manifest.put("step_requested", opts.getOrDefault("step", "omitted"));
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See vcftools pi-windows --help.");
            return 2;
        }
    }

    private static final class Stats {
        final int selected;
        long records, polymorphic, haploid, windows;
        Stats(int selected) { this.selected = selected; }
    }

    private static Stats analyze(BufferedReader in, BufferedWriter out, Set<String> keep, VcftoolsWindows geometry) throws IOException {
        String line;
        do { line = in.readLine(); } while (line != null && line.startsWith("##"));
        if (line == null || !line.startsWith("#CHROM\tPOS\t")) throw new IOException("Supply a VCF with a #CHROM/POS header");
        String[] header = line.split("\t", -1);
        int[] selected = VcftoolsCli.sampleColumns(header, keep);
        long chromosomes = 2L * selected.length;
        long allPairs = chromosomes * (chromosomes - 1);
        if (allPairs > Integer.MAX_VALUE)
            throw new IOException("The original 0.1.16 diploid denominator exceeds its signed integer range. Select at most 23170 samples with --keep");
        var stats = new Stats(selected.length);
        var seen = new HashSet<String>();
        String contig = null;
        int previous = 0;
        var bins = new ActiveWindows(geometry, allPairs, out);
        out.write("CHROM\tBIN_START\tBIN_END\tN_VARIANTS\tPI\n");
        while ((line = in.readLine()) != null) {
            String[] fields = line.split("\t", -1);
            if (fields.length != header.length || fields[0].isBlank())
                throw new IOException("Inconsistent VCF row or empty chromosome at data row " + (stats.records + 1));
            int position = Integer.parseInt(fields[1]);
            if (position < 1) throw new IOException("Supply a positive VCF POS at " + fields[0] + ":" + fields[1]);
            if (!fields[0].equals(contig)) {
                if (contig != null) stats.windows += bins.finish(contig);
                contig = fields[0];
                if (!seen.add(contig)) throw new IOException("Group all records of chromosome " + contig + " together");
                previous = 0;
            }
            if (position < previous) throw new IOException("Sort VCF positions within " + contig + " before window analysis");
            previous = position;
            stats.records++;
            int gt = Arrays.asList(fields[8].split(":", -1)).indexOf("GT");
            // The original reader supplies a diploid missing call when FORMAT has no GT.
            if (gt < 0) continue;
            int alleleCount = fields[4].equals(".") ? 1 : 2 + (int) fields[4].chars().filter(c -> c == ',').count();
            int[] counts = new int[alleleCount];
            int called = countAlleles(fields, selected, gt, counts);
            if (called < 0) {
                stats.haploid++;
                continue;
            }
            long pairs = (long) called * (called - 1);
            long mismatches = pairs;
            for (int n : counts) mismatches -= (long) n * (n - 1);
            if (mismatches != 0) {
                bins.add(contig, position, pairs, mismatches);
                stats.polymorphic++;
            }
        }
        if (contig != null) stats.windows += bins.finish(contig);
        return stats;
    }

    /** Returns -1 when at least one selected sample explicitly has a haploid GT. */
    private static int countAlleles(String[] fields, int[] selected, int gt, int[] counts) throws IOException {
        int called = 0;
        boolean haploid = false;
        for (int col : selected) {
            String sample = fields[col];
            int from = 0;
            for (int key = 0; key < gt; key++) {
                int colon = sample.indexOf(':', from);
                if (colon < 0) { from = -1; break; }
                from = colon + 1;
            }
            // A trailing GT subfield omitted by this sample is also diploid missing.
            if (from < 0) continue;
            int end = sample.indexOf(':', from);
            if (end < 0) end = sample.length();
            int separator = -1;
            for (int i = from; i < end; i++) {
                char c = sample.charAt(i);
                if (c == '/' || c == '|') {
                    if (separator >= 0) throw new IOException("Polyploid GT at " + fields[0] + ":" + fields[1] + ". Supply validated diploid calls or use a ploidy-aware analysis");
                    separator = i;
                }
            }
            if (separator < 0) {
                allele(sample, from, end, counts.length, fields);
                haploid = true;
                continue;
            }
            int first = allele(sample, from, separator, counts.length, fields);
            int second = allele(sample, separator + 1, end, counts.length, fields);
            if (first >= 0) { counts[first]++; called++; }
            if (second >= 0) { counts[second]++; called++; }
        }
        return haploid ? -1 : called;
    }

    private static int allele(String sample, int from, int end, int alleleCount, String[] fields) throws IOException {
        if (end - from == 1 && sample.charAt(from) == '.') return -1;
        if (end > from) {
            try {
                int n = Integer.parseUnsignedInt(sample, from, end, 10);
                if (n >= 0 && n < alleleCount && sample.charAt(from) != '+') return n;
            } catch (NumberFormatException ignored) { }
        }
        throw new IOException("Invalid GT allele at " + fields[0] + ":" + fields[1] + ". Use allele indices from the REF and ALT fields");
    }

    private static final class Counts {
        long sites, pairs, mismatches;
        void update(long siteDelta, long pairDelta, long mismatchDelta) {
            sites = Math.addExact(sites, siteDelta);
            pairs = Math.addExact(pairs, pairDelta);
            mismatches = Math.addExact(mismatches, mismatchDelta);
        }
    }

    private record Expiry(long index, Counts counts) {}

    /** Keep only active polymorphic contributions, dropping them after their last overlapping bin. */
    private static final class ActiveWindows {
        final VcftoolsWindows geometry;
        final long allPairs;
        final BufferedWriter out;
        final Counts active = new Counts();
        final ArrayDeque<Expiry> expirations = new ArrayDeque<>();
        long next, written;
        ActiveWindows(VcftoolsWindows geometry, long allPairs, BufferedWriter out) {
            this.geometry = geometry;
            this.allPairs = allPairs;
            this.out = out;
        }
        void add(String contig, int position, long pairs, long mismatches) throws IOException {
            advance(contig, geometry.firstIndex(position));
            active.update(1, pairs, mismatches);
            long end = geometry.lastIndex(position) + 1;
            if (expirations.isEmpty() || expirations.getLast().index != end) expirations.addLast(new Expiry(end, new Counts()));
            expirations.getLast().counts.update(1, pairs, mismatches);
        }
        private void advance(String contig, long until) throws IOException {
            while (next < until) {
                if (!expirations.isEmpty() && expirations.getFirst().index == next) {
                    Counts removed = expirations.removeFirst().counts;
                    active.update(-removed.sites, -removed.pairs, -removed.mismatches);
                }
                if (active.sites == 0) { next = until; break; }
                long fixed = geometry.size() - active.sites;
                if (fixed < 0) throw new IOException("More polymorphic VCF records than bases in a window on " + contig + ". Combine split variant records at duplicated positions");
                long denominator = Math.addExact(active.pairs, Math.multiplyExact(fixed, allPairs));
                double pi = (double) active.mismatches / denominator;
                out.write(contig + "\t" + geometry.start(next) + "\t" + geometry.end(next) + "\t" + active.sites + "\t" + pi + "\n");
                next++;
                written++;
            }
        }
        long finish(String contig) throws IOException {
            if (!expirations.isEmpty()) advance(contig, expirations.getLast().index);
            long result = written;
            expirations.clear();
            active.update(-active.sites, -active.pairs, -active.mismatches);
            written = 0;
            next = 0;
            return result;
        }
    }
}

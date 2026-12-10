/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** CoverageBin.r and the coverage normalization branch of BiasCalc.r for fixed-width cis contacts. */
final class FitHiChIPCoverage {
    static final String HELP = """
            fit-hichip coverage-bias (--map FILE[::/group] | --interactions JOINED.tsv --chrom-sizes FILE)
              [--peaks MACS2.broadPeak[.gz]] [--resolution 1000] --out NEW
              Use raw counts and unfiltered cis contacts. For .mcool the default group is /resolutions/1000.
              JOINED has a header and seven columns: chrom1 start1 end1 chrom2 start2 end2 count.
              Writes coverage.tsv and coverage-bias.tsv. See docs/literature/fithichip/COVERAGE.md.
            """;
    private static final Set<String> OPTIONS =
            Set.of("map", "interactions", "chrom-sizes", "peaks", "resolution", "out");
    private static final long MAX_EXACT_DOUBLE_INTEGER = (1L << 53) - 1;

    private FitHiChIPCoverage() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && FitHiChIPCli.help(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("fit-hichip", "coverage-bias", opts, out, err,
                    (dir, meta, warnings) -> calculate(opts, dir, meta, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See fit-hichip coverage-bias --help.");
            return 2;
        }
    }

    private static final class Chromosome {
        final long length;
        final int width;
        final int bins;
        final BitSet peaks = new BitSet();
        long[] coverage;
        long contacts;

        Chromosome(long length, int width) throws IOException {
            if (length < 1 || length > Integer.MAX_VALUE) throw new IOException("Chromosome length outside the upstream IRanges range: " + length);
            this.length = length;
            this.width = width;
            bins = Math.toIntExact(1 + (length - 1) / width);
        }

        long start(int bin) { return (long) bin * width; }
        long end(int bin) { return Math.min(start(bin) + width, length); }

        int bin(long left, long right) throws IOException {
            if (left < 0 || left >= length || left % width != 0 || right != Math.min(left + width, length))
                throw new IOException("Expected a fixed-width contact bin clipped at the chromosome end, found " + left + "-" + right);
            return (int) (left / width);
        }

        void add(int first, int second, long count) throws IOException {
            if (count < 0 || count > MAX_EXACT_DOUBLE_INTEGER) throw new IOException("Expected a nonnegative exact integer contact count");
            if (coverage == null) coverage = new long[bins];
            contacts++;
            addEnd(first, count);
            addEnd(second, count);
        }

        void addEnd(int bin, long count) throws IOException {
            // Upstream shrinks coverage intervals by one on both ends before finding overlaps.
            if (end(bin) - start(bin) > 1) {
                coverage[bin] = Math.addExact(coverage[bin], count);
                if (coverage[bin] > MAX_EXACT_DOUBLE_INTEGER)
                    throw new IOException("Coverage exceeds exact R numeric representation at " + start(bin));
            }
        }

        boolean markPeak(long left, long right) throws IOException {
            if (left < 0 || right < left || right > Integer.MAX_VALUE)
                throw new IOException("Invalid peak interval " + left + "-" + right);
            if (left > length) return false;
            // The R peak-overlap branch uses closed IRanges with boundary=0 on both inputs.
            int first = left == 0 ? 0 : (int) ((left - 1) / width);
            int last = (int) Math.min(bins - 1L, right / width);
            peaks.set(first, last + 1);
            return true;
        }
    }

    private static void calculate(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                  List<String> warnings) throws Exception {
        if (opts.containsKey("map") == opts.containsKey("interactions"))
            throw new IOException("Supply exactly one --map or --interactions");
        int width = FollowupSupport.integer(opts, "resolution", 1000, 1, Integer.MAX_VALUE);
        var genome = new TreeMap<String,Chromosome>();
        var inputs = new LinkedHashMap<String,Path>();
        var hashes = new LinkedHashMap<String,String>();
        if (opts.containsKey("chrom-sizes")) {
            Path sizes = input(opts, "chrom-sizes", inputs, hashes);
            try (var reader = FollowupSupport.textReader(sizes)) {
                String line;
                while ((line = reader.readLine()) != null) {
                    String[] f = line.split("\\t", -1);
                    if (f.length != 2 || f[0].isBlank() ||
                            genome.putIfAbsent(f[0], new Chromosome(Long.parseLong(f[1]), width)) != null)
                        throw new IOException("Expected unique tab-separated chromosome and size rows");
                }
            }
            if (genome.isEmpty()) throw new IOException("Empty chromosome sizes");
        }
        if (opts.containsKey("map")) {
            String[] uri = FollowupSupport.required(opts, "map").split("::", -1);
            if (uri.length > 2 || uri[0].isBlank() || (uri.length == 2 && !uri[1].startsWith("/")))
                throw new IOException("Use --map FILE or FILE::/group");
            Path map = Path.of(uri[0]);
            inputs.put("map", map);
            hashes.put("map", FollowupSupport.hash(map));
            String group = uri.length == 2 ? uri[1] : uri[0].endsWith(".mcool") ? "/resolutions/" + width : "/";
            meta.put("cooler_group", group);
            boolean suppliedSizes = !genome.isEmpty();
            var seen = new java.util.HashSet<String>();
            var ignored = new ArrayList<String>();
            try (var hdf = new HdfFile(map.toFile())) {
                var cooler = new ScHiClusterCooler(hdf, group);
                if (cooler.resolution != width) throw new IOException("Set --resolution to Cooler bin-size " + cooler.resolution);
                for (var chrom : cooler.chromosomes) {
                    String name = chrom.name();
                    if (name.charAt(0) >= '0' && name.charAt(0) <= '9') name = "chr" + name;
                    if (!seen.add(name)) throw new IOException("Repeated chromosome after upstream numeric prefix conversion: " + name);
                    if (!suppliedSizes) genome.put(name, new Chromosome(chrom.length(), width));
                    var g = genome.get(name);
                    if (g == null) { ignored.add(name); continue; }
                    if (g.length != chrom.length()) throw new IOException("Chromosome sizes and Cooler disagree for " + name);
                    cooler.forEachCis(chrom, (row, col, count) -> {
                        if (count != Math.rint(count) || count > MAX_EXACT_DOUBLE_INTEGER)
                            throw new IOException("Raw Cooler pixels must have exact integer counts");
                        g.add(row, col, (long) count);
                    });
                }
            }
            if (!ignored.isEmpty()) warnings.add("Chromosomes absent from --chrom-sizes were omitted: " + String.join(", ", ignored));
        } else {
            if (genome.isEmpty()) throw new IOException("Supply --chrom-sizes for joined interactions");
            readContacts(input(opts, "interactions", inputs, hashes), genome, meta, warnings);
        }
        if (opts.containsKey("peaks")) readPeaks(input(opts, "peaks", inputs, hashes), genome, meta, warnings);
        else warnings.add("No --peaks file was supplied. All bins use the nonpeak denominator. Supply MACS2 broad peaks for P013.");
        writeTables(dir, genome, meta, warnings);
        for (var in : inputs.entrySet())
            if (!hashes.get(in.getKey()).equals(FollowupSupport.hash(in.getValue())))
                throw new IOException("Input changed during processing: " + in.getKey());
        meta.put("input_sha256", hashes);
        meta.put("resolution_bp", width);
    }

    private static Path input(Map<String,String> opts, String key, Map<String,Path> files, Map<String,String> hashes) throws IOException {
        Path file = Path.of(FollowupSupport.required(opts, key));
        files.put(key, file);
        hashes.put(key, FollowupSupport.hash(file));
        return file;
    }

    private static void readContacts(Path file, Map<String,Chromosome> genome, Map<String,Object> meta,
                                     List<String> warnings) throws IOException {
        long trans = 0, unknown = 0, lineNumber = 1;
        try (var reader = FollowupSupport.textReader(file)) {
            String header = reader.readLine();
            if (header == null || !header.matches("(?i)(chrom1|chr1)\\t(start1|s1)\\t(end1|e1)\\t(chrom2|chr2)\\t(start2|s2)\\t(end2|e2)\\t(count|cc)(\\t.*)?"))
                throw new IOException("Expected a header starting with chrom1 or chr1 before the joined raw pixel rows");
            String line;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                String[] f = line.split("\\t", -1);
                if (f.length < 7) throw new IOException("Expected seven joined fields at line " + lineNumber);
                if (!f[0].equals(f[3])) { trans++; continue; }
                var g = genome.get(f[0]);
                if (g == null) { unknown++; continue; }
                try {
                    int a = g.bin(Long.parseLong(f[1]), Long.parseLong(f[2]));
                    int b = g.bin(Long.parseLong(f[4]), Long.parseLong(f[5]));
                    g.add(a, b, Long.parseLong(f[6]));
                } catch (IllegalArgumentException | IOException ex) {
                    throw new IOException("Joined line " + lineNumber + ": " + ex.getMessage(), ex);
                }
            }
        }
        meta.put("excluded_trans_rows", trans);
        meta.put("unlisted_chromosome_rows", unknown);
        if (unknown > 0) warnings.add(unknown + " contact rows had chromosomes absent from --chrom-sizes. Check the assembly and chromosome names.");
    }

    private static void readPeaks(Path file, Map<String,Chromosome> genome, Map<String,Object> meta,
                                  List<String> warnings) throws IOException {
        long unrecognized = 0, matched = 0, overlapping = 0;
        try (var reader = FollowupSupport.textReader(file)) {
            String line;
            while ((line = reader.readLine()) != null) {
                String[] f = line.strip().split("\\s+", 4);
                if (f.length < 3 || !digits(f[1]) || !digits(f[2])) { unrecognized++; continue; }
                var g = genome.get(f[0]);
                if (g != null && g.coverage != null) {
                    if (g.markPeak(Long.parseLong(f[1]), Long.parseLong(f[2]))) overlapping++;
                    matched++;
                }
            }
        }
        meta.put("peak_rows_on_processed_chromosomes", matched);
        meta.put("skipped_noncoordinate_peak_rows", unrecognized);
        meta.put("peak_rows_overlapping_output_bins", overlapping);
        if (matched == 0) warnings.add("No peak coordinates matched a chromosome with cis contacts. Check the assembly and peak chromosome names.");
        else if (overlapping == 0) warnings.add("All peak coordinates fall outside the modeled chromosome spans. Check the genome build and apply the same coordinate offset to peaks and contacts when using a locus extract.");
    }

    private static boolean digits(String value) {
        return !value.isEmpty() && value.chars().allMatch(c -> c >= '0' && c <= '9');
    }

    private static void writeTables(Path dir, Map<String,Chromosome> genome, Map<String,Object> meta,
                                    List<String> warnings) throws IOException {
        double[] sums = new double[2], means = new double[2];
        long[] positive = new long[2];
        long bins = 0, contacts = 0;
        var omitted = new ArrayList<String>();
        for (var e : genome.entrySet()) {
            var g = e.getValue();
            if (g.coverage == null) { omitted.add(e.getKey()); continue; }
            contacts += g.contacts;
            bins += g.bins;
            for (int i = 0; i < g.bins; i++) {
                int type = g.peaks.get(i) ? 1 : 0;
                if (g.coverage[i] > 0) { positive[type]++; sums[type] += g.coverage[i]; }
            }
        }
        if (contacts == 0) throw new VariantScoreAnalysis.Unavailable("No cis contact rows matched the genome. Check the assembly, resolution and chromosome names");
        for (int type = 0; type < 2; type++) if (positive[type] > 0) means[type] = sums[type] / positive[type];
        if (!omitted.isEmpty()) warnings.add("FitHiChIP omits chromosomes with no cis contact rows: " + String.join(", ", omitted));
        try (var cov = VariantScoreAnalysis.output(dir, "coverage.tsv", "Chr","Start","End","Coverage","IsPeak");
             var bias = VariantScoreAnalysis.output(dir, "coverage-bias.tsv", "Chr","Start","End","Coverage","IsPeak","Bias")) {
            for (var e : genome.entrySet()) {
                var g = e.getValue();
                if (g.coverage == null) continue;
                for (int i = 0; i < g.bins; i++) {
                    int type = g.peaks.get(i) ? 1 : 0;
                    double value = means[type] == 0 ? 0 : g.coverage[i] / means[type];
                    cov.printRecord(e.getKey(), g.start(i), g.end(i), g.coverage[i], type);
                    bias.printRecord(e.getKey(), g.start(i), g.end(i), g.coverage[i], type, value);
                }
            }
        }
        meta.put("cis_contact_rows", contacts);
        meta.put("output_bins", bins);
        meta.put("nonpeak_positive_bins", positive[0]);
        meta.put("peak_positive_bins", positive[1]);
        meta.put("mean_positive_nonpeak_coverage", means[0]);
        meta.put("mean_positive_peak_coverage", means[1]);
        meta.put("omitted_chromosomes", omitted);
    }
}

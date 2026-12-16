/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.RandomAccessFile;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** One prespecified autosomal cis region for the v1.0.0 MR-link-2 standalone likelihood. */
public final class MrLink2Cli {
    private MrLink2Cli() {}
    private static final String SOURCE = "afa079939f3fddd578e18dcfd418ba5f174ce71433917f8c127541f84e04e638";
    private static final String[] STATS = {"rsid", "chromosome", "base_pair_location", "effect_allele",
            "other_allele", "beta", "standard_error", "p_value", "n"};
    private static final String[] RESULT = {"region", "var_explained", "m_snps_overlap", "alpha", "se(alpha)",
            "p(alpha)", "sigma_y", "se(sigma_y)", "p(sigma_y)", "sigma_x", "function_time",
            "exposure_file", "outcome_file"};

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) {
            out.println("""
                    mr-link-2 fit --exposure X.tsv --outcome Y.tsv --reference-bed PLINK_PREFIX
                      --chromosome 1..22 --center LEAD_BP --script mr_link_2_standalone.py
                      --out NEW_DIR [--python python3] [--timeout 900]
                    Runs upstream MR-link-2 v1.0.0 in one lead +/-250 kb window.
                    Corresponding rsIDs and non-palindromic alleles are required.
                    See docs/mr-link-2.md for the schema and runtime installation.
                    SKIP3 missing prerequisites, FAIL2 invalid data or failed inference.""");
            return 0;
        }
        try {
            if (!args[0].equals("fit")) throw new IllegalArgumentException("Expected fit");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("exposure", "outcome", "reference-bed", "chromosome", "center", "script",
                            "python", "timeout", "out"));
            return VariantScoreAnalysis.execute("mr-link-2", "fit", options, out, err,
                    (dir, manifest, warnings) -> fit(options, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See mr-link-2 --help.");
            return 2;
        }
    }

    private record Window(int chr, int center) {
        int start() { return Math.max(1, center - 250000); }
        int end() { return center + 250000; }
        @Override public String toString() { return chr + ":" + start() + "-" + end(); }
    }

    private static void fit(Map<String,String> options, Path dir, Map<String,Object> manifest,
                            List<String> warnings) throws Exception {
        int chr = FollowupSupport.integer(options, "chromosome", 0, 1, 22);
        Window region = new Window(chr, FollowupSupport.integer(options, "center", 0, 1, Integer.MAX_VALUE - 250000));
        int timeout = FollowupSupport.integer(options, "timeout", 900, 1, 86400);
        if (chr == 6 && region.start() <= 37000000 && region.end() >= 25000000)
            throw new IOException("Choose a window outside the excluded HLA region");
        manifest.put("region", region.toString());
        manifest.put("upstream", "MR-link-2 v1.0.0 d3cd39da7be54fe660cf975d5927ada991640a2e");
        var x = input(options, "exposure");
        var y = input(options, "outcome");
        if (Files.isSameFile(x.path(), y.path()) || x.sha256().equals(y.sha256()))
            throw new IOException("Supply distinct exposure and outcome summaries");
        String prefix = Path.of(required(options, "reference-bed")).toAbsolutePath().normalize().toString();
        var bed = Pin.read(Path.of(prefix + ".bed"));
        var bim = Pin.read(Path.of(prefix + ".bim"));
        var fam = Pin.read(Path.of(prefix + ".fam"));
        manifest.put("locus_sha256", Map.of("exposure", x.sha256(), "outcome", y.sha256(),
                "bed", bed.sha256(), "bim", bim.sha256(), "fam", fam.sha256()));

        var exposure = stage(x.path(), dir, "x.tsv", region, true);
        var outcome = stage(y.path(), dir, "y.tsv", region, false);
        if (!exposure.keySet().equals(outcome.keySet()))
            throw new IOException("Supply exactly the same rsIDs in both regional tables");
        int samples = samples(fam.path());
        int eligible = panel(dir, region, exposure, outcome, bed, bim, samples);
        manifest.put("panel_samples", samples);
        manifest.put("regional_markers", exposure.size());
        manifest.put("eligible_before_ld_pruning", eligible);

        if (!options.containsKey("script"))
            throw new VariantScoreAnalysis.Unavailable("Supply --script from MR-link-2 v1.0.0 as in docs/mr-link-2.md");
        var script = input(options, "script");
        if (!SOURCE.equals(script.sha256()))
            throw new IOException("Expected the original MR-link-2 v1.0.0 standalone script, SHA-256 " + SOURCE);
        String python = FollowupSupport.executable(options.getOrDefault("python", "python3"));
        List<String> command = List.of(python, "-I", "-B", script.path().toString(),
                "--prespecified_regions", region.toString(), "--reference_bed", prefix,
                "--sumstats_exposure", "x.tsv", "--sumstats_outcome", "y.tsv",
                "--var_explained_grid", "0.99", "--maf_threshold", "0.005",
                "--max_correlation", "0.99", "--max_missingness", "0.95",
                "--verbose", "1", "--out", "results.tsv");
        manifest.put("command", command);
        Path log = dir.resolve("upstream.log");
        int code = process(command, log, dir, timeout);
        for (Pin file : List.of(x, y, bed, bim, fam, script)) file.check();
        String detail = diagnostic(log);
        if (code != 0 && (detail.contains("ModuleNotFoundError") || detail.contains("ImportError")))
            throw new VariantScoreAnalysis.Unavailable("Install the Python dependencies in docs/mr-link-2.md. " + detail);
        if (code != 0) throw new IOException("MR-link-2 exited " + code + ". " + detail);
        int overlap = verify(dir, region.toString(), eligible);
        manifest.put("retained_markers", overlap);
        if (overlap < exposure.size())
            warnings.add("MR-link-2 retained " + overlap + " of " + exposure.size()
                    + " markers. Review panel.tsv for missing calls and MAF, then check LD pruning in upstream.log.");
    }

    private record Snp(int bp, String effect, String other) {
        boolean swapped(String id, String a1, String a2) throws IOException {
            if (effect.equals(a1) && other.equals(a2)) return false;
            if (effect.equals(a2) && other.equals(a1)) return true;
            throw new IOException("BIM allele mismatch for " + id + ". Check build and strand");
        }
    }

    private static Map<String,Snp> stage(Path src, Path dir, String name, Window region,
                                         boolean exposure) throws IOException {
        var markers = new LinkedHashMap<String,Snp>();
        var sites = new HashSet<Integer>();
        boolean lead = false;
        int min = Integer.MAX_VALUE, max = 0;
        try (var rows = open(src, STATS); var table = VariantScoreAnalysis.output(dir, name, STATS)) {
            for (var row : rows) {
                String id = field(row, "rsid");
                int bp = positive(field(row, "base_pair_location"), "base_pair_location");
                if (!id.matches("rs[1-9][0-9]*") || !sites.add(bp) || markers.containsKey(id))
                    throw new IOException("Require unique rsIDs and positions in " + src + " at " + id);
                if (positive(field(row, "chromosome"), "chromosome") != region.chr()
                        || bp < region.start() || bp > region.end())
                    throw new IOException("Restrict summaries to " + region + " before fitting. Check " + id);
                String ea = field(row, "effect_allele"), oa = field(row, "other_allele");
                if (!ea.matches("[ACGT]") || !oa.matches("[ACGT]") || ea.equals(oa)
                        || Set.of("AT", "TA", "CG", "GC").contains(ea + oa))
                    throw new IOException("Require non-palindromic uppercase SNVs at " + id);
                double beta = decimal(row, "beta");
                double se = decimal(row, "standard_error");
                double p = probability(row, "p_value");
                int n = positive(field(row, "n"), "n");
                double z = beta / se;
                if (se <= 0 || !Double.isFinite(z * z) || n < 2)
                    throw new IOException("Check standard error, sample size and z-score at " + id);
                min = Math.min(min, n);
                max = Math.max(max, n);
                if (bp == region.center() && (!exposure || p < 5e-8)) lead = true;
                // pandas' default decimal parser can round equivalent spellings differently.
                table.printRecord(id, region.chr(), bp, ea, oa, field(row, "beta"),
                        field(row, "standard_error"), field(row, "p_value"), n);
                markers.put(id, new Snp(bp, ea, oa));
                if (markers.size() > 5250) throw new IOException("Reduce the input to at most 5250 regional SNVs");
            }
        }
        if (!lead) throw new IOException("Supply a shared --center SNV with exposure P < 5e-8");
        if (min < .95 * max) throw new IOException("Restrict both panels to rows passing the 95% sample-size filter in " + src);
        return markers;
    }

    private static int samples(Path fam) throws IOException {
        var ids = new HashSet<String>();
        try (var rows = Files.newBufferedReader(fam)) {
            for (String line; (line = rows.readLine()) != null;) {
                String[] f = line.strip().split("\\s+");
                if (f.length != 6 || !ids.add(f[0] + "\t" + f[1]))
                    throw new IOException("Require six FAM fields and unique family/sample pairs");
            }
        }
        if (ids.size() < 3) throw new IOException("Require at least three LD reference samples");
        return ids.size();
    }

    private static int panel(Path dir, Window region, Map<String,Snp> x, Map<String,Snp> y,
                             Pin bed, Pin bim, int n) throws IOException {
        int eligible = 0;
        long index = 0;
        byte[] packed = new byte[(int)((n + 3L) / 4)];
        var seen = new HashSet<String>();
        int lastChr = 0, lastBp = 0;
        try (var rows = Files.newBufferedReader(bim.path());
             var bytes = new RandomAccessFile(bed.path().toFile(), "r");
             var audit = VariantScoreAnalysis.output(dir, "panel.tsv", "rsid", "bp", "A1", "A2",
                     "exposure_swapped", "outcome_swapped", "missing_calls", "maf", "passes_before_ld")) {
            if (bytes.read() != 0x6c || bytes.read() != 0x1b || bytes.read() != 1)
                throw new IOException("Expected a SNP-major PLINK 1 BED");
            for (String line; (line = rows.readLine()) != null; index++) {
                String[] f = line.strip().split("\\s+");
                if (f.length != 6) throw new IOException("Expected six columns in BIM row " + (index + 1));
                int chr = positive(f[0], "BIM chromosome");
                int bp = positive(f[3], "BIM position");
                if (chr < lastChr || (chr == lastChr && bp < lastBp))
                    throw new IOException("Sort the reference by chromosome and coordinate, keeping BED and BIM together");
                lastChr = chr;
                lastBp = bp;
                String id = f[1];
                Snp exp = x.get(id);
                if (exp == null) continue;
                Snp out = y.get(id);
                if (!seen.add(id) || chr != region.chr() || bp != exp.bp() || bp != out.bp())
                    throw new IOException("Duplicate or inconsistent BIM coordinate for " + id);
                boolean exSwap = exp.swapped(id, f[4], f[5]);
                boolean outSwap = out.swapped(id, f[4], f[5]);
                bytes.seek(3 + index * packed.length);
                if (bytes.length() - bytes.getFilePointer() < packed.length)
                    throw new IOException("Truncated BED at " + id);
                bytes.readFully(packed);
                int missing = 0;
                long copies = 0;
                for (int i = 0; i < n; i++) {
                    int code = (packed[i / 4] >>> (2 * (i % 4))) & 3;
                    if (code == 1) missing++;
                    if (code == 0) copies += 2;
                    if (code == 2) copies++;
                }
                long alleles = 2L * (n - missing);
                double maf = alleles == 0 ? 0 : (double)Math.min(copies, alleles - copies) / alleles;
                boolean pass = missing == 0 && maf > .005;
                audit.printRecord(id, bp, f[4], f[5], exSwap, outSwap, missing, alleles == 0 ? "NA" : maf, pass);
                if (pass) eligible++;
                else if (bp == region.center())
                    throw new IOException("The lead must have complete genotypes and panel MAF > 0.005");
            }
            if (bytes.length() != 3 + index * packed.length)
                throw new IOException("BED size does not match FAM and BIM");
        }
        if (seen.size() != x.size()) throw new IOException("Match every summary rsID to the BIM panel");
        if (eligible < 2) throw new IOException("Need at least two complete polymorphic variants above the MAF cutoff");
        return eligible;
    }

    private static double decimal(CSVRecord row, String name) throws IOException {
        String value = field(row, name);
        if (!value.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?"))
            throw new IOException("Expected a decimal " + name + " at row " + row.getRecordNumber());
        return number(value, name);
    }

    private static double probability(CSVRecord row, String name) throws IOException {
        double p = decimal(row, name);
        if (p < 0 || p > 1) throw new IOException("Require " + name + " between zero and one");
        return p;
    }

    static int verify(Path dir, String region, int eligible) throws IOException {
        Path results = dir.resolve("results.tsv");
        String log = Files.readString(dir.resolve("upstream.log"));
        for (String suffix : List.of("_no_estimate", "_noregions", "_no_overlap", "_tmp")) {
            if (Files.exists(dir.resolve("results.tsv" + suffix)))
                throw new IOException("Upstream did not complete the region (" + suffix + "). "
                        + diagnostic(dir.resolve("upstream.log")));
        }
        if (!Files.isRegularFile(results))
            throw new IOException("No MR-link-2 estimate. Check regional SNP overlap and LD. "
                    + diagnostic(dir.resolve("upstream.log")));
        try (var rows = open(results, RESULT)) {
            var it = rows.iterator();
            if (!it.hasNext()) throw new IOException("Empty MR-link-2 output");
            var row = it.next();
            if (it.hasNext() || !rows.getHeaderNames().equals(List.of(RESULT))
                    || !region.equals(field(row, "region")) || number(field(row, "var_explained"), "var_explained") != .99
                    || !"x.tsv".equals(field(row, "exposure_file")) || !"y.tsv".equals(field(row, "outcome_file")))
                throw new IOException("Expected exactly one matching MR-link-2 region, parameter and input pair");
            int n = positive(field(row, "m_snps_overlap"), "m_snps_overlap");
            if (n < 2 || n > eligible || !log.contains("We have " + n + " snps in the " + region + " region"))
                throw new IOException("MR-link-2 overlap disagrees with reference or execution log");
            number(field(row, "alpha"), "alpha");
            for (String field : List.of("se(alpha)", "se(sigma_y)", "sigma_x", "sigma_y"))
                if (number(field(row, field), field) <= 0) throw new IOException("Expected positive " + field);
            probability(row, "p(alpha)");
            probability(row, "p(sigma_y)");
            if (number(field(row, "function_time"), "function_time") < 0)
                throw new IOException("Invalid MR-link-2 runtime");
            for (String model : List.of("alpha_h0", "sigma_y_h0", "ha")) {
                String key = "'optim_" + model + "_success': ";
                if (!log.contains(key + "True") || log.contains(key + "False"))
                    throw new IOException("MR-link-2 did not confirm convergence for " + model + ". Review LD and statistics");
            }
            return n;
        }
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** HECA Supplementary Note 6, with explicit sensitivity parameters rather than inferred historical settings. */
final class HecaCisEvidence {
    private HecaCisEvidence() {}
    private static final int RADIUS = 500_000;

    private static final class Region {
        final PhmTables.Locus site;
        long count;
        double weighted = Double.NEGATIVE_INFINITY;
        double mass = Double.NEGATIVE_INFINITY;
        Region(PhmTables.Locus site) { this.site = site; }
        void add(double logBf, double offset) throws IOException {
            count++;
            weighted = PhmNative.logAdd(weighted, logBf + offset);
            mass = PhmNative.logAdd(mass, offset);
            if (!Double.isFinite(weighted) || !Double.isFinite(mass))
                throw new IOException("Unrepresentable weighted evidence. Check prior and input scales");
        }
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        if (!"GRCh38".equals(required(opts, "build")))
            throw new IOException("Confirm GRCh38 for both inputs. No liftOver is performed");
        double variance = positive(opts, "prior-variance");
        double scale = positive(opts, "decay-bp");
        var gwas = AnalysisFileSupport.input(opts, "input");
        var tss = AnalysisFileSupport.input(opts, "tss");
        List<Region> regions = sites(tss.path());
        warnings.add("Sensitivity analysis. The supplied prior variance and distance scale are explicit choices. "
                + "The output is gene evidence before any cell-type model. Verify the assembly, alleles and "
                + "TSS definition. No LD adjustment, MHC exclusion or deduplication was applied.");
        long rows = 0, overlaps = 0, hits = 0;
        int start = 0, stop = 0, prevChrom = 0, prevPos = 0;
        try (var input = textReader(gwas.path());
             var pairs = VariantScoreAnalysis.output(dir, "associations.tsv", "feature", "variant",
                     "chrom", "pos", "distance_bp", "log_bf", "log_prior")) {
            if (!HecaGwas.HEADER.stripTrailing().equals(input.readLine()))
                throw new IOException("Supply the corrected file from heca-fgwas prepare-gwas with both hm_pos columns");
            String line;
            while ((line = input.readLine()) != null) {
                rows++;
                String[] f = line.split("\t", -1);
                if (f.length != 7 || f[3].isBlank() || f[4].isBlank())
                    throw new IOException("Check the seven GWAS fields at data row " + rows);
                int chr = PhmTables.positive(f[0], "hm_chrom"), pos = PhmTables.positive(f[1], "hm_pos");
                if (chr > 22 || !f[1].equals(f[2]) || chr < prevChrom || (chr == prevChrom && pos < prevPos))
                    throw new IOException("Require sorted autosomes and identical position columns at data row " + rows);
                prevChrom = chr;
                prevPos = pos;
                double beta = finite(f[5], "hm_beta"), se = finite(f[6], "standard_error");
                if (se <= 0) throw new IOException("Require positive standard_error at data row " + rows);
                // The active TSS interval advances monotonically in the sorted site list.
                while (start < regions.size()) {
                    var site = regions.get(start).site;
                    if (site.chrom() > chr || (site.chrom() == chr && site.tss() >= pos - RADIUS)) break;
                    start++;
                }
                stop = Math.max(start, stop);
                while (stop < regions.size()) {
                    var site = regions.get(stop).site;
                    if (site.chrom() != chr || site.tss() > (long) pos + RADIUS) break;
                    stop++;
                }
                if (start == stop) continue;
                hits++;
                double logBf = logBayes(beta, se, variance);
                String variant = chr + ":" + pos + ":" + f[3] + ":" + f[4] + "#" + rows;
                for (int i = start; i < stop; i++) {
                    Region region = regions.get(i);
                    int distance = pos - region.site.tss();
                    double offset = -Math.abs((double) distance) / scale;
                    region.add(logBf, offset);
                    pairs.printRecord(region.site.feature(), variant, chr, pos, distance, logBf, offset);
                    overlaps++;
                }
            }
        }
        if (hits == 0) throw new IOException("No variants in the supplied TSS windows. Check the coordinates and build");
        int empty = 0;
        try (var table = VariantScoreAnalysis.output(dir, "regions.tsv", "feature", "chrom", "tss",
                "variants", "log_regional_bf")) {
            for (Region r : regions) {
                if (r.count == 0) empty++;
                table.printRecord(r.site.feature(), r.site.chrom(), r.site.tss(), r.count,
                        r.count == 0 ? "NA" : Double.toString(r.weighted - r.mass));
            }
        }
        if (empty != 0) warnings.add(empty + " TSS windows have no variants. Their log evidence is NA.");
        gwas.check();
        tss.check();
        manifest.put("input_sha256", gwas.sha256());
        manifest.put("tss_sha256", tss.sha256());
        manifest.put("build", "GRCh38");
        manifest.put("prior_variance", variance);
        manifest.put("decay_bp", scale);
        manifest.put("window_each_side_bp", RADIUS);
        manifest.put("input_rows", rows);
        manifest.put("matched_rows", hits);
        manifest.put("variant_feature_pairs", overlaps);
        manifest.put("regions", regions.size());
        manifest.put("regions_without_variants", empty);
        for (String name : List.of("associations", "regions"))
            manifest.put(name + "_sha256", hash(dir.resolve(name + ".tsv")));
    }

    private static List<Region> sites(Path path) throws IOException {
        var regions = new ArrayList<Region>();
        var seen = new HashSet<String>();
        try (var file = PhmTables.open(path, "feature", "chrom", "tss")) {
            for (var row : file) {
                String feature = PhmTables.field(row, "feature");
                int chr = PhmTables.chrom(PhmTables.field(row, "chrom"));
                if (chr == 0 || !seen.add(feature) || feature.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Supply unique feature IDs, one TSS per ID, and autosomes 1 to 22");
                int tss = PhmTables.positive(PhmTables.field(row, "tss"), "tss");
                regions.add(new Region(new PhmTables.Locus(feature, chr, tss)));
            }
        }
        if (regions.isEmpty()) throw new IOException("Supply at least one TSS");
        regions.sort(Comparator.comparingInt((Region r) -> r.site.chrom()).thenComparingInt(r -> r.site.tss()));
        return regions;
    }

    private static double positive(Map<String,String> opts, String name) throws IOException {
        double v = finite(required(opts, name), name);
        if (v <= 0) throw new IOException("Supply a positive --" + name);
        return v;
    }

    // Wakefield alternative/null BF. hypot avoids overflow in V + W.
    static double logBayes(double beta, double se, double variance) throws IOException {
        double sd = Math.sqrt(variance);
        double total = Math.hypot(se, sd);
        double tilted = (beta / se) * (sd / total);
        double value = Math.log(se) - Math.log(total) + 0.5 * tilted * tilted;
        if (!Double.isFinite(value)) throw new IOException("Unrepresentable log Bayes factor. Check beta and SE");
        return value;
    }
}

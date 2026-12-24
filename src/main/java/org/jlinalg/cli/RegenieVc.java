/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;
import static org.jlinalg.cli.FollowupSupport.required;

/** Single-trait quantitative variance-component tests with the REGENIE max-mask eligibility rule. */
final class RegenieVc {
    private RegenieVc() {}

    static Map<String,String> traitOptions(Map<String,String> o) {
        var result = new HashMap<>(o);
        result.keySet().removeAll(Set.of("annotations", "set-list", "masks", "vc-tests", "vc-max-aaf", "vc-mac-thr", "combine-masks"));
        return result;
    }

    private static Set<String> tests(String csv) throws IOException {
        var names = new LinkedHashSet<String>();
        var valid = Set.of("skat", "skato", "skato-acat", "acatv", "acato", "acato-full");
        for (String test : csv.split(",", -1))
            if (!valid.contains(test) || !names.add(test))
                throw new IOException("Choose distinct --vc-tests from skat, skato, skato-acat, acatv, acato and acato-full");
        if (names.contains("acato") && names.contains("acato-full"))
            throw new IOException("Choose one ACATO grid");
        return names;
    }

    // Store only carriers and imputed values. A dense sample-by-site matrix can be
    // prohibitively large even for small human exome masks.
    private record Column(String name, int observed, double mean, double maf, double weight,
                          int[] indices, double[] values, double[] projection, double score) {
        static Column of(String name, byte[] calls, List<double[]> basis, double[] residual) {
            int observed = 0, nonzero = 0;
            long ac = 0;
            for (byte v : calls) {
                if (v != 0) nonzero++;
                if (v >= 0) { observed++; ac += v; }
            }
            double mean = (double)ac / observed;
            double maf = Math.min(mean/2, 1-mean/2);
            double weight = 25 * Math.pow(1-maf, 24);
            double[] projection = new double[basis.size()];
            int[] indices = new int[nonzero];
            double[] values = new double[nonzero];
            double score = 0;
            for (int i = 0, k = 0; i < calls.length; i++) {
                if (calls[i] == 0) continue;
                double x = weight * (calls[i] < 0 ? mean : calls[i]);
                indices[k] = i;
                values[k++] = x;
                score += x * residual[i];
                for (int j = 0; j < projection.length; j++) projection[j] += x * basis.get(j)[i];
            }
            return new Column(name, observed, mean, maf, weight, indices, values, projection, score);
        }

        double covariance(Column other) {
            double dot = 0;
            for (int i = 0, j = 0; i < indices.length && j < other.indices.length;) {
                if (indices[i] < other.indices[j]) i++;
                else if (indices[i] > other.indices[j]) j++;
                else dot += values[i++] * other.values[j++];
            }
            return dot - RegenieQt.dot(projection, other.projection);
        }
    }

    private static RegenieVcStats.Result calculate(List<Column> cols, Set<String> requested) throws IOException {
        int m = cols.size();
        boolean acatOnly = requested.size() == 1 && requested.contains("acatv");
        if (!acatOnly && 40.0*m*m > Runtime.getRuntime().maxMemory())
            throw new IOException("Insufficient heap for a " + m + "-column kernel. Increase -Xmx or review the mask.");
        double[][] k = acatOnly ? null : new double[m][m];
        double[] variance = new double[m], u = new double[m], w = new double[m];
        for (int i = 0; i < m; i++) {
            Column c = cols.get(i);
            u[i] = c.score;
            w[i] = c.weight*c.weight*c.maf*(1-c.maf);
            variance[i] = c.covariance(c);
            if (!(variance[i] > 1e-12 * RegenieQt.dot(c.values, c.values)) || !(w[i] > 0))
                throw new ArithmeticException("DEGENERATE_COLUMN");
            if (k != null) {
                k[i][i] = variance[i];
                for (int j = 0; j < i; j++) k[i][j] = k[j][i] = c.covariance(cols.get(j));
            }
        }
        return RegenieVcStats.test(requested, k, u, variance, w);
    }

    static void run(Map<String,String> o, RegenieInputs.Genotypes bed, RegenieQtData data, boolean first,
                    double minMac, Path dir, Map<Path,String> hashes, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        run(o, bed, data, first, minMac, dir, hashes, manifest, warnings, null);
    }

    static void run(Map<String,String> o, RegenieInputs.Genotypes bed, RegenieQtData data, boolean first,
                    double minMac, Path dir, Map<Path,String> hashes, Map<String,Object> manifest,
                    List<String> warnings, RegenieGene joint) throws IOException {
        Set<String> requested = tests(required(o, "vc-tests"));
        boolean combine = o.containsKey("combine-masks");
        if (combine && !"acat".equals(o.get("combine-masks")))
            throw new IOException("Use --combine-masks acat or omit the option for individual masks only");
        int threshold = FollowupSupport.integer(o, "vc-mac-thr", 10, 0, Integer.MAX_VALUE);
        var inputs = new HashMap<>(o);
        boolean fixed = o.containsKey("five-votes");
        if (!fixed) inputs.put("aaf-bins", required(o, "vc-max-aaf"));
        inputs.put("mask-rule", "max");
        var masks = joint != null ? joint.varianceMasks(fixed)
                : fixed ? RegenieFive.read(inputs, bed, hashes, dir, manifest, warnings)
                : RegenieMasks.read(inputs, bed, hashes, warnings);
        if (!fixed && masks.bins().size() != 2) throw new IOException("Provide a single --vc-max-aaf cutoff");
        var source = fixed ? RegenieFiveCutoff.of(masks, o) : null;
        var bin = fixed ? source.bin() : masks.bins().get(1);
        int n = data.indices().length;
        var basis = RegenieQt.basis(data.covariates(), n);
        RegenieQt.quantitative(data, basis, manifest, warnings);
        var scales = new LinkedHashMap<String,Double>();
        byte[] packed = new byte[(int)((bed.sampleKeys().size()+3L)/4)];
        byte[] calls = new byte[n], max = new byte[n], rare = new byte[n];
        long tested = 0, skipped = 0, carried = 0, imputed = 0, fallback = 0;
        int combinations = 0, partial = 0;
        try (var bytes = new RandomAccessFile(bed.files().get(0).toFile(), "r");
             var result = VariantScoreAnalysis.output(dir, "results.tsv", "CHROM", "GENPOS", "ID", "ALLELE0",
                     "ALLELE1", "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P", "CALCULATION");
             var excluded = VariantScoreAnalysis.output(dir, "excluded.tsv", "ID", "MASK_N", "MASK_MAC", "REASON");
             var members = VariantScoreAnalysis.output(dir, "membership.tsv", "ID", "VARIANT", "CATEGORY",
                     "N", "ALT_COUNT", "AAF", "FLIPPED", "ROLE");
             var columns = VariantScoreAnalysis.output(dir, "columns.tsv", "ID", "COLUMN", "N_OBSERVED",
                     "MEAN_DOSAGE", "MAF", "WEIGHT", "SCORE", "VARIANCE");
             var aggregate = combine ? VariantScoreAnalysis.output(dir, "gene-acat.tsv", "CHROM", "GENPOS",
                     "SET", "SOURCE_TEST", "MASK_COUNT", "DEFINED_MASKS", "MASKS", "LOG10P") : null;
             var rho = VariantScoreAnalysis.output(dir, "rho.tsv", "ID", "RHO", "Q", "RANK", "LOG10P", "METHOD")) {
            for (var gene : masks.genes()) {
                String chrom = Integer.toString(gene.chr());
                double[] residual = data.predictions().get(gene.chr());
                if (residual == null) throw new IOException("Missing LOCO chromosome " + chrom);
                if (!scales.containsKey(chrom)) {
                    double scale = RegenieQt.residualScale(residual, data.y(), n-basis.size(), chrom);
                    scales.put(chrom, scale);
                    for (int i = 0; i < n; i++) residual[i] /= scale;
                    RegenieQt.project(residual, basis);
                }
                var byTest = new TreeMap<String,Map<String,Double>>();
                int maskIndex = 0;
                for (var mask : masks.definitions().entrySet()) {
                    int index = maskIndex++;
                    String allele = mask.getKey() + "." + bin.label();
                    String id = gene.name() + "." + allele;
                    Arrays.fill(max, (byte)-1);
                    Arrays.fill(rare, (byte)-1);
                    boolean hasRare = false;
                    var cols = new ArrayList<Column>();
                    for (var site : gene.sites()) {
                        if (fixed ? !source.includes(site, index) : !mask.getValue().contains(site.category())) continue;
                        bytes.seek(3L + site.index()*packed.length);
                        bytes.readFully(packed);
                        int observed = 0;
                        long ac = 0;
                        for (int i = 0; i < n; i++) {
                            int count = RegenieQt.dosage(packed, data.indices()[i], first);
                            calls[i] = (byte)count;
                            if (count >= 0) { observed++; ac += count; }
                        }
                        if (ac == 0 || ac == 2L*observed) {
                            members.printRecord(id, site.id(), site.category(), observed, ac,
                                    observed == 0 ? "NA" : ac/(2.0*observed), false,
                                    observed == 0 ? "NO_CALLS" : "MONOMORPHIC");
                            continue;
                        }
                        double aaf = ac/(2.0*observed);
                        boolean literal = fixed || aaf <= bin.cutoff();
                        boolean collapse = ac <= threshold;
                        boolean flip = aaf > .5;
                        // The eligibility mask accumulates singleton carriers, but a separate
                        // non-collapsed column must meet the literal cutoff (Masks.cpp).
                        if (literal || ac == 1) {
                            for (int i = 0; i < n; i++) {
                                if (calls[i] < 0) continue;
                                max[i] = (byte)Math.max(max[i], calls[i]);
                                if (flip) calls[i] = (byte)(2-calls[i]);
                                if (collapse) rare[i] = (byte)Math.max(rare[i], calls[i]);
                            }
                            if (collapse) hasRare = true;
                            else if (literal) cols.add(Column.of("SITE:" + site.id(), calls, basis, residual));
                            if (!literal) carried++;
                        }
                        String role = literal ? (collapse ? "COLLAPSED" : "SINGLE_SITE")
                                : ac == 1 ? (collapse ? "CARRIED_COLLAPSED" : "ELIGIBILITY_ONLY") : "ABOVE_CUTOFF";
                        members.printRecord(id, site.id(), site.category(), observed, ac, aaf, flip, role);
                    }
                    int observed = 0;
                    long ac = 0;
                    for (byte count : max) if (count >= 0) { observed++; ac += count; }
                    long mac = Math.min(ac, 2L*observed-ac);
                    if (hasRare) cols.add(Column.of("ULTRA_RARE", rare, basis, residual));
                    if (mac == 0 || mac < minMac || cols.isEmpty()) {
                        excluded.printRecord(id, observed, mac, observed == 0 ? "EMPTY_MASK" : mac == 0 ? "MONOMORPHIC"
                                : mac < minMac ? "LOW_MAC" : "NO_EFFECTIVE_COLUMNS");
                        skipped++;
                        continue;
                    }
                    RegenieVcStats.Result fit;
                    try {
                        fit = calculate(cols, requested);
                    } catch (ArithmeticException error) {
                        excluded.printRecord(id, observed, mac, "NUMERICAL_FAILURE " + error.getMessage());
                        skipped++;
                        continue;
                    }
                    for (var c : cols) {
                        columns.printRecord(id, c.name, c.observed, c.mean, c.maf, c.weight, c.score, c.covariance(c));
                        imputed += n-c.observed;
                    }
                    if (fit.issue() != null) {
                        excluded.printRecord(id, observed, mac, fit.issue());
                        skipped++;
                    }
                    for (var r : fit.grid())
                        rho.printRecord(id, r.rho(), r.q(), r.rank(), r.value().logP(), r.value().method());
                    for (var row : fit.tests().entrySet()) {
                        var value = row.getValue();
                        result.printRecord(chrom, gene.pos(), id, "ref", allele, "NA", n, "ADD-"+row.getKey(),
                                "NA", "NA", value.chisq(), value.logP(), value.method());
                        if (joint != null) joint.variance(gene.name(), mask.getKey(), row.getKey(), value.logP());
                        if (combine) byTest.computeIfAbsent(row.getKey(), key -> new LinkedHashMap<>())
                                .put(mask.getKey(), value.logP());
                        if (value.method().equals("BONFERRONI_FALLBACK")) fallback++;
                        tested++;
                    }
                }
                // Keep the integral and Cauchy SKAT-O models separate. Upstream's
                // RGC preset combines the latter across masks, despite the shared label.
                if (combine) for (var entry : byTest.entrySet()) {
                    var included = entry.getValue();
                    double logP = RemetaAcat.combine(new ArrayList<>(included.values()));
                    aggregate.printRecord(chrom, gene.pos(), gene.name(), "ADD-"+entry.getKey(), included.size(),
                            masks.definitions().size(), String.join(",", included.keySet()), logP);
                    if (included.size() < masks.definitions().size()) partial++;
                    combinations++;
                }
            }
        }
        if (tested == 0 && joint == null) throw new IOException("No testable VC masks. Check annotations, orientation, AAF, MAC, calls and residual variance.");
        if (skipped > 0) warnings.add("EXCLUSIONS. Inspect excluded.tsv for " + skipped + " empty, filtered or incomplete masks.");
        if (carried > 0) warnings.add("SINGLETON CARRY. Check " + carried + " above-cutoff entries in membership.tsv and their roles.");
        if (imputed > 0) warnings.add("MISSING CALLS. Mean-imputed " + imputed + " effective column values. Review columns.tsv.");
        if (fallback > 0) warnings.add("QUADRATURE FAILED. Review " + fallback + " SKAT-O Bonferroni fallbacks before use.");
        if (combine) {
            manifest.put("gene_acat_rows", combinations);
            manifest.put("incomplete_combinations", partial);
            warnings.add("CROSS-MASK ACAT. Each SOURCE_TEST is combined separately over available masks. "
                    + "Check MASK_COUNT and MASKS in gene-acat.tsv. " + partial + " combinations use fewer masks "
                    + "than defined. These rows alone cannot establish GENE_P.");
        }
        manifest.put("vc_tests", String.join(",", requested));
        if (fixed) manifest.put("five_vc_bin", bin.label());
        else manifest.put("vc_max_aaf", bin.cutoff());
        manifest.put("vc_mac_threshold", threshold);
        manifest.put("loco_scales", scales);
        manifest.put("tested", tested);
        manifest.put("masks_with_exclusions", skipped);
        manifest.put("imputed_column_values", imputed);
        manifest.put("carried_singletons", carried);
        manifest.put("integration_fallbacks", fallback);
    }
}

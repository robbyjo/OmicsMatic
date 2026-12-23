/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.jlinalg.genetics.RegenieInputs;
import org.jlinalg.genetics.RegenieX;
import static org.jlinalg.cli.FollowupSupport.*;

/** Single-trait REGENIE step-2 score test for PLINK hard calls on autosomes and X. */
final class RegenieQt {
    private RegenieQt() {}

    static int run(Map<String,String> o, PrintStream out, PrintStream err) {
        boolean binary = RegenieQtData.binary(o);
        boolean burden = "burden-java".equals(o.get("method")) || "bt-burden-java".equals(o.get("method"));
        boolean joint = "rgc-java".equals(o.get("method"));
        boolean vc = "vc-java".equals(o.get("method"));
        return VariantScoreAnalysis.execute("regenie-tools", o.get("method"), o, out, err, (dir, manifest, warnings) -> {
            String order = required(o, "allele-order");
            if (!Set.of("first", "last").contains(order))
                throw new IOException("--allele-order must specify the first or last BIM allele as reference");
            double mac = number(o, "min-mac", -1);
            if (!Double.isFinite(mac) || mac < 0) throw new IOException("Specify a nonnegative --min-mac");
            Path prefix = Path.of(required(o, "genotypes")).toAbsolutePath().normalize();
            var hashes = new LinkedHashMap<Path,String>();
            for (String suffix : List.of(".bed", ".bim", ".fam")) {
                var pin = AnalysisFileSupport.Pin.read(Path.of(prefix + suffix));
                hashes.put(pin.path(), pin.sha256());
            }
            var bed = RegenieInputs.inspect("bed", prefix, null);
            var trait = joint ? RegenieGene.traitOptions(o) : vc ? RegenieVc.traitOptions(o)
                    : burden && binary ? RegenieBtBurden.traitOptions(o)
                    : burden ? RegenieMasks.traitOptions(o) : o;
            var data = RegenieQtData.read(trait, bed, dir, hashes, warnings);
            manifest.put("engine", joint ? "Java REGENIE quantitative RGC gene tests"
                    : vc ? "Java REGENIE quantitative variance-component tests"
                    : binary && burden ? "Java REGENIE binary burden step 2"
                    : burden ? "Java REGENIE quantitative burden step 2"
                    : "Java REGENIE " + (binary ? "binary" : "quantitative") + " additive single-variant step 2");
            manifest.put("rint", data.rint());
            manifest.put("genotype_samples", bed.sampleKeys().size());
            manifest.put("complete_samples", data.indices().length);
            manifest.put("variants", bed.variants());
            if (joint) {
                RegenieGene.run(o, bed, data, order.equals("first"), mac, dir, hashes, manifest, warnings);
            } else if (vc) {
                RegenieVc.run(o, bed, data, order.equals("first"), mac, dir, hashes, manifest, warnings);
            } else if (burden) {
                var masks = RegenieMasks.read(o, bed, hashes, warnings);
                RegenieBurden.run(masks, bed, data, order.equals("first"), mac, dir, manifest, warnings, null, binary ? o : null);
            } else test(bed, data, order.equals("first"), mac, dir, manifest, warnings, o);
            var sources = new LinkedHashMap<String,String>();
            for (var input : hashes.entrySet()) {
                if (!hash(input.getKey()).equals(input.getValue()))
                    throw new IOException("Input changed during analysis " + input.getKey());
                sources.put(input.getKey().toString(), input.getValue());
            }
            manifest.put(binary ? "bt_inputs_sha256" : "qt_inputs_sha256", sources);
        });
    }

    static double quantitative(RegenieQtData data, List<double[]> basis,
            Map<String,Object> manifest, List<String> warnings) throws IOException {
        int n = data.indices().length;
        int df = n - basis.size();
        double[] y = data.y();
        if (Arrays.stream(y).allMatch(value -> value == y[0]))
            throw new IOException("Constant phenotype among complete samples");
        if (Arrays.stream(y).distinct().limit(3).count() < 3)
            warnings.add("FEW TRAIT VALUES. Verify quantitative testing is appropriate before interpreting estimates.");
        if (data.rint()) rankNormal(y);
        // An intercept makes a shift harmless. Remove a large common offset before
        // forming inner products, then clear residual roundoff in the fitted space.
        shift(y);
        double original = norm(y);
        project(y, basis);
        project(y, basis);
        double sy = norm(y) / Math.sqrt(df);
        if (!(sy > 1e-12 * original / Math.sqrt(df)) || !Double.isFinite(sy))
            throw new IOException("No stable residual phenotype variation after adjustment");
        for (int i = 0; i < n; i++) y[i] /= sy;
        manifest.put("residual_df", df);
        manifest.put("phenotype_scale", sy);

        return sy;
    }

    private static void test(RegenieInputs.Genotypes bed, RegenieQtData data, boolean first, double minMac,
            Path dir, Map<String,Object> manifest, List<String> warnings,
            Map<String,String> options) throws IOException {
        var binary = RegenieQtData.binary(options) ? options : null;
        String build = options.get("genome-build");
        String profile = options.getOrDefault("x-profile", "4.1.3");
        boolean skip = bool(options, "skip-dosage-comp", false);
        if (!RegenieX.PROFILES.contains(profile) || skip && !profile.equals("4.1.3"))
            throw new IOException("Check --x-profile. Only 4.1.3 supports --skip-dosage-comp true");
        long xRows = 0, maleHets = 0;
        int n = data.indices().length;
        var basis = basis(data.covariates(), n);
        var bt = binary == null ? null : new RegenieBt(binary, data, basis, manifest, warnings);
        double sy = bt == null ? quantitative(data, basis, manifest, warnings) : 1;
        int df = n - basis.size();
        double[] y = data.y();
        var scales = new LinkedHashMap<String,Double>();
        byte[] packed = new byte[(int)((bed.sampleKeys().size() + 3L) / 4)];
        double[] g = new double[n];
        long tested = 0, total = 0, imputed = 0;
        var header = new ArrayList<>(List.of("CHROM", "GENPOS", "ID", "ALLELE0",
                "ALLELE1", "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P"));
        if (bt != null) header.addAll(List.of("SCORE_LOG10P", "CORRECTION"));
        try (var bytes = new BufferedInputStream(Files.newInputStream(bed.files().get(0)));
             var variants = Files.newBufferedReader(bed.files().get(1));
             var result = VariantScoreAnalysis.output(dir, "results.tsv", header.toArray(String[]::new));
             var audit = build == null ? null : VariantScoreAnalysis.output(dir, "x-variants.tsv",
                     "CHROM", "GENPOS", "ID", "REGION", "N_OBSERVED", "N_MALE", "N_HET_MALE", "AN",
                     "AC", "MAC", "A1FREQ", "MEAN_DOSAGE");
             var excluded = VariantScoreAnalysis.output(dir, "excluded.tsv", "CHROM", "GENPOS", "ID",
                     "N_OBSERVED", "MAC", "REASON")) {
            bytes.skipNBytes(3); // magic and length already checked by RegenieInputs
            for (String row; (row = variants.readLine()) != null;) {
                total++;
                String[] v = row.strip().split("\\s+");
                boolean isX = v[0].equals("23") || v[0].equals("X") || v[0].equals("chrX") || v[0].equals("chr23");
                int chr = isX ? 23 : Integer.parseInt(v[0]);
                int pos = Integer.parseInt(v[3]);
                String key = Integer.toString(chr);
                if ((!isX && (chr < 1 || chr > 22 || !v[0].equals(key))) || pos < 1
                        || v[4].equals(v[5]) || unknown(v[4]) || unknown(v[5]))
                    throw new IOException("Require autosome 1-22 or X, positive position and distinct alleles at BIM row " + total);
                if (chr == 23 && build == null)
                    throw new IOException("Supply --genome-build b37 or b38 for chromosome X and LOCO row 23");
                double[] residual = data.predictions().get(chr);
                if (residual == null) throw new IOException("Missing LOCO chromosome " + chr);
                // For quantitative tests subtract the standardized LOCO prediction once.
                Double sr = scales.get(key);
                if (bt == null && sr == null) {
                    sr = residualScale(residual, y, df, key);
                    scales.put(key, sr);
                }
                if (bytes.readNBytes(packed, 0, packed.length) != packed.length)
                    throw new IOException("Truncated BED at variant " + v[1]);
                int observed = 0;
                long ac = 0;
                for (int i = 0; i < n; i++) {
                    int j = data.indices()[i];
                    int count = dosage(packed, j, first);
                    if (count < 0) { g[i] = Double.NaN; continue; }
                    g[i] = count;
                    ac += count;
                    observed++;
                }
                double mac = Math.min(ac, 2L * observed - ac);
                double mean = (double) ac / observed;
                double frequency = mean / 2;
                if (chr == 23) {
                    var counts = RegenieX.code(build, pos, profile, skip, data.sex(), g);
                    xRows++;
                    maleHets += counts.maleHeterozygotes();
                    mac = counts.mac();
                    mean = counts.meanDosage();
                    frequency = counts.frequency();
                    audit.printRecord(chr, v[3], v[1], counts.region(), observed, counts.males(),
                            counts.maleHeterozygotes(), counts.alleleNumber(), counts.alleleCount(), mac,
                            observed == 0 ? "NA" : frequency, observed == 0 ? "NA" : mean);
                }
                String macText = mac == (long) mac ? Long.toString((long) mac) : Double.toString(mac);
                if (mac == 0 || mac < minMac) {
                    excluded.printRecord(chr, v[3], v[1], observed, macText,
                            observed == 0 ? "NO_CALLS" : mac == 0 ? "MONOMORPHIC" : "LOW_MAC");
                    continue;
                }
                if (observed < n)
                    for (int i = 0; i < n; i++) if (Double.isNaN(g[i])) g[i] = mean;
                if (bt != null) {
                    var value = bt.test(chr, residual, g, mac, mean > 1);
                    if (value.reason() != null) {
                        excluded.printRecord(chr, v[3], v[1], observed, macText, value.reason());
                        continue;
                    }
                    result.printRecord(chr, v[3], v[1], v[first ? 4 : 5], v[first ? 5 : 4], frequency,
                            observed, "ADD", value.beta(), value.se(), value.chisq(), value.logP(),
                            value.scoreLogP(), value.method());
                    imputed += n - observed;
                    tested++;
                    continue;
                }
                Score value = score(g, basis, residual, sy, sr, v[1]);
                if (value == null) {
                    excluded.printRecord(chr, v[3], v[1], observed, macText, "NO_RESIDUAL_VARIANCE");
                    continue;
                }
                result.printRecord(chr, v[3], v[1], v[first ? 4 : 5], v[first ? 5 : 4], frequency,
                        observed, "ADD", value.beta, value.se, value.chisq, value.logP);
                imputed += n - observed;
                tested++;
            }
            if (bytes.read() != -1 || total != bed.variants()) throw new IOException("Inconsistent BED/BIM lengths");
        }
        if (xRows != 0) {
            int males = 0, unknown = 0;
            for (byte sex : data.sex()) {
                if (sex == 1) males++;
                if (sex == 0) unknown++;
            }
            manifest.put("x_variants", xRows);
            manifest.put("x_profile", profile);
            manifest.put("x_build", build);
            manifest.put("skip_dosage_compensation", skip);
            manifest.put("x_male_heterozygotes", maleHets);
            manifest.put("complete_male", males);
            manifest.put("complete_unknown_sex", unknown);
            warnings.add("CHROMOSOME X. Verify FAM sex, assembly, diploid BED coding and LOCO row 23. "
                    + "Review x-variants.tsv for allele counts, reported frequency and model dosage.");
            if (profile.equals("2.2.4") || profile.equals("3.1.1"))
                warnings.add("LEGACY X. Male allele counts use one copy across all of X including PAR. Verify --x-profile.");
            if (unknown > 0) warnings.add("UNKNOWN SEX. " + unknown
                    + " complete samples have FAM code 0. Treated as diploid. Check sex QC before interpretation.");
            if (maleHets > 0) warnings.add("MALE HETEROZYGOTES. Retained " + maleHets
                    + " calls under single-copy counting. Check ploidy and x-variants.tsv before interpretation.");
        } else if (options.containsKey("x-profile") || options.containsKey("skip-dosage-comp")) {
            throw new IOException("X-specific settings requested without chromosome X variants");
        } else if (build != null) {
            Files.delete(dir.resolve("x-variants.tsv"));
        }
        if (tested == 0) throw new IOException(bt == null ? "No testable variants. Check MAC, genotype calls and covariates" : "No testable binary variants. Check MAC, calls, covariates and Firth convergence");
        if (total != tested) warnings.add("EXCLUDED " + (total - tested) + " VARIANTS. Review excluded.tsv and verify MAC and covariates.");
        if (imputed > 0) warnings.add("MISSING GENOTYPES. Mean-imputed " + imputed
                + " calls across tested variants. Verify call-rate QC before interpretation.");
        if (bt == null) manifest.put("loco_scales", scales);
        else bt.finish(manifest, warnings);
        manifest.put("tested", tested);
        manifest.put("excluded", total - tested);
        manifest.put("mean_imputed_calls", imputed);
    }

    static int dosage(byte[] packed, int j, boolean first) {
        int bits = (packed[j / 4] >>> (2 * (j % 4))) & 3;
        if (bits == 1) return -1;
        int a1 = bits == 0 ? 2 : bits == 2 ? 1 : 0;
        return first ? 2 - a1 : a1;
    }

    /** Mutates the LOCO vector. Compute once per chromosome. */
    static double residualScale(double[] residual, double[] y, int df, String chromosome) throws IOException {
        for (int i = 0; i < y.length; i++) residual[i] = y[i] - residual[i];
        double sr = norm(residual) / Math.sqrt(df);
        if (!(sr > 0) || !Double.isFinite(sr)) throw new IOException("Invalid LOCO residual scale on " + chromosome);
        return sr;
    }

    record Score(double beta, double se, double chisq, double logP) {}

    /** Projects an imputed dosage vector in place. Null means no residual variation. */
    static Score score(double[] g, List<double[]> basis, double[] residual, double sy, double sr,
                       String id) throws IOException {
        project(g, basis);
        double length = norm(g);
        if (length <= 1e-10 * Math.sqrt(g.length)) return null;
        double z = dot(g, residual) / (length * sr);
        double se = sy * sr / length;
        double beta = z * se;
        double logP = -(Math.log(2) + Normal.cumulative(-Math.abs(z), 0, 1, true, true)) / Math.log(10);
        if (!Double.isFinite(z*z) || !Double.isFinite(beta) || !Double.isFinite(logP)
                || !Double.isFinite(se) || !(se > 0))
            throw new IOException("Invalid score for " + id);
        return new Score(beta, se, z*z, Math.max(0, logP));
    }

    static boolean unknown(String allele) {
        return allele.equals(".") || allele.equals("0") || allele.contains(",");
    }

    /** Modified Gram-Schmidt with a second pass. Never silently discard a fitted column. */
    static List<double[]> basis(List<double[]> columns, int n) throws IOException {
        if (n <= columns.size() + 2) throw new IOException("Need at least two residual degrees of freedom");
        var q = new ArrayList<double[]>();
        double[] intercept = new double[n];
        Arrays.fill(intercept, 1 / Math.sqrt(n));
        q.add(intercept);
        for (double[] c : columns) {
            shift(c);
            double before = norm(c);
            project(c, q);
            project(c, q);
            double length = norm(c);
            if (!(length > 1e-10 * before) || !Double.isFinite(length))
                throw new IOException("Constant or dependent covariate. Supply a full-rank design matching step 1");
            for (int i = 0; i < n; i++) c[i] /= length;
            q.add(c);
        }
        return q;
    }

    private static void shift(double[] values) {
        double origin = values[0];
        for (int i = 0; i < values.length; i++) values[i] -= origin;
    }

    static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += a[i] * b[i];
        return sum;
    }

    private static double norm(double[] v) { return Math.sqrt(dot(v, v)); }

    static void project(double[] v, List<double[]> basis) {
        for (double[] q : basis) {
            double coeff = dot(q, v);
            for (int i = 0; i < v.length; i++) v[i] -= coeff * q[i];
        }
    }

    private static void rankNormal(double[] y) {
        Integer[] order = new Integer[y.length];
        for (int i = 0; i < y.length; i++) order[i] = i;
        Arrays.sort(order, Comparator.comparingDouble(i -> y[i]));
        for (int first = 0, end; first < y.length; first = end) {
            end = first + 1;
            while (end < y.length && y[order[first]] == y[order[end]]) end++;
            double rank = first + (end - first + 1) / 2.0;
            double score = Normal.quantile((rank - 0.375) / (y.length + 0.25), 0, 1, true, false);
            for (int i = first; i < end; i++) y[order[i]] = score;
        }
    }
}

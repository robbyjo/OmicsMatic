/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;
import static org.jlinalg.cli.RegenieQt.*;

/** One BED pass and separate quantitative or logistic tests, REGENIE 4.1.3. */
final class RegenieMulti {
    private RegenieMulti() {}

    private static final class Fit {
        final RegenieMultiData.Trait trait;
        final int df;
        final RegenieMultiBt binary;
        final double sy;
        final Map<Integer,Double> scales = new LinkedHashMap<>();
        long tested;

        Fit(RegenieMultiData.Trait trait, RegenieMultiData data, boolean rint, Map<String,String> btOptions,
                Map<String,Object> details, List<String> warnings) throws IOException {
            this.trait = trait;
            double[] y = trait.y();
            df = y.length - data.basis().size();
            if (btOptions != null) {
                binary = new RegenieMultiBt(btOptions, data, trait, details, warnings);
                sy = 1;
                return;
            }
            binary = null;
            if (y.length == data.indices().length) {
                var full = new RegenieQtData(data.indices(), y, List.of(), trait.predictions(), rint);
                sy = quantitative(full, data.basis(), details, warnings);
                if (sy < 1e-6) throw new IOException("Check phenotype scale for " + trait.name());
            } else {
                if (Arrays.stream(y).allMatch(v -> v == y[0]))
                    throw new IOException("Constant observed phenotype for " + trait.name());
                if (Arrays.stream(y).distinct().limit(3).count() < 3)
                    warnings.add("FEW TRAIT VALUES. Verify quantitative testing for " + trait.name());
                if (rint) rankNormal(y);
                // Rank observed responses only. A shift on just these rows would change the
                // projection on the union. Keep missing rows zero until after projection.
                double[] padded = new double[data.indices().length];
                for (int k = 0; k < y.length; k++) padded[trait.observed()[k]] = y[k];
                project(padded, data.basis());
                for (int k = 0; k < y.length; k++) y[k] = padded[trait.observed()[k]];
                sy = Math.sqrt(dot(y, y) / df);
                if (!Double.isFinite(sy) || sy < 1e-6)
                    throw new IOException("Check residual variation and phenotype scale for " + trait.name());
                for (int k = 0; k < y.length; k++) y[k] /= sy;
                details.put("residual_df", df);
                details.put("phenotype_scale", sy);
            }
            details.put("samples", y.length);
            details.put("loco_scales", scales);
        }

        double[] residuals(int chr) throws IOException {
            double[] r = trait.predictions().get(chr);
            if (r == null) throw new IOException("Missing LOCO chromosome " + chr + " for " + trait.name());
            if (binary != null) return r; // Unscaled logit offset
            if (!scales.containsKey(chr)) scales.put(chr, residualScale(r, trait.y(), df, Integer.toString(chr)));
            return r;
        }

        Score evaluate(double[] raw, double[] projected, double[] r, boolean sparse, int chr, String id)
                throws IOException {
            double num = 0, ss = 0;
            int[] observed = trait.observed();
            for (int k = 0; k < observed.length; k++) {
                double v = projected[observed[k]];
                num += r[k] * v;
                ss += v * v;
            }
            // A fitted contribution outside the trait cannot make a collinear marker testable.
            if (ss <= 1e-20 * observed.length) return null;
            if (sparse && observed.length != raw.length) {
                // Step2_Models.cpp sparse path uses the full fitted sum of squares.
                // Add fitted contributions on unobserved rows without subtracting near-equal norms.
                int k = 0;
                for (int i = 0; i < raw.length; i++) {
                    if (k < observed.length && observed[k] == i) { k++; continue; }
                    double fitted = raw[i] - projected[i];
                    ss += fitted * fitted;
                }
            }
            double length = Math.sqrt(ss);
            return statistic(num, length, sy, scales.get(chr), id);
        }
    }

    static void run(Map<String,String> o, RegenieInputs.Genotypes bed, boolean first, double minMac,
            Path dir, Map<Path,String> hashes, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var data = RegenieMultiData.read(o, bed, dir, hashes, manifest, warnings);
        boolean binary = RegenieQtData.binary(o);
        int n = data.indices().length;
        var fits = new ArrayList<Fit>();
        var summary = new LinkedHashMap<String,Object>();
        for (var trait : data.traits()) {
            var details = new LinkedHashMap<String,Object>();
            fits.add(new Fit(trait, data, (boolean)manifest.get("rint"), binary ? o : null, details, warnings));
            summary.put(trait.name(), details);
        }
        manifest.put("engine", "Java REGENIE 4.1.3 multi-trait additive "
                + (binary ? "binary" : "quantitative") + " step 2");
        manifest.put("genotype_samples", bed.sampleKeys().size());
        manifest.put("variants", bed.variants());
        manifest.put("traits", summary);
        byte[] packed = new byte[(int)((bed.sampleKeys().size() + 3L) / 4)];
        double[] g = new double[n], projected = binary ? null : new double[n];
        var fields = new ArrayList<>(List.of("TRAIT", "CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1",
                "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P"));
        if (binary) fields.addAll(List.of("SCORE_LOG10P", "CORRECTION"));
        String[] columns = binary
                ? new String[]{"TRAIT", "N", "CASES", "CONTROLS", "TESTED", "EXCLUDED", "FIRTH_CORRECTED", "FIRTH_FAILED"}
                : new String[]{"TRAIT", "N", "TESTED", "EXCLUDED"};
        int[] calls = new int[n];
        long total = 0, imputed = 0, sparseCount = 0, tested = 0;
        try (var bytes = new BufferedInputStream(Files.newInputStream(bed.files().get(0)));
             var variants = Files.newBufferedReader(bed.files().get(1));
             var result = VariantScoreAnalysis.output(dir, "results.tsv", fields.toArray(String[]::new));
             var excluded = VariantScoreAnalysis.output(dir, "excluded.tsv", "TRAIT", "CHROM", "GENPOS", "ID", "REASON");
             var counts = VariantScoreAnalysis.output(dir, "traits.tsv", columns)) {
            bytes.skipNBytes(3);
            for (String row; (row = variants.readLine()) != null;) {
                String[] v = row.strip().split("\\s+");
                String id = v[1], a = v[4], b = v[5];
                if (!v[0].matches("[1-9]|1[0-9]|2[0-2]") || Integer.parseInt(v[3]) < 1
                        || a.equals(b) || unknown(a) || unknown(b))
                    throw new IOException("Require autosomes 1-22, positive position and distinct alleles at " + id);
                int chr = Integer.parseInt(v[0]), pos = Integer.parseInt(v[3]);
                if (bytes.readNBytes(packed, 0, packed.length) != packed.length)
                    throw new IOException("Truncated BED at " + id);
                total++;
                int observed = 0, nonzero = 0;
                long sum = 0;
                for (int i = 0; i < n; i++) {
                    calls[i] = dosage(packed, data.indices()[i], first);
                    if (calls[i] < 0) continue;
                    sum += calls[i];
                    observed++;
                }
                double mean = observed == 0 ? 0 : (double)sum / observed;
                boolean flip = binary && mean > 1;
                for (int i = 0; i < n; i++) {
                    g[i] = calls[i] < 0 ? mean : calls[i];
                    if (g[i] != (flip ? 2 : 0)) nonzero++;
                }
                boolean sparse = nonzero <= data.stratumSize() / 2;
                if (sparse) sparseCount++;
                if (!binary) {
                    System.arraycopy(g, 0, projected, 0, n);
                    project(projected, data.basis());
                }
                boolean used = false;
                for (Fit fit : fits) {
                    String name = fit.trait.name();
                    double[] r = fit.residuals(chr);
                    long ac = 0;
                    int called = 0;
                    for (int index : fit.trait.observed()) {
                        if (calls[index] < 0) continue;
                        ac += calls[index];
                        called++;
                    }
                    long mac = Math.min(ac, 2L * called - ac);
                    String reason = called == 0 ? "NO_CALLS" : mac == 0 ? "MONOMORPHIC" : mac < minMac ? "LOW_MAC" : null;
                    if (reason == null) {
                        double freq = (double)ac / (2L * called);
                        if (binary) {
                            var value = fit.binary.test(chr, r, g, mac, flip, sparse);
                            reason = value.reason();
                            if (reason == null)
                                result.printRecord(name, chr, pos, id, first ? a : b, first ? b : a, freq, called,
                                        "ADD", value.beta(), value.se(), value.chisq(), value.logP(),
                                        value.scoreLogP(), value.method());
                        } else {
                            Score value = fit.evaluate(g, projected, r, sparse, chr, id);
                            if (value == null) reason = "NO_RESIDUAL_VARIANCE";
                            else result.printRecord(name, chr, pos, id, first ? a : b, first ? b : a, freq,
                                    called, "ADD", value.beta(), value.se(), value.chisq(), value.logP());
                        }
                        if (reason == null) {
                            fit.tested++;
                            tested++;
                            used = true;
                            continue;
                        }
                    }
                    excluded.printRecord(name, chr, pos, id, reason);
                }
                if (used) imputed += n - observed;
            }
            if (total != bed.variants() || bytes.read() != -1) throw new IOException("Inconsistent BED and BIM counts");
            for (Fit fit : fits) {
                if (fit.tested == 0) throw new IOException("No testable variants for " + fit.trait.name()
                        + ". Check MAC, genotype calls and covariates");
                if (binary) fit.binary.finish(counts, fit.tested, total - fit.tested, warnings);
                else counts.printRecord(fit.trait.name(), fit.trait.y().length, fit.tested, total - fit.tested);
            }
        }
        long rejected = total * fits.size() - tested;
        manifest.put("tested", tested);
        manifest.put("excluded", rejected);
        manifest.put("sparse_variants", sparseCount);
        manifest.put("mean_imputed_calls", imputed);
        if (rejected > 0) warnings.add("EXCLUDED " + rejected + " TRAIT-VARIANT PAIRS. Review excluded.tsv and check MAC and covariates.");
        if (imputed > 0) warnings.add("MISSING GENOTYPES. Mean-imputed " + imputed
                + " union calls across tested variants. Verify call rates and observed per-trait N.");
    }
}

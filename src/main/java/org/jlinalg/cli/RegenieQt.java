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

/** REGENIE step-2 score test for PLINK hard calls or BGEN probabilities on autosomes and X. */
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
                throw new IOException("--allele-order must specify the first or last genotype allele as reference");
            double mac = number(o, "min-mac", -1);
            if (!Double.isFinite(mac) || mac < 0) throw new IOException("Specify a nonnegative --min-mac");
            Path prefix = Path.of(required(o, "genotypes")).toAbsolutePath().normalize();
            var hashes = new LinkedHashMap<Path,String>();
            String format = o.getOrDefault("format", "bed");
            boolean bgen = format.equals("bgen");
            if (!bgen && (o.containsKey("panel-qc") || o.containsKey("info-gt")))
                throw new IOException("--panel-qc and --info-gt require --format bgen");
            if (burden || joint || vc) {
                if (o.containsKey("format") || o.containsKey("min-info") || o.containsKey("sample"))
                    throw new IOException("Native gene tests require BED. BGEN options apply to qt-java and bt-java only");
            } else if (!bgen && !format.equals("bed"))
                throw new IOException("Specify --format bed or bgen for this single-marker test");
            if (!bgen && (o.containsKey("min-info") || o.containsKey("sample")))
                throw new IOException("--min-info and --sample require --format bgen");
            if (bgen && mac < 0.5) throw new IOException("BGEN tests require --min-mac of at least 0.5");
            Path sample = o.containsKey("sample") ? Path.of(required(o, "sample")).toAbsolutePath().normalize() : null;
            if (sample != null) {
                var pin = AnalysisFileSupport.Pin.read(sample);
                hashes.put(pin.path(), pin.sha256());
            }
            for (String suffix : bgen ? List.of("") : List.of(".bed", ".bim", ".fam")) {
                var pin = AnalysisFileSupport.Pin.read(Path.of(prefix + suffix));
                hashes.put(pin.path(), pin.sha256());
            }
            var bed = RegenieInputs.inspect(format, prefix, sample);
            manifest.put("genotype_format", format);
            manifest.put("reference_allele", order);
            manifest.put("min_mac", mac);
            if (("qt-java".equals(o.get("method")) || "bt-java".equals(o.get("method")))
                    && required(o, "phenotype-columns").contains(",")) {
                RegenieMulti.run(o, bed, order.equals("first"), mac, dir, hashes, manifest, warnings);
            } else {
                var trait = joint ? RegenieGene.traitOptions(o) : vc ? RegenieVc.traitOptions(o)
                        : burden && binary ? RegenieBtBurden.traitOptions(o)
                        : burden ? RegenieMasks.traitOptions(o) : o;
                if (burden || vc || joint) RegenieFive.prepare(o, trait);
                var panel = RegenieImputation.read(o, bed, hashes, manifest, warnings);
                var data = RegenieQtData.read(trait, bed, dir, hashes, warnings, panel);
                manifest.put("engine", joint ? "Java REGENIE quantitative RGC gene tests"
                        : vc ? "Java REGENIE quantitative variance-component tests"
                        : binary && burden ? "Java REGENIE binary burden step 2"
                        : burden ? "Java REGENIE quantitative burden step 2"
                        : "Java REGENIE " + (binary ? "binary" : "quantitative") + " "
                        + o.getOrDefault("test", "additive") + " single-variant step 2");
                manifest.put("rint", data.rint());
                manifest.put("genotype_samples", bed.sampleKeys().size());
                manifest.put("complete_samples", data.indices().length);
                manifest.put("variants", bed.variants());
                if (joint) {
                    RegenieGene.run(o, bed, data, order.equals("first"), mac, dir, hashes, manifest, warnings);
                } else if (vc) {
                    RegenieVc.run(o, bed, data, order.equals("first"), mac, dir, hashes, manifest, warnings);
                } else if (burden) {
                    var masks = o.containsKey("five-votes")
                            ? RegenieFive.read(o, bed, hashes, dir, manifest, warnings)
                            : RegenieMasks.read(o, bed, hashes, warnings);
                    RegenieBurden.run(masks, bed, data, order.equals("first"), mac, dir, manifest, warnings, null, binary ? o : null);
                } else test(bed, data, order.equals("first"), mac, dir, manifest, warnings, o, panel);
            }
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
            Map<String,String> options, RegenieImputation panel) throws IOException {
        var binary = RegenieQtData.binary(options) ? options : null;
        String build = options.get("genome-build");
        String profile = options.getOrDefault("x-profile", "4.1.3");
        boolean skip = bool(options, "skip-dosage-comp", false);
        if (!RegenieX.PROFILES.contains(profile) || skip && !profile.equals("4.1.3"))
            throw new IOException("Check --x-profile. Only 4.1.3 supports --skip-dosage-comp true");
        boolean bgen = bed.format().equals("bgen");
        boolean strict = options.containsKey("info-gt");
        if (strict && options.containsKey("min-info"))
            throw new IOException("Choose either --info-gt or --min-info for the trait-specific INFO filter");
        double minInfo = strict ? number(options, "info-gt", 0)
                : options.containsKey("min-info") ? number(options, "min-info", 0) : Double.NEGATIVE_INFINITY;
        if (strict) {
            if (!(minInfo >= 0 && minInfo <= 1)) throw new IOException("Specify --info-gt between 0 and 1");
            manifest.put("info_gt", minInfo);
        }
        if (options.containsKey("min-info")) {
            if (!(minInfo >= 0 && minInfo <= 1)) throw new IOException("Specify --min-info between 0 and 1");
            manifest.put("min_info", minInfo);
        }
        long xRows = 0, maleHets = 0, negativeInfo = 0, belowInfo = 0;
        int n = data.indices().length;
        var basis = basis(data.covariates(), n);
        var model = RegenieNonAdditive.read(options, skip, bgen, n, manifest, warnings);
        var bt = binary == null ? null : new RegenieBt(binary, data, basis, manifest, warnings);
        double sy = bt == null ? quantitative(data, basis, manifest, warnings) : 1;
        int df = n - basis.size();
        double[] y = data.y();
        var scales = new LinkedHashMap<String,Double>();
        double[] variance = bgen ? new double[n] : null;
        byte[] packed = bgen ? null : new byte[(int)((bed.sampleKeys().size() + 3L) / 4)];
        double[] g = new double[n];
        long tested = 0, total = 0, imputed = 0;
        var header = new ArrayList<>(List.of("CHROM", "GENPOS", "ID", "ALLELE0",
                "ALLELE1", "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P"));
        if (bt != null) header.addAll(List.of("SCORE_LOG10P", "CORRECTION"));
        var rejected = new ArrayList<>(List.of("CHROM", "GENPOS", "ID", "N_OBSERVED", "MAC", "REASON"));
        if (bgen) {
            header.add(header.indexOf("N"), "INFO");
            rejected.add(rejected.indexOf("REASON"), "INFO");
        }
        try (var probabilities = bgen ? new RegenieBgen(bed) : null;
             var bytes = bgen ? null : new BufferedInputStream(Files.newInputStream(bed.files().get(0)));
             var variants = bgen ? null : Files.newBufferedReader(bed.files().get(1));
             var result = VariantScoreAnalysis.output(dir, "results.tsv", header.toArray(String[]::new));
             var audit = build == null ? null : VariantScoreAnalysis.output(dir, "x-variants.tsv",
                     "CHROM", "GENPOS", "ID", "REGION", "N_OBSERVED", "N_MALE", "N_HET_MALE", "AN",
                     "AC", "MAC", "A1FREQ", "MEAN_DOSAGE");
             var decisions = panel == null ? null : panel.open();
             var selection = panel == null ? null : panel.audit(dir);
             var inheritance = model == null ? null : model.open(dir);
             var doses = bgen ? RegenieDosage.open(dir, bt != null) : null;
             var excluded = VariantScoreAnalysis.output(dir, "excluded.tsv", rejected.toArray(String[]::new))) {
            if (!bgen) bytes.skipNBytes(3); // magic and length checked by RegenieInputs
            while (true) {
                RegenieBgen.Marker marker = null;
                int chr, pos;
                String id, a, b;
                if (bgen) {
                    marker = probabilities.next(data.indices(), first, g, variance, model,
                            panel != null && panel.bySnpId());
                    if (marker == null) break;
                    chr = RegenieDosage.chromosome(marker.chrom());
                    pos = marker.position();
                    id = marker.selectedId(panel != null && panel.bySnpId());
                    a = marker.first();
                    b = marker.second();
                    if (chr == 23 && data.sex()[0] < 0)
                        throw new IOException("Chromosome X requires --sample with sex in column 4");
                } else {
                    String row = variants.readLine();
                    if (row == null) break;
                    String[] v = row.strip().split("\\s+");
                    boolean isX = Set.of("23", "X", "chrX", "chr23").contains(v[0]);
                    chr = isX ? 23 : Integer.parseInt(v[0]);
                    pos = Integer.parseInt(v[3]);
                    id = v[1];
                    a = v[4];
                    b = v[5];
                    if (!isX && (chr < 1 || chr > 22 || !v[0].equals(Integer.toString(chr))) || pos < 1
                            || a.equals(b) || unknown(a) || unknown(b))
                        throw new IOException("Require autosome 1-22 or X, positive position and distinct alleles at BIM row " + (total + 1));
                    if (bytes.readNBytes(packed, 0, packed.length) != packed.length)
                        throw new IOException("Truncated BED at variant " + id);
                    for (int i = 0; i < n; i++) {
                        int count = dosage(packed, data.indices()[i], first);
                        g[i] = count < 0 ? Double.NaN : count;
                    }
                }
                total++;
                String key = Integer.toString(chr);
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
                int observed = 0;
                double ac = 0;
                for (double call : g) {
                    if (Double.isNaN(call)) continue;
                    ac += call;
                    observed++;
                }
                double mac = Math.min(ac, 2L * observed - ac);
                double mean = ac / observed;
                double frequency = mean / 2;
                RegenieX.Counts counts = null;
                if (chr == 23) {
                    counts = bgen ? RegenieX.expected(build, pos, profile, skip, data.sex(), g)
                                  : RegenieX.code(build, pos, profile, skip, data.sex(), g);
                    xRows++;
                    maleHets += counts.maleHeterozygotes();
                    mac = counts.mac();
                    mean = counts.meanDosage();
                    frequency = counts.frequency();
                    audit.printRecord(chr, pos, id, counts.region(), observed, counts.males(),
                            bgen ? "NA" : counts.maleHeterozygotes(), counts.alleleNumber(), counts.alleleCount(),
                            mac, RegenieDosage.field(frequency), RegenieDosage.field(mean));
                }
                double info = Double.NaN;
                if (bgen) {
                    info = RegenieDosage.audit(doses, chr, marker, id, observed, ac, mac, frequency, mean, counts,
                            skip, data, g, variance, bt != null);
                    if (info < 0) negativeInfo++;
                }
                boolean panelRejected = panel != null && !panel.accept(decisions, selection, marker, id, observed, mac, info);
                String reason = panelRejected ? "PANEL_QC" : observed == 0 ? "NO_CALLS" : mac == 0 ? "MONOMORPHIC"
                        : mac < minMac ? "LOW_MAC" : (strict ? info <= minInfo : info < minInfo) ? "LOW_INFO" : null;
                if ("LOW_INFO".equals(reason)) belowInfo++;
                if (model != null) {
                    String rejection = model.recode(inheritance, chr, pos, id, first ? b : a, g, observed,
                            bgen ? marker.bits() : 0, counts, data.sex());
                    if (reason == null) reason = rejection;
                    mean = model.mean();
                }
                if (reason == null) {
                    if (observed < n)
                        for (int i = 0; i < n; i++) if (Double.isNaN(g[i])) g[i] = mean;
                    var record = new ArrayList<>(List.<Object>of(chr, pos, id, first ? a : b, first ? b : a, frequency));
                    // Keep the original unrounded value in the audit even when masked on output.
                    if (bgen) record.add(info < 0 && !profile.equals("2.2.4") ? "NA" : info);
                    record.add(observed);
                    record.add(model == null ? "ADD" : model.label());
                    if (bt != null) {
                        var value = bt.test(chr, residual, g, mac, model == null && mean > 1);
                        reason = value.reason();
                        if (reason == null) record.addAll(List.of(value.beta(), value.se(), value.chisq(),
                                value.logP(), value.scoreLogP(), value.method()));
                    } else {
                        Score value = score(g, basis, residual, sy, sr, id);
                        if (value == null) reason = "NO_RESIDUAL_VARIANCE";
                        else record.addAll(List.of(value.beta, value.se, value.chisq, value.logP));
                    }
                    if (reason == null) {
                        result.printRecord(record.toArray());
                        imputed += n - observed;
                        tested++;
                        continue;
                    }
                }
                String macText = mac == (long) mac ? Long.toString((long) mac) : Double.toString(mac);
                if (bgen) excluded.printRecord(chr, pos, id, observed, macText, RegenieDosage.field(info), reason);
                else excluded.printRecord(chr, pos, id, observed, macText, reason);
            }
            if (total != bed.variants() || !bgen && bytes.read() != -1)
                throw new IOException("Inconsistent genotype and variant counts");
        }
        if (bgen) {
            if (profile.equals("2.2.4"))
                warnings.add("REGENIE 2.2.4 BGEN. Its Oxford header handling shifts sex flags by two rows. "
                        + "Java uses each sample's actual sex. Check X allele counts and sex-stratified cohorts "
                        + "against the intended sample roster before comparing with legacy results.");
            if (panel != null) panel.finish(manifest, warnings);
            manifest.put("negative_info", negativeInfo);
            manifest.put("excluded_low_info", belowInfo);
            warnings.add("BGEN DOSAGES. Check sample order, reference allele and INFO in dosages.tsv. "
                    + "Counts use unrounded probabilities. Verify cohort QC and the chosen MAC and INFO filters.");
            if (negativeInfo > 0) warnings.add("NEGATIVE INFO at " + negativeInfo
                    + " markers before filtering. Review the raw values in dosages.tsv. "
                    + "Specify --min-info explicitly to exclude low-information variants.");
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
            if (!bgen) manifest.put("x_male_heterozygotes", maleHets);
            manifest.put("complete_male", males);
            manifest.put("complete_unknown_sex", unknown);
            if (bgen) warnings.add("CHROMOSOME X. Verify Oxford sex, assembly, diploid BGEN encoding and LOCO row 23. "
                    + "Review x-variants.tsv. A dosage of one cannot establish a male heterozygote.");
            else warnings.add("CHROMOSOME X. Verify FAM sex, assembly, diploid BED coding and LOCO row 23. "
                    + "Review x-variants.tsv for allele counts, reported frequency and model dosage.");
            if (profile.equals("2.2.4") || profile.equals("3.1.1"))
                warnings.add("LEGACY X. Male allele counts use one copy across all of X including PAR. Verify --x-profile.");
            if (unknown > 0) warnings.add("UNKNOWN SEX. " + unknown
                    + " complete samples have unknown sex. Treated as diploid. Check sex QC before interpretation.");
            if (maleHets > 0) warnings.add("MALE HETEROZYGOTES. Retained " + maleHets
                    + " calls under single-copy counting. Check ploidy and x-variants.tsv before interpretation.");
        } else if (options.containsKey("x-profile") || options.containsKey("skip-dosage-comp")) {
            throw new IOException("X-specific settings requested without chromosome X variants");
        } else if (build != null) {
            Files.delete(dir.resolve("x-variants.tsv"));
        }
        if (model != null) {
            model.finish(xRows, warnings);
            if (tested == 0) throw new IOException("No testable " + model.label()
                    + " variants. Check ALLELE1, --require-minor, homozygotes, MAC, INFO and residual variation");
        }
        if (tested == 0 && bgen)
            throw new IOException("No testable BGEN variants. Check panel decisions, INFO, MAC, missingness, covariates and fit diagnostics");
        if (tested == 0) throw new IOException(bt == null ? "No testable variants. Check MAC, genotype calls and covariates" : "No testable binary variants. Check MAC, calls, covariates and Firth convergence");
        if (total != tested) warnings.add("EXCLUDED " + (total - tested) + " VARIANTS. Review excluded.tsv and verify filters and covariates.");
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
        return statistic(dot(g, residual), length, sy, sr, id);
    }

    static Score statistic(double numerator, double length, double sy, double sr, String id) throws IOException {
        double z = numerator / (length * sr);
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

    static void rankNormal(double[] y) {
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

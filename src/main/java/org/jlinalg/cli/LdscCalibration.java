/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import jdistlib.Normal;

/** Fit or supply one inflation correction per GWAS, then stream the target statistics. */
final class LdscCalibration {
    private LdscCalibration() {}
    static final Set<String> OPTIONS = Set.of("models","input","panel","out");
    static final String HELP = """
            ldsc-tools calibrate --models FILE [--panel FILE] --input FILE --out NEW
              Study-specific GWAS calibration. Supply tab-separated files or gzip.
              Models: ANALYSIS POLICY INTERCEPT REFERENCE_VARIANTS BLOCKS TWO_STEP SCALE
              Panel:  ANALYSIS MARKER CHI2 LD WEIGHT_LD N RESIDUAL_BETA REFERENCE_BETA
              Input:  ANALYSIS MARKER BETA SE CHI2 [additional columns]
              POLICY as-estimated, inflate-only or report-only. INTERCEPT positive, fit or NA.
              SCALE positive multiplier, paired for a sensitivity fit or NA for unavailable.
              Use 1 to retain effect units. Fit requires a complete ordered reference panel.
              Paired scaling uses a through-origin slope. The UKB paper does not report its estimator.
              Read models.tsv, adjusted.tsv and WARNINGS.md. Restore missing files after SKIP3.
              After FAIL2 check identifiers, settings and complete panels. See docs/literature/ldsc-calibration.md.
            """;

    private static final String MODEL = "ANALYSIS\tPOLICY\tINTERCEPT\tREFERENCE_VARIANTS\tBLOCKS\tTWO_STEP\tSCALE";
    private static final String TARGET = "ANALYSIS\tMARKER\tBETA\tSE\tCHI2";
    private static final String[] OUTPUT = ("ANALYSIS MARKER BETA SE CHI2 ADJUSTED_BETA ADJUSTED_SE "
            + "ADJUSTED_CHI2 P NEG_LOG10_P Status Reason").split(" ");
    private static final String[] FIT = ("ANALYSIS INTERCEPT INTERCEPT_SE H2 H2_SE MEAN_CHI2 LAMBDA_GC SCALE "
            + "APPLIED PANEL_ROWS STEP1_ROWS POLICY SOURCE REFERENCE_VARIANTS BLOCKS TWO_STEP RATIO RATIO_SE "
            + "SCALE_SOURCE SUM_XY SUM_XX TARGET_ROWS SKIPPED Status Reason").split(" ");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");

    static boolean absent(String s) { return s.equals("NA") || s.equals("-") || s.equals("."); }
    static String identifier(String s) throws IOException {
        if (absent(s) || s.isBlank() || s.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
            throw new IOException("Supply a nonempty identifier without whitespace");
        return s;
    }
    static double number(String s,String name) throws IOException {
        if (!DECIMAL.matcher(s).matches()) throw new IOException("Expected a finite decimal for " + name);
        double x = PhmTables.number(s,name);
        if (Math.abs(x) < Double.MIN_NORMAL && new java.math.BigDecimal(s).signum() != 0)
            throw new IOException("Value below numeric range for " + name);
        return x;
    }
    static double positive(String s,String name) throws IOException {
        double x = number(s,name);
        if (x <= 0) throw new IOException("Expected a positive " + name);
        return x;
    }
    static Object cell(Object v) { return v == null ? "NA" : v; }

    static final class Model {
        final String id, policy;
        final boolean estimate, paired;
        Double reference, cutoff, intercept, scale, applied, interceptSe, h2, h2Se, mean, lambda, ratio, ratioSe;
        Double cross, squares;
        Integer blocks;
        int panelRows, stepOne;
        long total, skipped;
        String reason = "OK";

        Model(String[] v) throws IOException {
            id = identifier(v[0]);
            policy = v[1];
            if (!Set.of("as-estimated","inflate-only","report-only").contains(policy))
                throw new IOException("Unknown POLICY for " + id);
            estimate = v[2].equals("fit");
            paired = v[6].equals("paired");
            if (estimate) {
                reference = positive(v[3],"REFERENCE_VARIANTS");
                blocks = PhmTables.positive(v[4],"BLOCKS");
                if (!absent(v[5])) cutoff = positive(v[5],"TWO_STEP");
            } else {
                if (paired || !absent(v[3]) || !absent(v[4]) || !absent(v[5]))
                    throw new IOException("Panel settings and paired effects require INTERCEPT=fit for " + id);
                if (!absent(v[2])) intercept = positive(v[2],"INTERCEPT");
            }
            if (!paired && !absent(v[6])) scale = positive(v[6],"SCALE");
            if (policy.equals("report-only") && (scale == null || scale != 1))
                throw new IOException("Report-only requires SCALE=1 for " + id);
        }

        void resolve() {
            if (intercept == null) reason = "MISSING_INTERCEPT";
            else if (intercept <= 0) reason = "NONPOSITIVE_FIT";
            else if (scale == null) reason = "MISSING_SCALE";
            else applied = switch (policy) {
                case "as-estimated" -> intercept;
                case "inflate-only" -> Math.max(1,intercept);
                default -> 1.0;
            };
        }

        void write(VariantScoreAnalysis.TableWriter out) throws IOException {
            out.printRecord(id,cell(intercept),cell(interceptSe),cell(h2),cell(h2Se),cell(mean),cell(lambda),
                    cell(scale),cell(applied),panelRows,stepOne,policy,estimate ? "fit" : "supplied",
                    cell(reference),cell(blocks),cell(cutoff),cell(ratio),cell(ratioSe),paired ? "paired" : "supplied",
                    cell(cross),cell(squares),total,skipped,applied == null ? "SKIP" : "OK",reason);
        }
    }

    private static Map<String,Model> models(Path path) throws IOException {
        var result = new LinkedHashMap<String,Model>();
        try (var reader = FollowupSupport.textReader(path)) {
            if (!MODEL.equals(reader.readLine())) throw new IOException("Expected model header " + MODEL);
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = line.split("\t",-1);
                if (fields.length != 7) throw new IOException("Supply seven fields for each model");
                Model m = new Model(fields);
                if (result.putIfAbsent(m.id,m) != null) throw new IOException("Duplicate model " + m.id);
            }
        }
        if (result.isEmpty()) throw new IOException("Supply one or more models");
        return result;
    }

    static double checked(double x, boolean allowZero) throws IOException {
        if (!Double.isFinite(x) || (Math.abs(x) < Double.MIN_NORMAL && (x != 0 || !allowZero))) throw new IOException("Statistic outside numeric range");
        return x;
    }

    private static void adjust(Model model, String[] v, Object[] row) throws IOException {
        row[0] = model.id;
        row[1] = identifier(v[1]);
        Arrays.fill(row,2,10,"NA");
        boolean chiOnly = !absent(v[4]);
        boolean complete = chiOnly || (!absent(v[2]) && !absent(v[3]));
        double beta = 0, se = 0, raw = 0;
        if (chiOnly) {
            if (!absent(v[2]) || !absent(v[3])) throw new IOException("Choose CHI2 or BETA and SE");
            if (model.paired || (model.scale != null && model.scale != 1))
                throw new IOException("Effect scaling requires BETA and SE");
            raw = number(v[4],"CHI2");
            if (raw < 0) throw new IOException("Negative CHI2");
        } else {
            if (!absent(v[2])) row[2] = beta = number(v[2],"BETA");
            if (!absent(v[3])) row[3] = se = positive(v[3],"SE");
            if (complete) {
                double z = beta / se;
                raw = checked(z*z,beta == 0);
            }
        }
        if (complete) row[4] = raw;
        model.total++;
        if (model.applied == null || !complete) {
            model.skipped++;
            row[10] = "SKIP";
            row[11] = model.applied == null ? model.reason : "MISSING_TEST";
            return;
        }
        if (!chiOnly) {
            row[5] = checked(beta * model.scale, beta == 0);
            row[6] = checked(checked(se * model.scale,false) * Math.sqrt(model.applied), false);
        }
        double adjusted = checked(raw / model.applied, raw == 0);
        double logP = Math.min(0,Math.log(2) + Normal.cumulative(-Math.sqrt(adjusted),0,1,true,true));
        row[7] = adjusted;
        row[8] = Math.exp(checked(logP,true));
        row[9] = -logP / Math.log(10);
        row[10] = "OK";
        row[11] = "OK";
    }

    private static void stream(Path path,Path out,Map<String,Model> models) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String header = reader.readLine();
            if (header == null || !(header.equals(TARGET) || header.startsWith(TARGET + "\t")))
                throw new IOException("Begin the target table with " + TARGET);
            String[] names = header.split("\t",-1);
            var seen = new HashSet<>(List.of(OUTPUT));
            var columns = Arrays.copyOf(OUTPUT,OUTPUT.length + names.length - 5);
            for (int i = 5; i < names.length; i++) {
                if (!seen.add(identifier(names[i]))) throw new IOException("Duplicate or reserved column " + names[i]);
                columns[OUTPUT.length + i - 5] = names[i];
            }
            try (var writer = VariantScoreAnalysis.output(out,"adjusted.tsv",columns)) {
                String line;
                long count = 0;
                var row = new Object[columns.length];
                while ((line = reader.readLine()) != null) {
                    String[] v = line.split("\t",-1);
                    count++;
                    try {
                        if (v.length != names.length) throw new IOException("Inconsistent target fields");
                        Model m = models.get(v[0]);
                        if (m == null) throw new IOException("Unknown ANALYSIS " + v[0]);
                        adjust(m,v,row);
                        System.arraycopy(v,5,row,OUTPUT.length,v.length-5);
                        writer.printRecord(row);
                    } catch (IOException e) {
                        throw new IOException("Target line " + (count+1) + ". " + e.getMessage(),e);
                    }
                }
                if (count == 0) throw new IOException("Supply at least one target");
            }
        }
    }

    private static void verify(Impute5Original.Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
            throw new IOException("Input content changed during calibration");
        pin.check();
    }

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        var spec = PhmTables.input(opts,"models");
        var target = PhmTables.input(opts,"input");
        if (Files.isSameFile(spec.path(),target.path())) throw new IOException("Use separate input files");
        var models = models(spec.path());
        long fits = models.values().stream().filter(m -> m.estimate).count();
        if (fits > 0) {
            if (!opts.containsKey("panel"))
                throw new VariantScoreAnalysis.Unavailable("Supply --panel for all models with INTERCEPT=fit");
            var panel = PhmTables.input(opts,"panel");
            if (Files.isSameFile(panel.path(),target.path()) || Files.isSameFile(panel.path(),spec.path()))
                throw new IOException("Use a separate calibration panel");
            LdscPanel.process(panel.path(),models);
            verify(panel);
            manifest.put("panel_sha256",panel.sha256());
        } else if (opts.containsKey("panel")) throw new IOException("Remove --panel or supply fit models");
        for (Model m : models.values()) m.resolve();
        stream(target.path(),dir,models);
        long total = 0, skipped = 0, unused = 0, below = 0;
        try (var table = VariantScoreAnalysis.output(dir,"models.tsv",FIT)) {
            for (Model m : models.values()) {
                m.write(table);
                total += m.total;
                skipped += m.skipped;
                if (m.total == 0) unused++;
                if (m.intercept != null && m.intercept > 0 && m.intercept < 1) below++;
            }
        }
        verify(spec);
        verify(target);
        if (skipped > 0) warnings.add("SKIPPED " + skipped + " of " + total
                + " targets. Check Status and Reason. Restore incomplete tests, positive intercepts or scales and retry.");
        if (skipped == total) warnings.add("NO ELIGIBLE TESTS. Do not use this batch for inference.");
        if (unused > 0) warnings.add(unused + " models have no targets. Verify ANALYSIS identifiers.");
        if (below > 0) warnings.add(below + " intercepts below one. Check POLICY and APPLIED before interpreting results.");
        if (models.values().stream().anyMatch(m -> m.paired))
            warnings.add("Paired scaling is a through-origin sensitivity analysis. Verify allele alignment and units."
                    + " The UK Biobank study does not specify its exact estimator.");
        warnings.add("Use uncorrected inputs. Confirm cohort, phenotype, ancestry, model and scale before pooling."
                + " Calibration factors are treated as fixed. Do not apply genomic control twice.");
        manifest.put("models_sha256",spec.sha256());
        manifest.put("input_sha256",target.sha256());
        manifest.put("models",models.size());
        manifest.put("fitted_models",fits);
        manifest.put("rows",total);
        manifest.put("skipped",skipped);
        manifest.put("eligible",total-skipped);
    }
}

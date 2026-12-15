/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.meta.MetaforUnivariate;
import org.jlinalg.cli.MetaforInput.Observation;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class MetaforNative {
    private MetaforNative() {}
    static final Set<String> OPTIONS = Set.of("input","out","effect","variance","se","study","method","test",
            "moderated-t","heterogeneity-ci","confidence","moderators","factors","reference-levels","weights","intercept","na-action","group-by","contiguous-groups");
    static final String HELP = """
            metafor fit --input EFFECTS.tsv[.gz] --out NEW [--effect yi] [--variance vi | --se SE | --moderated-t T]
              [--method FE|EE|CE|DL|ML|REML|PM] [--test z|t|knha] [--confidence 0.95]
              [--weights COLUMN] [--study COLUMN] [--moderators dose,age] [--factors cohort]
              [--heterogeneity-ci true|false] [--reference-levels cohort=reference] [--na-action omit|fail]
              [--group-by feature,trait] [--contiguous-groups true|false]
            Fits independent effects with an intercept; default REML, Wald z, inverse-variance weights.
            Supply already harmonized estimates and positive sampling variances or standard errors.
            --moderated-t computes variance from (effect / moderated_t)^2 as in dreamlet.
            --heterogeneity-ci writes Q-profile limits for random-effects fits.
            Numeric moderators precede treatment-coded factors. Factor levels use C-locale order.
            Grouped fits retain the input group order. For large contiguous groups, enable streaming
            with --contiguous-groups true. Inspect skipped-groups.tsv and WARNINGS.md for omitted fits.
            Outputs coefficients.tsv, model.tsv and weights.tsv. Use fit-original for the upstream R package.
            """;

    private record Model(String method, String test, double confidence) {
        static Model from(Map<String,String> options) {
            String method = options.getOrDefault("method","REML").toUpperCase(Locale.ROOT);
            String test = options.getOrDefault("test","z").toLowerCase(Locale.ROOT);
            double confidence = FollowupSupport.number(options,"confidence",0.95);
            if (!Set.of("FE","EE","CE","DL","ML","REML","PM").contains(method)) throw new IllegalArgumentException("Unsupported --method " + method);
            if (!Set.of("z","t","knha").contains(test)) throw new IllegalArgumentException("Unsupported --test " + test);
            if (!(confidence > 0 && confidence < 1)) throw new IllegalArgumentException("--confidence must be a fraction strictly between 0 and 1");
            if (!FollowupSupport.bool(options,"intercept",true)) throw new IllegalArgumentException("Use fit-original for an intercept-free model");
            return new Model(method, test, confidence);
        }
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var columns = MetaforInput.from(options);
        var model = Model.from(options);
        boolean contiguous = FollowupSupport.bool(options, "contiguous-groups", false);
        if (contiguous && columns.groups().isEmpty()) throw new IllegalArgumentException("--contiguous-groups requires --group-by");
        boolean intervals = FollowupSupport.bool(options, "heterogeneity-ci", false);
        if (intervals && Set.of("FE","EE","CE").contains(model.method()))
            throw new IllegalArgumentException("Q-profile intervals require a random-effects model; check --method or omit --heterogeneity-ci");
        Path input = Path.of(FollowupSupport.required(options, "input"));
        var prefix = columns.groups().stream().map(s -> "group." + s).toList();
        try (var data = IntogenTables.open(input, columns.required());
             var coefficients = output(dir,"coefficients.tsv",header(prefix,"term estimate se statistic p ci_lower ci_upper"));
             var summary = output(dir,"model.tsv",header(prefix,"k p tau2 I2 H2 QE QEp QM QMp"));
             var weights = output(dir,"weights.tsv",header(prefix,"row study effect variance weight_percent"));
             var diagnostics = output(dir,"diagnostics.tsv",header(prefix,"code detail"));
             var limits = intervals ? output(dir, "heterogeneity-ci.tsv",header(prefix,"quantity estimate ci_lower ci_upper lower_sign upper_sign empty_set")) : null;
             var skipped = output(dir,"skipped-groups.tsv",header(prefix,"complete_rows reason"))) {
            var batch = new Batch(columns, model, coefficients, summary, weights, skipped, limits, diagnostics);
            var groups = new LinkedHashMap<List<String>,List<Observation>>();
            var finished = new HashSet<List<String>>();
            List<String> previous = null;
            long total = 0, omitted = 0;
            for (var row : data) {
                total++;
                if (!row.isConsistent()) throw new IOException("Wrong number of fields in row " + row.getRecordNumber());
                var key = columns.key(row);
                if (contiguous && previous != null && !previous.equals(key)) {
                    batch.fit(previous, groups.remove(previous));
                    finished.add(previous);
                    if (finished.contains(key)) throw new IOException("Group reappeared after it was closed: " + key + ". Disable --contiguous-groups or reorder the input.");
                }
                var group = groups.computeIfAbsent(key, k -> new ArrayList<>());
                Observation obs = columns.read(row);
                if (obs == null) omitted++; else group.add(obs);
                previous = key;
            }
            for (var entry : groups.entrySet()) batch.fit(entry.getKey(), entry.getValue());
            if (omitted > 0) warnings.add("Omitted " + omitted + " of " + total + " input rows with missing selected values. Use --na-action fail to require complete input.");
            if (batch.skipped > 0) warnings.add("Skipped " + batch.skipped + " model groups. First issue: " + batch.firstIssue + ". Check group size, weights and design columns in skipped-groups.tsv for completed runs.");
            if (batch.fitted == 0) throw new IOException("No estimable models in " + total + " input rows" + (batch.firstIssue == null ? "" : ": " + batch.firstIssue));
            if (batch.singletons > 0) warnings.add(batch.singletons + " fits had one estimate. Heterogeneity cannot be estimated from a single study.");
            if (batch.extremeVariances > 0) warnings.add(batch.extremeVariances + " model groups have sampling variances spanning at least 1e7. Q and I-squared can be sensitive to numerical precision. See diagnostics.tsv; use fit-original with the study edition to compare these fits.");
            if (batch.intervalWarnings > 0) warnings.add(batch.intervalWarnings + " Q-profile interval sets had a boundary, an empty set, or an unavailable limit. Inspect heterogeneity-ci.tsv and skipped-groups.tsv.");
            manifest.put("input",input.toAbsolutePath().normalize().toString());
            manifest.put("method",model.method()); manifest.put("test",model.test()); manifest.put("confidence",model.confidence());
            manifest.put("rows",total); manifest.put("omitted_rows",omitted);
            manifest.put("fits",batch.fitted); manifest.put("skipped_groups",batch.skipped);
        }
    }

    private static String[] header(List<String> groups, String names) {
        var result = new ArrayList<>(groups);
        result.addAll(List.of(names.split(" ")));
        return result.toArray(String[]::new);
    }

    private static void write(TableWriter out, List<String> key, Object... fields) throws IOException {
        var values = new Object[key.size()+fields.length];
        for (int i=0; i<key.size(); i++) values[i] = key.get(i);
        for (int i=0; i<fields.length; i++) {
            Object v = fields[i];
            values[key.size()+i] = v instanceof Double d && d.isNaN() ? "NA" : v;
        }
        out.printRecord(values);
    }

    private static final class Batch {
        final MetaforInput columns;
        final Model model;
        final TableWriter coefficients, summary, weights, issues, limits, diagnostics;
        int fitted, skipped, singletons, intervalWarnings, extremeVariances;
        String firstIssue;

        Batch(MetaforInput columns, Model model, TableWriter coefficients, TableWriter summary, TableWriter weights, TableWriter issues, TableWriter limits, TableWriter diagnostics) {
            this.columns = columns;
            this.model = model;
            this.coefficients = coefficients;
            this.summary = summary;
            this.weights = weights;
            this.issues = issues;
            this.limits = limits;
            this.diagnostics = diagnostics;
        }

        void fit(List<String> key, List<Observation> rows) throws IOException {
            MetaforInput.Design design;
            MetaforUnivariate.Result fit;
            double[] yi = new double[rows.size()], vi = new double[rows.size()];
            try {
                if (rows.isEmpty()) throw new IllegalArgumentException("No complete effects");
                design = columns.design(rows);
                double[] custom = columns.weight() == null ? null : new double[rows.size()];
                for (int i=0; i<rows.size(); i++) {
                    Observation row = rows.get(i);
                    yi[i] = row.effect();
                    vi[i] = row.variance();
                    if (custom != null) custom[i] = row.weight();
                }
                fit = MetaforUnivariate.fit(yi,vi,design.moderators(),custom,model.method(),model.test(),100*model.confidence());
            } catch (IllegalArgumentException | ArithmeticException e) {
                if (key.isEmpty()) throw new IOException("Model is not estimable: " + e.getMessage(), e);
                if (firstIssue == null) firstIssue = key + ": " + e.getMessage();
                write(issues,key,rows.size(),e.getMessage());
                skipped++;
                return;
            }
            double[] b = fit.beta(), se = fit.se(), stat = fit.statistic(), p = fit.pValue(), lo = fit.ciLower(), hi = fit.ciUpper();
            for (int i=0; i<design.terms().size(); i++)
                write(coefficients,key,design.terms().get(i),b[i],se[i],stat[i],p[i],lo[i],hi[i]);
            write(summary,key,fit.k(),fit.p(),fit.tau2(),fit.i2(),fit.h2(),fit.qe(),fit.qep(),fit.qm(),fit.qmp());
            double[] percent = fit.weightsPercent();
            for (int i=0; i<rows.size(); i++) {
                Observation row = rows.get(i);
                write(weights,key,row.row(),row.study(),row.effect(),row.variance(),percent[i]);
            }
            var range = Arrays.stream(vi).summaryStatistics();
            double ratio = range.getMax() / range.getMin();
            if (Double.isFinite(ratio) && ratio >= 1e7) {
                write(diagnostics,key,"sampling-variance-ratio",ratio);
                extremeVariances++;
            }
            if (limits != null) {
                try {
                    var ci = org.jlinalg.meta.MetaforHeterogeneity.profile(yi, vi, design.moderators(), fit, model.method(), 100*model.confidence());
                    for (var interval : ci.intervals())
                        write(limits,key,interval.quantity(),interval.estimate(),interval.ciLower(),interval.ciUpper(),ci.lowerSign(),ci.upperSign(),ci.emptySet());
                    if (ci.emptySet() || !ci.lowerSign().isEmpty() || !ci.upperSign().isEmpty()) intervalWarnings++;
                } catch (IllegalArgumentException | ArithmeticException e) {
                    write(issues,key,rows.size(),"Q-profile interval unavailable: " + e.getMessage());
                    intervalWarnings++;
                }
            }
            fitted++;
            if (rows.size() == 1) singletons++;
        }
    }
}

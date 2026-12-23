/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.differential.LimmaBatchEffect;

/** Native exploratory batch adjustment. Matrix and optional observation weights stream in lockstep. */
final class LimmaBatch {
    private LimmaBatch() {}
    static final String HELP = """
            limma-tools remove-batch --matrix FILE --out NEW
              [--batch FILE] [--batch2 FILE] [--covariates FILE] [--design FILE | --group FILE]
              [--weights FILE] [--method ls|robust] [--edition 3.68.5|3.46.0]
            Supply log expression and at least one nuisance term. Keep samples in matrix order.
            Use the adjusted matrix for exploration. See docs/literature/limma-batch.md.
            """;
    private static final List<String> INPUTS = List.of("matrix","batch","batch2","covariates","design","group","weights");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 2 && args[1].equals("--help")) { out.print(HELP); return 0; }
        try {
            var keys = new HashSet<>(INPUTS);
            keys.addAll(List.of("out","method","edition"));
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("limma-tools","remove-batch",opts,out,err,
                    (dir,manifest,warnings) -> analyze(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See limma-tools remove-batch --help.");
            return 2;
        }
    }

    private static String id(String s) throws IOException {
        if (s.isBlank() || !s.strip().equals(s) || s.indexOf('\uFFFD') >= 0 || s.indexOf('"') >= 0
                || s.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Use unquoted, unpadded IDs and UTF-8 text");
        return s;
    }

    private static String[] header(BufferedReader r) throws IOException {
        String line = r.readLine();
        if (line == null) throw new IOException("Missing table header");
        String[] names = line.split("\t",-1);
        if (names.length < 2) throw new IOException("Expected an ID and at least one data column");
        var unique = new HashSet<String>();
        for (String name : names)
            if (!unique.add(id(name))) throw new IOException("Duplicate column " + name);
        return names;
    }

    private static boolean metadata(String first) {
        return first.equals("sample_id") || first.equals("sample");
    }

    private static boolean matrix(String first) {
        return first.equals("feature_id") || first.equals("feature");
    }

    private static double value(String s, String field) throws IOException {
        return s.equals("NA") ? Double.NaN : MetalNative.decimal(s,field);
    }

    private static String[][] samples(BufferedReader reader, String[] names, String[] ids,
                                      String column) throws IOException {
        if (!metadata(names[0]) || column != null && (names.length != 2 || !names[1].equals(column)))
            throw new IOException("Expected sample_id then " + (column == null ? "model columns" : column));
        String[][] data = new String[names.length - 1][ids.length];
        for (int i = 0; i < ids.length; i++) {
            String line = reader.readLine();
            String[] fields = line == null ? new String[0] : line.split("\t",-1);
            if (fields.length != names.length || !fields[0].equals(ids[i]))
                throw new IOException("Check metadata width and sample order at " + ids[i]);
            for (int j = 1; j < fields.length; j++) data[j-1][i] = id(fields[j]);
        }
        if (reader.readLine() != null) throw new IOException("Extra metadata rows");
        return data;
    }

    private static final class Model {
        final String[] ids;
        final List<String> names = new ArrayList<>();
        final List<double[]> columns = new ArrayList<>();
        final List<String[]> levels = new ArrayList<>();
        final int retained;

        Model(Map<String,Path> files, String[] samples, boolean center) throws IOException {
            ids = samples;
            if (files.containsKey("design")) {
                numeric(files.get("design"), "design", false);
            } else {
                double[] ones = new double[ids.length];
                Arrays.fill(ones,1);
                add("intercept",ones);
                factor(files.get("group"),"group",true);
            }
            retained = columns.size();
            factor(files.get("batch"),"batch",false);
            factor(files.get("batch2"),"batch2",false);
            numeric(files.get("covariates"),"covariate",center);
        }

        private void add(String name, double[] data) {
            names.add(name);
            columns.add(data);
        }

        private void numeric(Path file, String key, boolean center) throws IOException {
            if (file == null) return;
            try (var r = FollowupSupport.textReader(file)) {
                var fields = header(r);
                var data = samples(r,fields,ids,null);
                for (int j = 0; j < data.length; j++) {
                    double[] x = new double[ids.length];
                    for (int i = 0; i < x.length; i++) x[i] = MetalNative.decimal(data[j][i],fields[j+1]);
                    if (center) {
                        double mean = Arrays.stream(x).average().orElseThrow();
                        for (int i = 0; i < x.length; i++) x[i] -= mean;
                    }
                    add(key + "." + fields[j+1],x);
                }
            }
        }

        private void factor(Path file, String key, boolean treatment) throws IOException {
            if (file == null) return;
            try (var r = FollowupSupport.textReader(file)) {
                String[] data = samples(r,header(r),ids,key)[0];
                var labels = new TreeSet<>(Arrays.asList(data));
                if (labels.size() < 2) throw new IOException("Need at least two levels for --" + key);
                String reference = treatment ? labels.first() : labels.last();
                int number = 0;
                for (String label : labels) {
                    boolean base = label.equals(reference);
                    String term = base ? "" : key + "." + ++number;
                    levels.add(new String[]{key,label,term,base ? (treatment ? "zero" : "minus_one") : "indicator"});
                    if (base) continue;
                    double[] x = new double[ids.length];
                    for (int i = 0; i < ids.length; i++)
                        x[i] = data[i].equals(label) ? 1 : !treatment && data[i].equals(reference) ? -1 : 0;
                    add(term,x);
                }
            }
        }

        String[] headerWith(String name) {
            var fields = new ArrayList<String>();
            fields.add(name);
            fields.addAll(names);
            return fields.toArray(String[]::new);
        }

        LimmaBatchEffect write(Path dir, boolean robust) throws IOException {
            double[][] design = new double[ids.length][columns.size()];
            try (var model = VariantScoreAnalysis.output(dir,"model.tsv",headerWith("sample_id"));
                 var coding = VariantScoreAnalysis.output(dir,"levels.tsv","factor","level","term","coding")) {
                for (var level : levels) coding.printRecord((Object[])level);
                for (int i = 0; i < ids.length; i++) {
                    for (int j = 0; j < columns.size(); j++) design[i][j] = columns.get(j)[i];
                    model.printRecord(record(ids[i],design[i]));
                }
            }
            return new LimmaBatchEffect(design,retained,robust);
        }
    }

    private static Object[] record(String feature, double[] values) {
        Object[] fields = new Object[values.length+1];
        fields[0] = feature;
        for (int i = 0; i < values.length; i++)
            fields[i+1] = Double.isNaN(values[i]) ? "NA" : Double.toString(values[i]);
        return fields;
    }

    private static double[] parse(String[] fields, String feature, int n) throws IOException {
        if (fields.length != n+1 || !fields[0].equals(feature))
            throw new IOException("Check matrix width and feature order at " + feature);
        double[] row = new double[n];
        for (int i = 0; i < n; i++) row[i] = value(fields[i+1],feature);
        return row;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        FollowupSupport.required(opts,"matrix");
        if (!opts.containsKey("batch") && !opts.containsKey("batch2") && !opts.containsKey("covariates"))
            throw new IOException("Supply --batch, --batch2 or --covariates");
        String edition = opts.getOrDefault("edition","3.68.5"), method = opts.getOrDefault("method","ls");
        if (!Set.of("3.68.5","3.46.0").contains(edition) || !Set.of("ls","robust").contains(method))
            throw new IOException("Check --method and --edition in limma-tools remove-batch --help");
        boolean modern = edition.equals("3.68.5"), robust = method.equals("robust");
        if (opts.containsKey("group") && (opts.containsKey("design") || !modern))
            throw new IOException("Use --group alone with 3.68.5 or provide an explicit --design");
        var pins = new ArrayList<AnalysisFileSupport.Pin>();
        var files = new HashMap<String,Path>();
        for (String key : INPUTS) {
            if (!opts.containsKey(key)) continue;
            var pin = AnalysisFileSupport.input(opts,key);
            pins.add(pin);
            files.put(key,pin.path());
            manifest.put(key+"_sha256",pin.sha256());
        }
        manifest.put("edition",edition);
        manifest.put("method",method);
        warnings.add("WARNING. Use adjusted log expression for exploration. Include nuisance terms in the"
                + " original model for differential testing.");
        if (!files.containsKey("group") && !files.containsKey("design"))
            warnings.add("WARNING. Only an intercept is retained. Specify the biological effects to preserve with --design.");
        if (!modern && files.containsKey("covariates"))
            warnings.add("WARNING. 3.46.0 uses uncentered covariates. Select 3.68.5 for mean centering.");
        try (var expr = FollowupSupport.textReader(files.get("matrix"));
             var wr = files.containsKey("weights") ? FollowupSupport.textReader(files.get("weights")) : null) {
            String[] fields = header(expr);
            if (!matrix(fields[0])) throw new IOException("Expected feature_id then samples");
            String[] ids = Arrays.copyOfRange(fields,1,fields.length);
            var model = new Model(files,ids,modern);
            var engine = model.write(dir,robust);
            double[] sampleWeights = null;
            if (wr != null) {
                var names = header(wr);
                if (metadata(names[0])) {
                    String[] data = samples(wr,names,ids,"weight")[0];
                    sampleWeights = new double[ids.length];
                    for (int i = 0; i < ids.length; i++) sampleWeights[i] = value(data[i],ids[i]);
                } else if (!matrix(names[0]) || !Arrays.equals(ids,Arrays.copyOfRange(names,1,names.length)))
                    throw new IOException("Weight matrix requires the same samples in matrix order");
            }
            boolean paired = wr != null && sampleWeights == null;
            manifest.put("samples",ids.length);
            manifest.put("retained_columns",model.retained);
            manifest.put("weight_mode",paired ? "observation" : wr == null ? "none" : "sample");
            int aliased = 0, skipped = 0, unconverged = 0, incomplete = 0;
            var features = new HashSet<String>();
            fields[0] = "feature_id";
            try (var adjusted = VariantScoreAnalysis.output(dir,"adjusted.tsv",fields);
                 var estimates = VariantScoreAnalysis.output(dir,"coefficients.tsv",model.headerWith("feature_id"));
                 var fit = VariantScoreAnalysis.output(dir,"fit.tsv","feature_id","observations","rank",
                         "iterations","status","unestimated_terms")) {
                for (String line; (line = expr.readLine()) != null;) {
                    String[] data = line.split("\t",-1);
                    String name = id(data[0]);
                    if (!features.add(name)) throw new IOException("Duplicate feature " + name);
                    double[] y = parse(data,name,ids.length);
                    double[] w = sampleWeights;
                    if (paired) {
                        String weights = wr.readLine();
                        if (weights == null) throw new IOException("Missing weights at " + name);
                        w = parse(weights.split("\t",-1),name,ids.length);
                    }
                    LimmaBatchEffect.Fit result;
                    try {
                        result = engine.fit(y,w);
                    } catch (IllegalArgumentException failure) {
                        throw new IOException("Feature " + name + ". " + failure.getMessage(),failure);
                    }
                    if (result.observations() < ids.length) incomplete++;
                    var missing = new StringJoiner("|");
                    for (int j = 0; j < result.coefficients().length; j++)
                        if (Double.isNaN(result.coefficients()[j])) missing.add(model.names.get(j));
                    String status = "ok";
                    if (!result.converged() && result.iterations() == 0) {
                        skipped++;
                        status = "no_fit";
                    } else if (!result.converged()) {
                        unconverged++;
                        status = "iteration_limit";
                    } else if (result.rank() < model.names.size()) {
                        aliased++;
                        status = "rank_deficient";
                    }
                    adjusted.printRecord(record(name,result.adjusted()));
                    estimates.printRecord(record(name,result.coefficients()));
                    fit.printRecord(name,result.observations(),result.rank(),result.iterations(),status,missing.toString());
                }
                if (features.isEmpty()) throw new IOException("Empty expression matrix");
                if (paired && wr.readLine() != null) throw new IOException("Extra weight rows");
            }
            manifest.put("features",features.size());
            manifest.put("rank_deficient",aliased);
            manifest.put("no_fit",skipped);
            manifest.put("iteration_limit",unconverged);
            if (incomplete > 0) warnings.add("WARNING. " + incomplete + " features omit missing expression or"
                    + " missing/nonpositive weights during fitting. Review observations in fit.tsv.");
            if (aliased > 0) warnings.add("WARNING. " + aliased + " rank-deficient fits. Unestimated terms"
                    + " contribute zero to the subtraction. Check confounding in model.tsv and NA in coefficients.tsv.");
            if (skipped > 0) warnings.add("WARNING. " + skipped + " features unchanged for insufficient observations."
                    + " Check no_fit rows in fit.tsv and add observations or simplify the model.");
            if (unconverged > 0) warnings.add("WARNING. " + unconverged + " robust fits reached 20 iterations."
                    + " Review iteration_limit rows in fit.tsv before using the last estimates.");
        }
        for (var pin : pins) pin.check();
    }
}

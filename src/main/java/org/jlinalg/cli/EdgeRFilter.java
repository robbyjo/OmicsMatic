/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.differential.ExpressionFilter;
import org.jlinalg.differential.ExpressionFilter.Rule;
import org.jlinalg.differential.ExpressionFilter.Settings;

/** Native matrix operations before normalization or modeling. */
final class EdgeRFilter {
    private EdgeRFilter() {}
    static final String HELP = """
            edger-normalize filter --counts FILE --rule filterByExpr|p104|p182|p183|p212|p237 --out NEW
              [--groups FILE | --design FILE] [--libraries FILE] [--replicates FILE] [--tpm FILE]
              [--min-count 10] [--min-total-count 15] [--large-n 10] [--min-prop 0.7]
            edger-normalize sum-tech-reps --counts FILE --replicates FILE --out NEW
            Supply feature_id then sample columns. Use sample_id as the first metadata column.
            Paper rules are literal thresholds. Check the P182 differences before use.
            See docs/literature/edger-filter.md for sample order, metadata and filtering assumptions.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 2 && args[1].equals("--help")) { out.print(HELP); return 0; }
        try {
            boolean filter = args[0].equals("filter");
            var keys = new HashSet<>(List.of("counts","replicates","out"));
            if (filter) keys.addAll(List.of("rule","groups","design","libraries","tpm",
                    "min-count","min-total-count","large-n","min-prop"));
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("edger-normalize",args[0],opts,out,err,
                    (dir,manifest,warnings) -> analyze(filter,opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See edger-normalize --help.");
            return 2;
        }
    }

    private static String id(String value) throws IOException {
        if (value.isBlank() || !value.strip().equals(value) || value.indexOf('\uFFFD') >= 0
                || value.indexOf('"') >= 0 || value.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Use unquoted, unpadded IDs and UTF-8 text");
        return value;
    }

    private static String[] header(BufferedReader reader, String first) throws IOException {
        String line = reader.readLine();
        if (line == null) throw new IOException("Missing table header");
        String[] names = line.split("\t",-1);
        if (names.length < 2 || !names[0].equals(first))
            throw new IOException("Expected " + first + " followed by at least one column");
        var unique = new HashSet<String>();
        for (String name : names)
            if (!unique.add(id(name))) throw new IOException("Duplicate column " + name);
        return Arrays.copyOfRange(names,1,names.length);
    }

    private static double number(String value, String field) throws IOException {
        // Fast path for ordinary small integral read counts.
        if (!value.isEmpty() && value.length() <= 9) {
            int result = 0;
            for (int i=0; i<value.length(); i++) {
                int d = value.charAt(i)-'0';
                if (d<0 || d>9) return MetalNative.decimal(value,field);
                result = 10*result+d;
            }
            return result;
        }
        return MetalNative.decimal(value,field);
    }

    private record Matrix(String[] samples, List<String> features, double[][] rows) {
        static Matrix read(Path path) throws IOException {
            try (var reader = FollowupSupport.textReader(path)) {
                var samples = header(reader,"feature_id");
                var features = new LinkedHashSet<String>();
                var records = new ArrayList<double[]>();
                for (String line; (line=reader.readLine()) != null;) {
                    String[] fields = line.split("\t",-1);
                    if (fields.length != samples.length+1 || !features.add(id(fields[0])))
                        throw new IOException("Inconsistent width or duplicate feature at line " + (records.size()+2));
                    double[] row = new double[samples.length];
                    for (int i=0; i<samples.length; i++) {
                        row[i] = number(fields[i+1],fields[0]);
                        if (row[i]<0) throw new IOException("Negative expression for " + fields[0]);
                    }
                    records.add(row);
                }
                if (records.isEmpty()) throw new IOException("No features in " + path);
                return new Matrix(samples,List.copyOf(features),records.toArray(double[][]::new));
            }
        }
    }

    private static String[][] metadata(Path path, String column, String[] samples) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String[] names = header(reader,"sample_id");
            if (column != null && (names.length != 1 || !names[0].equals(column)))
                throw new IOException("Expected sample_id and " + column);
            String[][] data = new String[samples.length][names.length];
            for (int i=0; i<samples.length; i++) {
                String line = reader.readLine();
                String[] fields = line == null ? new String[0] : line.split("\t",-1);
                if (fields.length != names.length+1 || !fields[0].equals(samples[i]))
                    throw new IOException("Check metadata width and sample order at " + samples[i]);
                for (int j=0; j<names.length; j++) data[i][j] = id(fields[j+1]);
            }
            if (reader.readLine() != null) throw new IOException("Extra metadata rows in " + path);
            return data;
        }
    }

    private static String[] column(Path path, String name, String[] samples) throws IOException {
        if (path == null) return null;
        var rows = metadata(path,name,samples);
        return Arrays.stream(rows).map(r -> r[0]).toArray(String[]::new);
    }

    private static double threshold(Map<String,String> opts, String key, double fallback) throws IOException {
        return opts.containsKey(key) ? number(opts.get(key),key) : fallback;
    }

    private static void analyze(boolean filter, Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        Rule rule = filter ? Rule.valueOf(FollowupSupport.required(opts,"rule")) : null;
        FollowupSupport.required(opts,"counts");
        if (!filter) FollowupSupport.required(opts,"replicates");
        if (rule == Rule.p183) FollowupSupport.required(opts,"tpm");
        for (String key : opts.keySet()) {
            boolean valid = switch (key) {
                case "libraries" -> rule == Rule.filterByExpr || rule == Rule.p237;
                case "tpm" -> rule == Rule.p183;
                case "design","groups","min-count","min-total-count","large-n","min-prop" -> rule == Rule.filterByExpr;
                default -> true;
            };
            if (!valid) throw new IOException("Incompatible --" + key + " for this rule");
        }
        if (opts.containsKey("design") && opts.containsKey("groups"))
            throw new IOException("Choose --groups or --design");
        var pins = new ArrayList<AnalysisFileSupport.Pin>();
        var paths = new HashMap<String,Path>();
        for (String key : List.of("counts","groups","design","libraries","tpm","replicates")) {
            if (!opts.containsKey(key)) continue;
            var input = AnalysisFileSupport.input(opts,key);
            pins.add(input);
            paths.put(key,input.path());
            manifest.put(key+"_sha256",input.sha256());
        }

        Matrix data = Matrix.read(paths.get("counts"));
        int n = data.samples.length;
        var groups = column(paths.get("groups"),"group",data.samples);
        var replicate = column(paths.get("replicates"),"replicate_id",data.samples);
        var libs = column(paths.get("libraries"),"library_size",data.samples);
        double[] sizes = null;
        if (libs != null) {
            sizes = new double[n];
            for (int j=0; j<n; j++) sizes[j] = number(libs[j],"library_size");
        }
        double[][] design = null, tpm = null;
        if (paths.containsKey("design")) {
            var values = metadata(paths.get("design"),null,data.samples);
            design = new double[n][values[0].length];
            for (int i=0; i<n; i++) for (int j=0; j<values[i].length; j++)
                design[i][j] = number(values[i][j],"design");
        }
        if (paths.containsKey("tpm")) {
            Matrix extra = Matrix.read(paths.get("tpm"));
            if (!Arrays.equals(data.samples,extra.samples) || !data.features.equals(extra.features))
                throw new IOException("TPM must match count features and sample order exactly");
            tpm = extra.rows;
        }
        var destinations = new LinkedHashMap<String,Integer>();
        var first = new HashMap<String,Integer>();
        int[] target = new int[n];
        for (int j=0; j<n; j++) {
            String name = replicate == null ? data.samples[j] : replicate[j];
            if (name.equals("feature_id")) throw new IOException("Reserved replicate_id feature_id");
            target[j] = destinations.computeIfAbsent(name,k -> destinations.size());
            Integer prev = first.putIfAbsent(name,j);
            if (prev != null && ((groups != null && !groups[prev].equals(groups[j]))
                    || (design != null && !Arrays.equals(design[prev],design[j]))))
                throw new IOException("Conflicting group or design for replicate " + name);
        }
        if (replicate != null)
            warnings.add("WARNING. Confirm technical replicate IDs in samples.tsv before using summed counts."
                    + " Recompute library sizes and normalization factors on the output matrix.");
        ExpressionFilter.Result result = null;
        if (filter) {
            var settings = new Settings(threshold(opts,"min-count",10),threshold(opts,"min-total-count",15),
                    threshold(opts,"large-n",10),threshold(opts,"min-prop",0.7));
            result = ExpressionFilter.filter(data.rows,rule,settings,sizes,groups,design,tpm);
            manifest.put("minimum_samples",result.minimumSamples());
            if (Double.isFinite(result.cpmCutoff())) manifest.put("cpm_cutoff",result.cpmCutoff());
            manifest.put("library_source",libs == null ? "input column sums" : "supplied");
            if (rule == Rule.filterByExpr && groups == null && design == null)
                warnings.add("WARNING. All libraries form one group. Supply --groups or --design for a different model.");
            if (rule == Rule.p182) warnings.add("WARNING. P182 applies the article's literal 158-sample threshold."
                    + " The notebook uses grouped filterByExpr. See docs/literature/edger-filter.md before interpreting.");
            if (rule == Rule.p104) warnings.add("WARNING. Use one cell type with eligible donors only (at least five nuclei)."
                    + " P104 applies a literal read threshold, distinct from edgeR library-scaled filtering.");
            if (rule == Rule.p212) warnings.add("WARNING. P212 excludes genes below five counts in at least 25% of samples."
                    + " Run separately within each study.");
        }
        for (var pin : pins) pin.check();
        write(dir,data,result,destinations,target,manifest,warnings);
    }

    private static void write(Path dir, Matrix matrix, ExpressionFilter.Result result,
                              Map<String,Integer> outputs, int[] target,
                              Map<String,Object> manifest, List<String> warnings) throws IOException {
        String[] names = outputs.keySet().toArray(String[]::new);
        var header = new ArrayList<String>();
        header.add("feature_id");
        header.addAll(outputs.keySet());
        int retained = 0;
        try (var counts = VariantScoreAnalysis.output(dir,"counts.tsv",header.toArray(String[]::new));
             var samples = VariantScoreAnalysis.output(dir,"samples.tsv","sample_id","replicate_id","library_size","leverage");
             var audit = result == null ? null : VariantScoreAnalysis.output(dir,"filter.tsv","feature_id","keep",
                     "qualifying_samples","minimum_samples","coverage_pass","total_count","total_pass","cpm_cutoff")) {
            var decisions = result == null ? null : result.decisions();
            double[] hats = result == null ? null : result.leverage();
            double[] libs = result == null ? null : result.libraries();
            for (int j=0; j<target.length; j++)
                samples.printRecord(matrix.samples[j],names[target[j]],libs == null ? "NA" : libs[j],
                        hats == null || hats.length == 0 ? "NA" : hats[j]);
            for (int i=0; i<matrix.rows.length; i++) {
                String id = matrix.features.get(i);
                if (decisions != null) {
                    var d = decisions[i];
                    audit.printRecord(id,d.keep(),d.qualifying(),result.minimumSamples(),d.coverage(),
                            d.total(),d.totalPassed(),Double.isNaN(result.cpmCutoff()) ? "NA" : result.cpmCutoff());
                    if (!d.keep()) continue;
                }
                double[] row = ExpressionFilter.sumTechReps(matrix.rows[i],target,names.length);
                Object[] fields = new Object[row.length+1];
                fields[0] = id;
                for (int j=0; j<row.length; j++) fields[j+1] = row[j];
                counts.printRecord(fields);
                retained++;
            }
        }
        manifest.put("features",matrix.rows.length);
        manifest.put("retained",retained);
        manifest.put("input_samples",target.length);
        manifest.put("output_samples",names.length);
        if (retained == 0) warnings.add("WARNING. No genes passed. Inspect filter.tsv and sample definitions."
                + " Do not normalize the header-only matrix.");
    }
}

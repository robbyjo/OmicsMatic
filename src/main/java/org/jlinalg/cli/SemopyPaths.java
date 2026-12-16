/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.csv.CSVFormat;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

final class SemopyPaths {
    private SemopyPaths() {}
    static final String HELP = """
            semopy paths --data SAMPLES.tsv[.gz] --model MODEL.txt --out NEW [--missing fail|complete]
              [--via "X>M>Y;X>M1>M2>Y"] [--bootstrap N --seed LONG]
            Fit complete-data recursive, observed Gaussian regressions with independent errors (semopy.Model MLW).
            Use one response ~ predictor + other line per equation. Optional distinct path labels use label*predictor.
            The default requires finite measurements in all modeled columns. Complete-case exclusion is explicit.
            Outputs paths.tsv, effects.tsv, residuals.tsv, implied-covariance.tsv, fit.tsv and rows.tsv.
            """;
    private static final Pattern ID = Pattern.compile("[A-Za-z_][A-Za-z0-9_]*");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opt = FollowupSupport.options(args, Set.of("model","data","out","missing","via","bootstrap","seed"));
            return VariantScoreAnalysis.execute("semopy", "paths", opt, out, err, (work, manifest, warnings) -> {
                Path modelFile = Path.of(FollowupSupport.required(opt,"model"));
                Path data = Path.of(FollowupSupport.required(opt,"data"));
                String missing = opt.getOrDefault("missing","fail");
                if (!Set.of("fail","complete").contains(missing)) throw new IOException("Use --missing fail or complete");
                Graph graph = parse(modelFile);
                List<double[]> observations = new ArrayList<>();
                int omitted = readData(data, graph.names, missing, work, observations);
                double[][] raw=observations.toArray(double[][]::new);
                List<int[]> routes=SemopyRecursive.routes(opt.get("via"),graph);
                SemopyRecursive.fit(graph,raw,routes,work);
                SemopyBootstrap.run(opt,graph,raw,routes,work,warnings);
                manifest.put("input_sha256", Map.of("model",FollowupSupport.hash(modelFile),"data",FollowupSupport.hash(data)));
                manifest.put("semopy_reference","2.3.11 Model MLW; complete-data independent-error recursive model");
                manifest.put("observations", observations.size()); manifest.put("omitted",omitted);
                manifest.put("topological_order",graph.names);
                if (omitted > 0) warnings.add("Excluded " + omitted + " incomplete records across all model variables. See rows.tsv.");
            });
        } catch (IllegalArgumentException ex) { err.println("FAIL2. " + ex.getMessage()); return 2; }
    }

    record Graph(List<String> names, int[][] parents, String[][] labels) {}

    private static Graph parse(Path model) throws IOException {
        var rhs = new LinkedHashMap<String,LinkedHashMap<String,String>>();
        var all = new LinkedHashSet<String>();
        var labels = new HashSet<String>();
        try (var r = FollowupSupport.textReader(model)) {
            String line; int index = 0;
            while ((line = r.readLine()) != null) {
                index++;
                line = line.split("#",2)[0].strip();
                if (line.isEmpty()) continue;
                String[] sides = line.split("~",-1);
                if (sides.length != 2 || !ID.matcher(sides[0].strip()).matches())
                    throw new IOException("Line " + index + " requires an observed regression: response ~ predictor + other");
                String y = sides[0].strip();
                all.add(y);
                var parents = rhs.computeIfAbsent(y,k -> new LinkedHashMap<>());
                for (String term : sides[1].split("\\+",-1)) {
                    String[] bits = term.strip().split("\\*",-1);
                    String x = bits[bits.length-1].strip(), label = bits.length==2 ? bits[0].strip() : "";
                    if (bits.length > 2 || !ID.matcher(x).matches() ||
                            bits.length == 2 && (!ID.matcher(label).matches() || label.equals("START")))
                        throw new IOException("Only free observed regression coefficients are supported at line " + index);
                    if (!label.isEmpty() && !labels.add(label))
                        throw new IOException("Repeated parameter label would constrain coefficients: " + label);
                    if (parents.putIfAbsent(x,label) != null) throw new IOException("Repeated path " + y + " ~ " + x);
                    all.add(x);
                }
            }
        }
        if (rhs.isEmpty()) throw new IOException("Supply at least one regression");
        var ready = new ArrayDeque<String>();
        var remaining = new LinkedHashMap<String,Integer>();
        var children = new LinkedHashMap<String,List<String>>();
        for (String v : all) {
            int degree = rhs.containsKey(v) ? rhs.get(v).size() : 0;
            remaining.put(v,degree);
            if (degree==0) ready.add(v);
            else for (String parent : rhs.get(v).keySet()) children.computeIfAbsent(parent,k->new ArrayList<>()).add(v);
        }
        var order = new ArrayList<String>(); var indices = new HashMap<String,Integer>();
        while (!ready.isEmpty()) {
            String v=ready.remove();
            indices.put(v,order.size()); order.add(v);
            for (String child : children.getOrDefault(v,List.of()))
                if (remaining.merge(child,-1,Integer::sum)==0) ready.add(child);
        }
        if (order.size()!=all.size()) throw new IOException("Cyclic paths require a different model; supply an acyclic directed graph");
        int[][] parents = new int[order.size()][];
        String[][] names = new String[order.size()][];
        for (int i=0;i<order.size();i++) {
            var terms = rhs.getOrDefault(order.get(i),new LinkedHashMap<>());
            parents[i] = terms.keySet().stream().mapToInt(indices::get).toArray();
            names[i] = terms.values().toArray(String[]::new);
        }
        return new Graph(List.copyOf(order),parents,names);
    }

    private static int readData(Path source, List<String> names, String missing, Path work,
                                List<double[]> rows) throws IOException {
        int omitted = 0;
        try (var input = FollowupSupport.textReader(source);
             var table = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(input);
             var audit = VariantScoreAnalysis.output(work,"rows.tsv","data_record","status","missing_variables")) {
            List<String> header = table.getHeaderNames();
            if (new HashSet<>(header).size()!=header.size()) throw new IOException("Duplicate data column");
            int[] columns = names.stream().mapToInt(header::indexOf).toArray();
            for (int j=0;j<columns.length;j++) if (columns[j]<0) throw new IOException("Missing data column " + names.get(j));
            for (var row : table) {
                if (!row.isConsistent()) throw new IOException("Wrong column count at data record " + row.getRecordNumber());
                var absent = new ArrayList<String>();
                double[] values = new double[columns.length];
                for (int j=0;j<columns.length;j++) {
                    String field = row.get(columns[j]).strip();
                    if (field.isEmpty() || field.equalsIgnoreCase("NA") || field.equalsIgnoreCase("NaN") || field.equals("."))
                        absent.add(names.get(j));
                    else {
                        try { values[j]=Double.parseDouble(field); }
                        catch (NumberFormatException ex) { throw new IOException("Invalid number in " + names.get(j) + " at record " + row.getRecordNumber()); }
                        if (!Double.isFinite(values[j])) throw new IOException("Infinite value at data record " + row.getRecordNumber());
                    }
                }
                if (absent.isEmpty()) rows.add(values);
                else if (missing.equals("fail")) throw new IOException("Missing " + absent + " at record " + row.getRecordNumber() + "; use --missing complete to omit incomplete rows");
                else omitted++;
                audit.printRecord(row.getRecordNumber(),absent.isEmpty() ? "retained" : "omitted",String.join(",",absent));
            }
        }
        return omitted;
    }
}

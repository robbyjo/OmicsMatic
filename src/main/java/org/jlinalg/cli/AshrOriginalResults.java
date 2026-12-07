/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

final class AshrOriginalResults {
    private AshrOriginalResults() {}
    private static final List<String> PROBABILITIES = List.of("NegativeProb","PositiveProb","lfsr","svalue","lfdr","qvalue");

    static Map<String,Integer> header(BufferedReader reader,String... required) throws IOException {
        String first = reader.readLine();
        if (first == null) throw new IOException("Empty table");
        String[] names = first.split("\t",-1);
        var index = new LinkedHashMap<String,Integer>();
        for (int i = 0; i < names.length; i++)
            if (names[i].isBlank() || index.put(names[i],i) != null) throw new IOException("Empty or duplicate column " + names[i]);
        for (String name : required) if (!index.containsKey(name)) throw new IOException("Missing column " + name);
        return index;
    }

    static String[] row(String line,int width) throws IOException {
        String[] cells = line.split("\t",-1);
        if (cells.length != width) throw new IOException("Wrong TSV row width. Expected " + width + " fields");
        return cells;
    }
    static double numeric(String text) throws IOException {
        return switch (text) {
            case "", "NA","NaN" -> Double.NaN;
            case "Inf","+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> {
                try { yield Double.parseDouble(text); }
                catch (NumberFormatException ex) { throw new IOException("Invalid numeric field " + text); }
            }
        };
    }
    private static double probability(String value,String name) throws IOException {
        double p = numeric(value);
        if (p < -1e-10 || p > 1 + 1e-10) throw new IOException("Out-of-domain ashr probability " + name + "=" + value);
        return p;
    }
    static void check(Path input,Path stage,boolean wantWeights,boolean wantIntervals,Map<String,Object> details,List<String> warnings) throws IOException {
        int components = 0;
        double priorSum = 0;
        try (var reader = FollowupSupport.textReader(stage.resolve("prior.tsv"))) {
            var cols = header(reader,"component","weight");
            if (!cols.keySet().containsAll(List.of("a","b")) && !cols.keySet().containsAll(List.of("mean","sd")))
                throw new IOException("Prior parameter columns are missing");
            for (String line; (line = reader.readLine()) != null;) {
                var fields = row(line,cols.size());
                if (!fields[cols.get("component")].equals(Integer.toString(++components))) throw new IOException("Prior components out of order");
                priorSum += probability(fields[cols.get("weight")],"weight");
            }
            if (!Double.isFinite(priorSum) || Math.abs(priorSum - 1) > 1e-8) throw new IOException("Invalid sum of fitted probabilities " + priorSum);
        }
        int observations = 0;
        int nonfinite = 0;
        int excludedNonunitWeights = 0;
        try (var source = FollowupSupport.textReader(input);
             var results = FollowupSupport.textReader(stage.resolve("results.tsv"));
             var weights = wantWeights ? FollowupSupport.textReader(stage.resolve("posterior-weights.tsv")) : null;
             var intervals = wantIntervals ? FollowupSupport.textReader(stage.resolve("credible-intervals.tsv")) : null) {
            var src = header(source,"id","betahat","sebetahat");
            var cols = header(results,"id","betahat","sebetahat","PosteriorMean","PosteriorSD");
            if (!cols.keySet().containsAll(PROBABILITIES)) throw new IOException("Expected sign and error-rate posterior columns");
            if (wantWeights) {
                var wc = header(weights,"id");
                if (wc.size() != components + 1 || wc.get("id") != 0) throw new IOException("Wrong posterior weight dimensions");
                for (int j = 1; j <= components; j++)
                    if (!Integer.valueOf(j).equals(wc.get("component_" + j))) throw new IOException("Wrong posterior weight component order");
            }
            if (wantIntervals && !Arrays.equals(header(intervals).keySet().toArray(String[]::new),new String[]{"id","lower","upper"}))
                throw new IOException("Wrong credible-interval header");
            for (String line; (line = source.readLine()) != null;) {
                if (line.isEmpty()) continue;
                String[] data = row(line,src.size());
                String id = data[src.get("id")];
                String[] fitted = identified(results,cols.size(),cols.get("id"),id);
                boolean incomplete = false;
                for (String name : PROBABILITIES) if (Double.isNaN(probability(fitted[cols.get(name)],name))) incomplete = true;
                for (String name : List.of("betahat","sebetahat"))
                    if (Double.compare(numeric(data[src.get(name)]),numeric(fitted[cols.get(name)])) != 0)
                        throw new IOException("Original ashr changed input field " + name + " for " + id);
                double sd = numeric(fitted[cols.get("PosteriorSD")]);
                if (sd < 0) throw new IOException("Negative posterior SD for " + id);
                incomplete |= !Double.isFinite(sd) || !Double.isFinite(numeric(fitted[cols.get("PosteriorMean")]));
                if (wantWeights) {
                    var post = identified(weights,components + 1,0,id);
                    double sum = 0;
                    for (int i = 1; i < post.length; i++) sum += probability(post[i],"component_" + i);
                    if (Double.isNaN(sum)) incomplete = true;
                    else if (Math.abs(sum - 1) > 1e-8) {
                        double beta = numeric(data[src.get("betahat")]);
                        double se = numeric(data[src.get("sebetahat")]);
                        if (!Double.isNaN(beta) && Double.isFinite(se) && se > 0)
                            throw new IOException("Original posterior weights do not sum to one for " + id);
                        excludedNonunitWeights++;
                    }
                }
                if (wantIntervals) {
                    var ci = identified(intervals,3,0,id);
                    if (numeric(ci[1]) > numeric(ci[2])) throw new IOException("Reversed credible interval for " + id);
                }
                if (incomplete) nonfinite++;
                observations++;
            }
            if (observations == 0 || results.readLine() != null || wantWeights && weights.readLine() != null || wantIntervals && intervals.readLine() != null)
                throw new IOException("Original result dimensions disagree with the input");
        }
        if (nonfinite > 0) warnings.add(nonfinite + " original posterior row(s) contain nonfinite statistics. Inspect results.tsv and runtime.log before interpreting these rows.");
        if (excludedNonunitWeights > 0) warnings.add(excludedNonunitWeights + " excluded row(s) have original component posterior weights that do not sum to one. Inspect posterior-weights.tsv and the submitted standard errors. These original values are preserved as returned.");
        details.put("excluded_nonunit_posterior_weight_rows",excludedNonunitWeights);
        details.put("observations",observations);
        details.put("prior_components",components);
        details.put("nonfinite_posterior_rows",nonfinite);
    }
    private static String[] identified(BufferedReader reader,int width,int key,String expected) throws IOException {
        String line = reader.readLine();
        if (line == null) throw new IOException("Missing original row for " + expected);
        String[] cells = row(line,width);
        if (!cells[key].equals(expected)) throw new IOException("Original row order or identifier differs at " + expected);
        return cells;
    }
}

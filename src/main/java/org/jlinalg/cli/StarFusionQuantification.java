/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

final class StarFusionQuantification {
    private StarFusionQuantification() {}
    private static final String[] ID = {"#FusionName", "LeftGene", "LeftBreakpoint", "RightGene", "RightBreakpoint"};
    private static final String[] ASSIGN = {"#FusionName", "JunctionReadCount", "SpanningFragCount", "LeftGene",
            "LeftBreakpoint", "RightGene", "RightBreakpoint", "JunctionReads", "SpanningFrags"};
    private static final Pattern NREADS = Pattern.compile("^# Nreads (\\d+)");

    private static void evidence(Map<String,Boolean> hits, String list, boolean junction) throws IOException {
        if (list.equals(".")) return;
        for (String name : list.split(",", -1)) {
            if (junction && (name.endsWith("/1") || name.endsWith("/2"))) name = name.substring(0, name.length() - 2);
            if (name.isBlank() || name.equals(".")) throw new IOException("Invalid fragment name in the evidence list; use a single . for no evidence");
            // Junctions are processed first and take precedence over spanning observations for the same fragment.
            hits.putIfAbsent(name, junction);
        }
    }

    private static void write(BufferedWriter out, List<String> fields) throws IOException {
        out.write(String.join("\t", fields));
        out.write('\n');
    }

    static void assign(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path predictions = SpageCli.input(options, "predictions", manifest);
        Set<List<String>> isoforms = new HashSet<>();
        Map<String,List<StarFusionEm.Hit>> fragments = new LinkedHashMap<>();
        try (var tab = new GwasE2gTsv(predictions, ASSIGN)) {
            while (tab.next()) {
                var key = Arrays.stream(ID).map(tab::get).toList();
                if (key.stream().anyMatch(String::isBlank) || !isoforms.add(key))
                    throw new IOException("Empty or duplicate breakpoint isoform key at line " + tab.line() + ". Supply candidates from one sample and one filtering stage");
                int id = isoforms.size() - 1;
                Map<String,Boolean> types = new LinkedHashMap<>();
                evidence(types, tab.get("JunctionReads"), true);
                evidence(types, tab.get("SpanningFrags"), false);
                types.forEach((name, junction) -> fragments.computeIfAbsent(name, k -> new ArrayList<>())
                        .add(new StarFusionEm.Hit(id, junction)));
            }
        }
        var fit = StarFusionEm.estimate(isoforms.size(), fragments.values());
        if (!fit.converged()) warnings.add("EM reached the upstream iteration limit. Inspect the convergence status before using these estimates.");
        manifest.put("candidates", isoforms.size());
        manifest.put("distinct_fragments", fit.fragments());
        manifest.put("compatibility_classes", fit.classes());
        manifest.put("em_iterations", fit.iterations());
        manifest.put("em_log_likelihood", fit.logLikelihood());
        manifest.put("em_converged", fit.converged());
        try (var tab = new GwasE2gTsv(predictions, ASSIGN);
             var out = Files.newBufferedWriter(dir.resolve("predictions.tsv"))) {
            List<String> header = new ArrayList<>(tab.headers());
            int j = header.indexOf("est_J"), s = header.indexOf("est_S");
            boolean append = j < 0 && s < 0;
            if (append) { j = 3; s = 4; header.add(j, "est_J"); header.add(s, "est_S"); }
            if (j < 0 || s < 0) throw new IOException("Incomplete estimate columns; provide both est_J and est_S, or neither");
            write(out, header);
            int row = 0;
            while (tab.next()) {
                List<String> fields = new ArrayList<>(tab.fields());
                String estJ = fixed(fit.junction()[row], 2).toPlainString();
                String estS = fixed(fit.spanning()[row], 2).toPlainString();
                if (append) { fields.add(j, estJ); fields.add(s, estS); }
                else { fields.set(j, estJ); fields.set(s, estS); }
                write(out, fields);
                row++;
            }
        }
    }

    private static BigDecimal fixed(double value, int scale) {
        return new BigDecimal(value).setScale(scale, RoundingMode.HALF_EVEN);
    }

    private static double number(String text, String field) throws IOException {
        try {
            double n = Double.parseDouble(text);
            if (Double.isFinite(n) && n >= 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite nonnegative " + field + ", found '" + text + "'");
    }

    private static long fragments(Map<String,String> options, Map<String,Object> manifest) throws IOException {
        if (options.containsKey("total-fragments") == options.containsKey("junctions"))
            throw new IOException("Specify either --total-fragments N or --junctions Chimeric.out.junction");
        String text = options.get("total-fragments");
        if (options.containsKey("junctions")) {
            try (var in = GwasE2gTsv.open(SpageCli.input(options, "junctions", manifest))) {
                String last = "", line;
                while ((line = in.readLine()) != null) last = line;
                var match = NREADS.matcher(last);
                if (!match.find()) throw new IOException("Missing final # Nreads record in STAR junction file. Provide the original STAR summary or total library fragments");
                text = match.group(1);
            }
        }
        try {
            long n = Long.parseLong(text);
            if (n > 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Total sequenced fragments must be a positive integer");
    }

    static void ffpm(Map<String,String> options, Path dir, Map<String,Object> manifest) throws IOException {
        long total = fragments(options, manifest);
        Path predictions = SpageCli.input(options, "predictions", manifest);
        long rows = 0;
        try (var tab = new GwasE2gTsv(predictions, "#FusionName", "est_J", "est_S");
             var out = Files.newBufferedWriter(dir.resolve("predictions.tsv"))) {
            List<String> header = new ArrayList<>(tab.headers());
            int index = header.indexOf("FFPM");
            if (index < 0) header.add("FFPM");
            write(out, header);
            while (tab.next()) {
                BigDecimal junction = fixed(number(tab.get("est_J"), "est_J") / total * 1e6, 4);
                BigDecimal spanning = fixed(number(tab.get("est_S"), "est_S") / total * 1e6, 4);
                String ffpm = junction.add(spanning).stripTrailingZeros().toPlainString();
                List<String> fields = new ArrayList<>(tab.fields());
                if (index < 0) fields.add(ffpm); else fields.set(index, ffpm);
                write(out, fields);
                rows++;
            }
        }
        manifest.put("total_library_fragments", total);
        manifest.put("prediction_rows", rows);
    }

    static void filter(Map<String,String> options, Path dir, Map<String,Object> manifest) throws IOException {
        double minimum = number(options.getOrDefault("min-ffpm", "0.1"), "--min-ffpm");
        Path predictions = SpageCli.input(options, "predictions", manifest);
        long total = 0, kept = 0;
        try (var tab = new GwasE2gTsv(predictions, "#FusionName", "FFPM");
             var out = Files.newBufferedWriter(dir.resolve("predictions.tsv"))) {
            write(out, tab.headers());
            while (tab.next()) {
                total++;
                if (number(tab.get("FFPM"), "FFPM") >= minimum) {
                    write(out, tab.fields());
                    kept++;
                }
            }
        }
        manifest.put("min_ffpm", minimum);
        manifest.put("input_rows", total);
        manifest.put("retained_rows", kept);
    }
}

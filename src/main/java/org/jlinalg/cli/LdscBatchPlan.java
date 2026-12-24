/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.AnalysisFileSupport.Pin;

/** A complete batch specification. No model selection depends on the resulting correlations. */
record LdscBatchPlan(Map<String,Path> traits, List<Pair> pairs, double m, int blocks,
                     Double chiMax, boolean audit, boolean retainRaw, List<Pin> pinned) {
    record Pair(String left, String right, Double h1, Double h2, Double covariance, Double step) {}
    static final String HEADER = "trait1\ttrait2\th2_intercept1\th2_intercept2\tgcov_intercept\ttwo_step";
    private static final int MAX_PAIRS = 100_000;
    static double finite(String value, String field) throws IOException {
        if (value.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?")) {
            double x = Double.parseDouble(value);
            if (Double.isFinite(x) && (x!=0 || new java.math.BigDecimal(value).signum()==0)) return x;
        }
        throw new IOException("Supply a finite decimal for " + field);
    }
    static double positive(String text, String field) throws IOException {
        double x = finite(text, field);
        if (!(x > 0)) throw new IOException("Supply a positive value for " + field);
        return x;
    }
    static Double intercept(String field) throws IOException {
        return field.equals("free") ? null : finite(field, "intercept (or use free)");
    }
    private static void add(List<Pair> pairs, Pair pair) throws IOException {
        if (pairs.size() == MAX_PAIRS)
            throw new IOException("Split the plan into batches of at most " + MAX_PAIRS + " pairs");
        pairs.add(pair);
    }
    static Map<String,Path> readTraits(Path list, Map<String,List<String>> prevalences) throws IOException {
        var result = new LinkedHashMap<String,Path>();
        var seen = new HashSet<Path>();
        try (var reader = FollowupSupport.textReader(list)) {
            String header = reader.readLine();
            boolean extended = prevalences != null
                    && "trait\tfile\tsample_prevalence\tpopulation_prevalence".equals(header);
            if (!extended && !"trait\tfile".equals(header))
                throw new IOException("Use a tab-separated trait and file header");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] f = line.split("\t",-1);
                if (f.length != (extended ? 4 : 2) || !f[0].matches("[A-Za-z0-9][A-Za-z0-9_.-]*") || f[1].isBlank()
                        || !f[1].equals(f[1].strip()) || f[1].contains("\uFFFD"))
                    throw new IOException("Use unique trait IDs (letters, digits, dots, hyphens or underscores) and file paths");
                Path file = list.resolveSibling(f[1]).normalize();
                Path identity = file;
                try { identity = file.toRealPath(); }
                catch (NoSuchFileException | AccessDeniedException ignored) { /* Per-trait SKIP3 below */ }
                if (result.putIfAbsent(f[0],file) != null || !seen.add(identity))
                    throw new IOException("Repeated trait or input file at " + f[0]);
                if (extended) prevalences.put(f[0],List.of(f[2],f[3]));
            }
        }
        if (result.isEmpty()) throw new IOException("Supply at least one trait");
        if (prevalences == null && result.size() < 2) throw new IOException("Supply at least two distinct traits");
        return result;
    }

    private static List<Pair> readPairs(Path file, Map<String,Path> traits) throws IOException {
        var seen = new HashSet<Set<String>>();
        var pairs = new ArrayList<Pair>();
        try (var reader = FollowupSupport.textReader(file)) {
            if (!HEADER.equals(reader.readLine())) throw new IOException("Use this tab-separated pair header: " + HEADER);
            String line;
            while ((line=reader.readLine()) != null) {
                var f = line.split("\t",-1);
                if (f.length != 6 || !traits.containsKey(f[0]) || !traits.containsKey(f[1]) || f[0].equals(f[1]))
                    throw new IOException("Each pair needs two distinct listed trait IDs and four model settings");
                if (!seen.add(Set.of(f[0],f[1]))) throw new IOException("Duplicate or reversed pair " + f[0] + " / " + f[1]);
                var p = new Pair(f[0],f[1],intercept(f[2]),intercept(f[3]),intercept(f[4]),
                        f[5].equals("off") ? null : positive(f[5],"two_step"));
                if (p.step()!=null && (p.h1()!=null || p.h2()!=null || p.covariance()!=null))
                    throw new IOException("Two-step fitting requires three free intercepts. Set two_step to off for fixed intercepts.");
                add(pairs,p);
            }
        }
        if (pairs.isEmpty()) throw new IOException("Provide at least one trait pair");
        return pairs;
    }

    static LdscBatchPlan parse(Map<String,String> opts, Pin reference) throws IOException {
        var pins = new ArrayList<Pin>();
        pins.add(reference);
        Pin list = AnalysisFileSupport.input(opts,"traits");
        pins.add(list);
        var traits = readTraits(list.path(),null);
        List<Pair> pairs;
        if (required(opts,"pairs").equals("all")) {
            String mode = opts.getOrDefault("model","free");
            if (!Set.of("two-step","free","independent","fixed").contains(mode))
                throw new IOException("Choose two-step, free, independent or fixed");
            Double h = mode.equals("fixed") ? 1.0 : null;
            Double cov = h != null || mode.equals("independent") ? 0.0 : null;
            Double step = mode.equals("two-step") ? 30.0 : null;
            pairs = new ArrayList<>();
            var names = List.copyOf(traits.keySet());
            for (int i=0; i<names.size(); i++) for (int j=i+1; j<names.size(); j++)
                add(pairs,new Pair(names.get(i), names.get(j), h, h, cov, step));
        } else {
            if (opts.containsKey("model")) throw new IOException("Remove --model when using an explicit pair file");
            Pin file = AnalysisFileSupport.input(opts,"pairs");
            pins.add(file);
            pairs = readPairs(file.path(),traits);
        }
        Double chi = opts.containsKey("chisq-max") ? positive(opts.get("chisq-max"),"chisq-max") : null;
        if (chi != null && (chi*chi == 0 || !Double.isFinite(chi*chi)))
            throw new IOException("Squared --chisq-max is outside numeric range");
        String audit = opts.getOrDefault("audit-variants","no");
        String policy = opts.getOrDefault("out-of-range-policy","source-summary");
        if (!Set.of("yes","no").contains(audit)) throw new IOException("Choose yes or no for --audit-variants");
        if (!Set.of("source-summary","retain-raw").contains(policy))
            throw new IOException("Choose source-summary or retain-raw for --out-of-range-policy");
        return new LdscBatchPlan(Collections.unmodifiableMap(traits), List.copyOf(pairs),
                positive(required(opts,"m"),"reference M"), FollowupSupport.integer(opts,"n-blocks",200,2,10000),
                chi, audit.equals("yes"), policy.equals("retain-raw"), List.copyOf(pins));
    }
}

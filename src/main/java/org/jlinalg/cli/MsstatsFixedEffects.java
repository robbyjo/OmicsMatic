/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Read MSstats 4.8.7 run summaries, fit each protein and adjust each contrast family. */
final class MsstatsFixedEffects {
    private MsstatsFixedEffects() {}
    static final String HEADER = "Protein\tLabel\tlog2FC\tSE\tTvalue\tDF\tpvalue\tadj.pvalue\tissue"
            + "\tMissingPercentage\tImputationPercentage\tci95_lower\tci95_upper";
    private static final double NA = Double.NaN;
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setQuote(null).setHeader().setSkipHeaderRecord(true)
            .setIgnoreSurroundingSpaces(false).setTrim(false).setIgnoreEmptyLines(false).get();

    private record Weights(String label, double[] values) {}
    private static final class Group {
        int n;
        double mean, sumSquares;
        double total = NA, measured, imputed;
        final Map<String,MsstatsRepeated.Cell> subjects = new LinkedHashMap<>();
        void add(double value, String subject) {
            subjects.computeIfAbsent(subject,k -> new MsstatsRepeated.Cell()).add(value);
            n++;
            double delta = value - mean;
            mean += delta / n;
            sumSquares += delta * (value - mean);
        }
    }
    private record Design(Map<String,Map<String,Group>> proteins, Map<String,Integer> runsPerGroup,
                          boolean coverage, boolean imputed, boolean singleSubject, boolean repeated, boolean multipleRuns) {}
    private static final class Result {
        final String protein, label;
        String issue = "NA";
        double effect = NA, se = NA, t = NA, df = NA, p = NA, q = NA;
        double missing = NA, imputation = NA, lower = NA, upper = NA;
        Result(String protein, String label) { this.protein = protein; this.label = label; }
    }

    static boolean compare(Path runs, Path contrasts, Path out, List<String> warnings,
                           Map<String,Object> manifest) throws IOException {
        Design design = readRuns(runs);
        List<String> groups = List.copyOf(design.runsPerGroup.keySet());
        List<Weights> hypotheses = readContrasts(contrasts, groups);
        List<Result> results = new ArrayList<>();
        Map<String,List<Result>> families = new LinkedHashMap<>();
        var modelRows = new ArrayList<String>();
        var counts = new TreeMap<String,Integer>();
        var states = new TreeMap<String,Integer>();
        int partial = 0, single = 0;
        for (var protein : design.proteins.entrySet()) {
            var observed = protein.getValue();
            int degrees = observed.values().stream().mapToInt(g -> g.n - 1).sum();
            double residual = observed.values().stream().mapToDouble(g -> g.sumSquares).sum();
            var names = groups.stream().filter(observed::containsKey).toList();
            var layout = new MsstatsRepeated.Design(names.stream().map(k -> observed.get(k).subjects).toList());
            var fit = layout.fit(design.repeated,residual);
            modelRows.add(layout.row(protein.getKey(),fit));
            counts.merge(fit.model(),1,Integer::sum);
            states.merge(fit.status(),1,Integer::sum);
            if (layout.partialReplication()) partial++;
            if (layout.singlePerGroup()) single++;
            for (Weights weights : hypotheses) {
                Result r = fit.failed() ? new Result(protein.getKey(),weights.label)
                        : contrast(protein.getKey(), observed, groups, weights, degrees, residual, fit);
                if (fit.failed() && fit.df()==0) r.df=0;
                if (!fit.failed() && design.coverage && observed.size() > 1)
                    coverage(r, design, observed, groups, weights.values);
                results.add(r);
                families.computeIfAbsent(r.label, ignored -> new ArrayList<>()).add(r);
            }
        }
        for (List<Result> family : families.values()) adjust(family);
        long missingSide = results.stream().filter(r -> r.issue.equals("oneConditionMissing")).count();
        long emptyProteins = design.proteins.values().stream().filter(Map::isEmpty).count();
        if (emptyProteins > 0) warnings.add(emptyProteins + " proteins have no observed run intensity. The original emits missing Protein and issue for these rows. Check the source summaries before interpretation.");
        long reported = results.stream().filter(r -> Double.isFinite(r.p) && Double.isFinite(r.effect)
                && Double.isFinite(r.se) && r.se > 0 && Double.isFinite(r.t)).count();
        if (missingSide > 0) warnings.add(missingSide + " comparisons have oneConditionMissing. MSstats assigns signed Inf and adj.pvalue=0 when a contrast side is missing. Exclude these rows from significance claims.");
        if (reported < results.size()) warnings.add((results.size() - reported) + " contrasts lack finite effects and test statistics with positive standard errors. Inspect issue, DF, SE and group coverage before inference.");
        if (reported == 0) warnings.add(0, "UNREPORTABLE ANALYSIS. No estimable comparison with positive residual variance. Review group coverage and independent technical measurements.");
        if (!design.coverage || !design.imputed) warnings.add("Some feature coverage or imputation metadata were unavailable. Supply the original run-summary count columns to obtain both percentages.");
        if (design.singleSubject) warnings.add("Single-subject technical contrasts describe the measured material. Use biological replicates for population inference.");
        if (partial>0) warnings.add("WARNING. "+partial+" proteins have both single and replicated cells. "
                +"MSstats 4.8.7 uses its technical-replicate branch only when every observed subject-condition cell has multiple runs. Check models.tsv.");
        if (single>0 && !design.singleSubject) warnings.add(single+" proteins have only one subject per observed condition. "
                +"Review the fixed fits in models.tsv before interpreting population differences.");
        for (String state : List.of("boundary","competingZero","aliasedComponents","noTestDF","unidentifiable","unstableREML","zeroResidual")) {
            if (!states.containsKey(state)) continue;
            String action = switch (state) {
                case "competingZero" -> "Zero subject variance is also a local optimum. The native fit used a better positive-variance solution. "
                        +"Compare fitted variances, effects and adjusted decisions with the original MSstats analysis before interpretation.";
                case "boundary" -> "A fitted variance component is near zero. Inspect the original fit before interpretation.";
                case "aliasedComponents" -> "Subject and interaction intercepts coincide. Only their combined contribution is estimable.";
                case "noTestDF" -> "No residual test degrees of freedom. Check the design and collect independent measurements.";
                case "zeroResidual" -> "No residual variation. Do not infer significance from a zero SE.";
                default -> "The random effects could not be estimated. Use msstats dda with original features and check replication.";
            };
            warnings.add("WARNING. "+states.get(state)+" proteins with "+state+" in models.tsv. "+action);
        }
        manifest.put("analysis_status", reported == 0 ? "unreportable" : warnings.isEmpty() ? "completed" : "completed-with-warnings");
        manifest.put("comparison_rows", results.size());
        manifest.put("estimable_rows", reported);
        manifest.put("model", counts.containsKey("subject") || counts.containsKey("subject+condition:subject")
                ? "MSstats 4.8.7 per-protein model selection" : "lm(ABUNDANCE ~ GROUP)");
        manifest.put("design", design.singleSubject ? "single biological subject" :
                design.repeated ? "subjects measured across conditions" :
                design.multipleRuns ? "independent subjects with technical replication" :
                "independent biological subjects, one run per subject");
        manifest.put("models", counts);
        manifest.put("model_status", states);
        try (BufferedWriter writer = Files.newBufferedWriter(out.resolve("models.tsv"))) {
            writer.write(MsstatsRepeated.HEADER);
            writer.newLine();
            for (String line : modelRows) { writer.write(line); writer.newLine(); }
        }
        try (BufferedWriter writer = Files.newBufferedWriter(out.resolve("comparisons.tsv"))) {
            writer.write(HEADER); writer.write('\n');
            for (Result r : results) {
                writer.write(r.protein + "\t" + r.label + "\t" + String.join("\t",
                        number(r.effect), number(r.se), number(r.t), number(r.df), number(r.p),
                        number(r.q), r.issue, number(r.missing), number(r.imputation), number(r.lower), number(r.upper)) + "\n");
            }
        }
        return reported > 0;
    }

    private static Design readRuns(Path path) throws IOException {
        var proteins = new TreeMap<String,Map<String,Group>>();
        var runGroups = new HashMap<String,String>();
        var runsPerGroup = new TreeMap<String,Integer>();
        var seen = new HashMap<String,Set<String>>();
        var runSubjects = new HashMap<String,String>();
        var subjectRuns = new HashMap<String,String>();
        var subjectGroups = new HashMap<String,String>();
        boolean repeatedSubject = false, repeated = false;
        try (var reader = FollowupSupport.textReader(path); CSVParser table = TSV.parse(reader)) {
            var header = columns(table, List.of("Protein","GROUP","SUBJECT","RUN","LogIntensities"));
            boolean coverage = header.contains("TotalGroupMeasurements");
            boolean imputed = header.contains("NumImputedFeature");
            if (coverage != header.contains("NumMeasuredFeature") || imputed && !coverage)
                throw new IOException("Supply TotalGroupMeasurements and NumMeasuredFeature together with optional NumImputedFeature.");
            for (CSVRecord row : table) {
                if (!row.isConsistent()) throw new IOException("Ragged run-summary row " + row.getRecordNumber());
                String protein = id(row,"Protein"), group = id(row,"GROUP"), run = id(row,"RUN");
                String current = id(row,"SUBJECT");
                String priorSubject = runSubjects.putIfAbsent(run,current);
                if (priorSubject != null && !priorSubject.equals(current)) throw new IOException("RUN has inconsistent subject assignments: " + run);
                String priorGroup = subjectGroups.putIfAbsent(current,group);
                if (priorGroup != null && !priorGroup.equals(group)) repeated = true;
                String priorRun = subjectRuns.putIfAbsent(current,run);
                if (priorRun != null && !priorRun.equals(run)) repeatedSubject = true;
                String previous = runGroups.putIfAbsent(run, group);
                if (previous == null) runsPerGroup.merge(group, 1, Integer::sum);
                else if (!previous.equals(group)) throw new IOException("RUN has inconsistent group assignments: " + run);
                if (!seen.computeIfAbsent(protein,k -> new HashSet<>()).add(run))
                    throw new IOException("Duplicate Protein/RUN: " + protein + "/" + run + ". Supply a single normalized run table.");
                var observed = proteins.computeIfAbsent(protein,k -> new LinkedHashMap<>());
                String raw = row.get("LogIntensities");
                if (raw.equals("NA") || raw.equals("NaN") || raw.isEmpty()) continue;
                double value = finite(raw, "LogIntensities");
                Group g = observed.computeIfAbsent(group,k -> new Group());
                g.add(value,current);
                if (coverage) {
                    double total = count(row,"TotalGroupMeasurements",false);
                    if (Double.isFinite(g.total) && total != g.total)
                        throw new IOException("TotalGroupMeasurements varies within " + protein + "/" + group);
                    g.total = total;
                    g.measured += count(row,"NumMeasuredFeature",true);
                    if (imputed) g.imputed += count(row,"NumImputedFeature",true);
                }
            }
            if (proteins.isEmpty() || runsPerGroup.size() < 2) throw new IOException("Provide measurements for at least two study conditions.");
            boolean singleSubject = subjectRuns.size() == 1;
            return new Design(proteins, runsPerGroup, coverage, imputed, singleSubject, repeated, repeatedSubject);
        }
    }

    private static List<Weights> readContrasts(Path path, List<String> groups) throws IOException {
        try (var reader = FollowupSupport.textReader(path); CSVParser table = TSV.parse(reader)) {
            var header = columns(table,List.of("Label"));
            if (!header.get(0).equals("Label") || header.size() != groups.size()+1 ||
                    !header.containsAll(groups)) throw new IOException("Contrast header must contain Label followed by every input group exactly once.");
            var weights = new ArrayList<Weights>();
            var seen = new HashSet<String>();
            for (CSVRecord row : table) {
                if (!row.isConsistent()) throw new IOException("Ragged contrast row " + row.getRecordNumber());
                String label = id(row,"Label");
                if (!seen.add(label)) throw new IOException("Duplicate contrast Label: " + label);
                double[] values = new double[groups.size()];
                double positive = 0, negative = 0;
                for (int i=0; i<values.length; i++) {
                    double w = finite(row.get(groups.get(i)), "contrast weight");
                    values[i] = w;
                    if (w > 0) positive += w; else negative -= w;
                }
                if (!Double.isFinite(positive + negative) || positive <= 0 || negative <= 0 ||
                        Math.abs(positive-negative) > 1e-12 * (positive+negative))
                    throw new IOException("Provide finite, nonzero, zero-sum weights for contrast " + label);
                weights.add(new Weights(label, values));
            }
            if (weights.isEmpty()) throw new IOException("Provide at least one named contrast.");
            return weights;
        }
    }

    private static Result contrast(String protein, Map<String,Group> observed, List<String> groups,
                                   Weights weights, int df, double residual, MsstatsRepeated.Fit fit) {
        // After dropping every abundance the 4.8.7 fit error fallback loses the protein ID.
        if (observed.isEmpty()) return new Result("NA",weights.label);
        Result r = new Result(protein, weights.label);
        boolean missingPositive = false, missingNegative = false;
        double estimate = 0, scale = 0, observedWeight = 0;
        for (int i=0; i<groups.size(); i++) {
            double w = weights.values[i];
            if (w == 0) continue;
            Group g = observed.get(groups.get(i));
            if (g == null) {
                if (w > 0) missingPositive = true; else missingNegative = true;
            } else {
                observedWeight = w;
                estimate += w * g.mean;
                scale += w*w / g.n;
            }
        }
        if (observed.size() <= 1) {
            if (observedWeight == 0) r.issue = "completeMissing";
            else {
                r.issue = "oneConditionMissing";
                r.effect = Math.copySign(Double.POSITIVE_INFINITY, observedWeight);
            }
        } else if (missingPositive || missingNegative) {
            if (missingPositive && missingNegative) r.issue = "completeMissing";
            else {
                r.issue = "oneConditionMissing";
                r.effect = missingPositive ? Double.NEGATIVE_INFINITY : Double.POSITIVE_INFINITY;
            }
        } else {
            if (fit.beta()!=null) {
                double[] c = new double[observed.size()];
                int k=0;
                for (int i=0;i<groups.size();i++) if (observed.containsKey(groups.get(i))) c[k++]=weights.values[i];
                df = fit.df();
                estimate = fit.effect(c);
                r.se = fit.se(c);
            } else if (df>0) r.se = Math.sqrt(residual / df * scale);
            r.effect = estimate;
            r.df = df;
            r.t = estimate / r.se;
            if (df > 0) {
                // 4.8.7 comparison_contrasts.cpp subtracts the lower-tail CDF from one.
                if (!Double.isNaN(r.t)) r.p = 2 * (1 - jdistlib.T.cumulative(Math.abs(r.t),df,true,false));
                double margin = jdistlib.T.quantile(.975,df,true,false) * r.se;
                r.lower = estimate - margin;
                r.upper = estimate + margin;
            }
        }
        return r;
    }

    private static void coverage(Result r, Design design, Map<String,Group> observed,
                                 List<String> groups, double[] weights) {
        double total = 0, measured = 0, imputed = 0, features = 0;
        boolean absent = observed.size() != groups.size();
        // 4.8.7 merges absent groups in sorted order, otherwise counts are in input group order.
        List<String> countOrder = absent ? groups : List.copyOf(observed.keySet());
        if (absent) {
            for (var entry : observed.entrySet())
                features = Math.max(features, Math.ceil(entry.getValue().total / design.runsPerGroup.get(entry.getKey())));
        }
        for (int i=0; i<weights.length; i++) {
            if (weights[i] == 0) continue;
            String name = countOrder.get(i);
            Group g = observed.get(name);
            if (g == null) total += features * design.runsPerGroup.get(name);
            else { total += g.total; measured += g.measured; imputed += g.imputed; }
        }
        r.missing = 1 - measured/total;
        if (design.imputed) r.imputation = imputed/total;
    }

    private static void adjust(List<Result> family) {
        List<Result> finite = family.stream().filter(r -> Double.isFinite(r.p))
                .sorted(Comparator.comparingDouble((Result r) -> r.p).reversed()).toList();
        double previous = 1;
        int n = finite.size();
        for (int i=0; i<n; i++) {
            Result r = finite.get(i);
            previous = Math.min(previous, r.p * n/(n-i));
            r.q = previous;
        }
        for (Result r : family) if (r.issue.equals("oneConditionMissing")) r.q = 0;
    }

    private static List<String> columns(CSVParser table, List<String> required) throws IOException {
        var header = table.getHeaderNames();
        if (header.stream().anyMatch(String::isBlank) || new HashSet<>(header).size() != header.size()
                || !header.containsAll(required)) throw new IOException("Require unique headers including " + required);
        return header;
    }
    private static String id(CSVRecord row, String key) throws IOException {
        String s = row.get(key);
        if (s.isBlank() || s.equals("NA")) throw new IOException("Missing " + key + " in row " + row.getRecordNumber());
        return s;
    }
    private static double finite(String raw, String key) throws IOException {
        try {
            double value = Double.parseDouble(raw);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) { /* use the field-specific diagnosis below */ }
        throw new IOException("Expected a finite number for " + key + ", got " + raw);
    }
    private static double count(CSVRecord row, String key, boolean naRm) throws IOException {
        String raw = row.get(key);
        if (naRm && (raw.equals("NA") || raw.equals("NaN") || raw.isEmpty())) return 0;
        double n = finite(raw,key);
        if (n < 0 || Math.rint(n) != n) throw new IOException("Expected nonnegative integer " + key);
        return n;
    }
    private static String number(double x) {
        if (Double.isNaN(x)) return "NA";
        if (Double.isInfinite(x)) return x > 0 ? "Inf" : "-Inf";
        return Double.toString(x);
    }
}

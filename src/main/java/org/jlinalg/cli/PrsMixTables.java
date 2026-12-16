/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class PrsMixTables {
    private PrsMixTables() {}
    private static final Set<String> REQUIRED = Set.of("sample_id","fold","response");
    record Screen(Set<String> all, Map<String,String> selected) {}
    record Row(String id, int fold, double y, double[] x) {}
    record Data(GlmnetInput training, List<Row> test, int covariates, double[] means, double[] sd) {}

    static Screen select(Path file, Path dir, String target, String mode) throws IOException {
        var all = new HashSet<String>();
        var selected = new LinkedHashMap<String,String>();
        boolean targetPresent = false;
        try (var t = open(file,"score","trait","power","p");
             var w = output(dir,"screen.tsv","score","trait","power","p","decision")) {
            for (var r : t) {
                String name = field(r,"score"), trait = field(r,"trait");
                if (REQUIRED.contains(name) || !all.add(name)) throw new IOException("Reserved or duplicate score " + name);
                targetPresent |= trait.equals(target);
                double power = number(field(r,"power"),"power"), p = number(field(r,"p"),"p");
                if (power < 0 || power > 1 || p < 0 || p > 1)
                    throw new IOException("Use p and power in [0,1] for " + name);
                String reason = mode.equals("target") && !target.equals(trait) ? "other_trait"
                        : power <= .95 ? "power" : p > .05 ? "p" : "selected";
                if (reason.equals("selected")) selected.put(name,trait);
                w.printRecord(name,trait,power,p,reason);
            }
        }
        if (!targetPresent) throw new IOException("No screen entry for target trait " + target);
        if (selected.isEmpty()) throw new IOException("No eligible score. Check training p values, power, trait and mode");
        return new Screen(all,selected);
    }

    static Data read(Path file, Screen screen, String adjust, String family, double[] grid, double alpha)
            throws IOException {
        var names = new ArrayList<>(screen.selected.keySet());
        var expected = new HashSet<>(REQUIRED);
        expected.addAll(screen.all);
        if (adjust != null) {
            for (String key : adjust.split(",",-1)) {
                if (key.isBlank() || !expected.add(key)) throw new IOException("Check covariate name " + key);
                names.add(key);
            }
        }
        List<Row> train = new ArrayList<>(), test = new ArrayList<>();
        Set<String> ids = new HashSet<>();
        int[] counts = new int[6];
        int p = names.size();
        try (var t = open(file,"sample_id","fold","response")) {
            if (!new HashSet<>(t.getHeaderNames()).equals(expected))
                throw new IOException("Check input columns against the screen and --covariates. Supply every named score exactly once");
            for (var r : t) {
                String id = field(r,"sample_id");
                if (!ids.add(id)) throw new IOException("Repeated sample_id across rows or folds: " + id);
                String f = field(r,"fold");
                if (!f.matches("[0-5]")) throw new IOException("Use validation fold 0 or a training fold 1..5");
                int fold = Integer.parseInt(f);
                double y = number(field(r,"response"),"response");
                if (family.equals("binomial") && y != 0 && y != 1) throw new IOException("Use binary response 0 or 1");
                double[] x = new double[p];
                for (int j = 0; j < p; j++) x[j] = number(field(r,names.get(j)),names.get(j));
                (fold == 0 ? test : train).add(new Row(id,fold,y,x));
                counts[fold]++;
            }
        }
        for (int i = 0; i <= 5; i++) if (counts[i] == 0) throw new IOException("Missing fold " + i);
        if (test.stream().allMatch(r -> r.y == test.get(0).y))
            throw new IOException("Validation requires varying responses and both classes for binomial traits");
        int n = train.size();
        double[] means = new double[p], sd = new double[p];
        for (int j = 0; j < p; j++) {
            for (Row r : train) means[j] += r.x[j] / n;
            double norm = 0;
            boolean varies = false;
            for (Row r : train) {
                norm = Math.hypot(norm,r.x[j] - means[j]);
                varies |= r.x[j] != train.get(0).x[j];
            }
            sd[j] = norm / Math.sqrt(n-1);
            if (!varies || !Double.isFinite(sd[j]) || sd[j] <= 0)
                throw new IOException("Invalid training scale for " + names.get(j) + ". Remove constant predictors");
            for (Row r : train) r.x[j] = (r.x[j]-means[j]) / sd[j];
        }
        var training = new GlmnetInput(train.stream().map(Row::id).toArray(String[]::new),
                names.toArray(String[]::new),train.stream().map(Row::x).toArray(double[][]::new),
                train.stream().mapToDouble(Row::y).toArray(),train.stream().mapToInt(Row::fold).toArray(),
                grid,alpha,family,true,true);
        return new Data(training,test,p-screen.selected.size(),means,sd);
    }

    private static final class Variant {
        final String effect, other;
        final BitSet scores = new BitSet();
        double sum;
        Variant(String effect, String other) { this.effect = effect; this.other = other; }
    }

    static void project(Path file, Path dir, Screen screen, Map<String,Double> weights) throws IOException {
        var indices = new HashMap<String,Integer>();
        for (String name : screen.all) indices.put(name,indices.size());
        var seen = new HashSet<String>();
        var panel = new LinkedHashMap<String,Variant>();
        try (var t = open(file,"variant","effect_allele","other_allele","score","beta")) {
            for (var r : t) {
                String id = field(r,"variant"), name = field(r,"score");
                String effect = field(r,"effect_allele"), other = field(r,"other_allele");
                double beta = number(field(r,"beta"),"beta");
                if (!indices.containsKey(name)) throw new IOException("Unknown effect score " + name);
                if (id.equals(".") || effect.equals(other) || !effect.matches("[ACGT]+") || !other.matches("[ACGT]+"))
                    throw new IOException("Supply named variants with distinct uppercase A/C/G/T alleles");
                var v = panel.computeIfAbsent(id,k -> new Variant(effect,other));
                if (!v.effect.equals(effect) || !v.other.equals(other))
                    throw new IOException("Align every effect to the same allele pair for " + id);
                int index = indices.get(name);
                if (v.scores.get(index)) throw new IOException("Duplicate effect for " + id + " and " + name);
                v.scores.set(index);
                v.sum += beta * weights.getOrDefault(name,0.0);
                if (!Double.isFinite(v.sum)) throw new IOException("Combined effect overflow for " + id);
                seen.add(name);
            }
        }
        if (!seen.containsAll(weights.keySet())) throw new IOException("Supply effects for every selected score");
        try (var w = output(dir,"variants.tsv","variant","effect_allele","other_allele","combined_beta")) {
            for (var row : panel.entrySet()) {
                Variant v = row.getValue();
                w.printRecord(row.getKey(),v.effect,v.other,v.sum);
            }
        }
    }
}

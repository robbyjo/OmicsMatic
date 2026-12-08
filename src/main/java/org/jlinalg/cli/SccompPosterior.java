/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.cytometry.CytometryIntensitySummary;

/** Directional effect tests and ranked posterior FDR from sccomp 2.0.0. */
final class SccompPosterior {
    private record Effect(String component, String parameter, String group) {}
    private record Test(String component, String parameter) {}
    private record Summary(Effect effect, double lower, double median, double upper,
                           int positive, int negative, int draws, double nullProbability) {}
    private static final Comparator<Effect> ORDER = Comparator.comparing(Effect::component)
            .thenComparing(Effect::parameter,SccompCli.LABEL_ORDER).thenComparing(Effect::group,SccompCli.LABEL_ORDER);
    private static final Comparator<Test> TEST_ORDER = Comparator.comparing(Test::component)
            .thenComparing(Test::parameter,SccompCli.LABEL_ORDER);

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        double threshold = NumbatTable.numeric(options.getOrDefault("threshold","0.1"),"threshold",false);
        double alpha = NumbatTable.numeric(options.getOrDefault("false-positive-rate","0.05"),"false-positive-rate",false);
        if (threshold < 0 || alpha <= 0 || alpha >= 1) throw new IOException("Use a nonnegative effect threshold and a tail probability strictly between zero and one");
        var effects = readDraws(ExpansionHunterCli.input(options,"draws",manifest),warnings);
        if (options.containsKey("contrasts")) {
            var contrasts = readContrasts(ExpansionHunterCli.input(options,"contrasts",manifest));
            effects = contrastDraws(effects,contrasts,work);
            manifest.put("linear_contrasts",contrasts.size());
        }
        var families = new TreeMap<Test,List<Summary>>(TEST_ORDER);
        for (var entry : effects.entrySet()) {
            double[] x = entry.getValue().values().stream().mapToDouble(Double::doubleValue).toArray();
            int pos = 0, neg = 0;
            for (double v : x) {
                if (v > threshold) pos++;
                if (v < -threshold) neg++;
            }
            var e = entry.getKey();
            var row = new Summary(e,CytometryIntensitySummary.quantileType7(x,alpha/2),
                    CytometryIntensitySummary.quantileType7(x,0.5),CytometryIntensitySummary.quantileType7(x,1-alpha/2),
                    pos,neg,x.length,1.0-(double)Math.max(pos,neg)/x.length);
            families.computeIfAbsent(new Test(e.component,e.parameter),k -> new ArrayList<>()).add(row);
        }
        try (var out = VariantScoreAnalysis.output(work,"tests.tsv","cell_group","component","parameter","lower","effect","upper",
                "positive_draws","negative_draws","draws","pH0","FDR")) {
            for (var rows : families.values()) {
                // R groups character cell_group in C-locale order before its stable arrange(value).
                rows.sort(Comparator.comparingDouble(Summary::nullProbability));
                double runningNull = 0;
                for (int rank=0;rank<rows.size();rank++) {
                    Summary s = rows.get(rank);
                    runningNull += s.nullProbability;
                    out.printRecord(s.effect.group,s.effect.component,s.effect.parameter,s.lower,s.median,s.upper,
                            s.positive,s.negative,s.draws,s.nullProbability,runningNull/(rank+1));
                }
            }
        }
        manifest.put("summaries",effects.size()); manifest.put("source_version","2.0.0");
        manifest.put("threshold",threshold); manifest.put("false_positive_rate",alpha);
    }

    private static long index(CSVRecord row, String column) throws IOException {
        long n = NumbatTable.count(row,column);
        if (n < 1 || n > Integer.MAX_VALUE) throw new IOException("Expected positive integer " + column + " at row " + row.getRecordNumber());
        return n;
    }
    private static String component(CSVRecord row) throws IOException {
        String component = row.get("component");
        if (!component.equals("composition") && !component.equals("variability"))
            throw new IOException("Use composition or variability in column component");
        return component;
    }
    private static TreeMap<Effect,Map<Long,Double>> readDraws(Path path,List<String> warnings) throws IOException {
        boolean sawGlobalIds = false, sawChainIds = false;
        var effects = new TreeMap<Effect,Map<Long,Double>>(ORDER);
        try (var in = new NumbatTable(path,"parameter","cell_group","draw")) {
            boolean longFormat = in.has("value");
            if (longFormat) in.require("component"); else in.require("beta");
            boolean chains = in.has("chain");
            for (CSVRecord row; (row=in.next())!=null;) {
                var effect = new Effect(longFormat?component(row):"composition",SccompCli.label(row,"parameter"),SccompCli.label(row,"cell_group"));
                // The original 2.0.0 accessor can return a blank .chain while
                // retaining globally unique .draw values from the underlying Stan fit.
                boolean suppliedChain = chains && !NumbatTable.missing(row.get("chain"));
                sawChainIds |= suppliedChain;
                sawGlobalIds |= !suppliedChain;
                if (sawChainIds && sawGlobalIds) throw new IOException("Mixed present and missing chain identifiers; restore either a complete chain mapping or globally unique draw IDs");
                long draw = ((suppliedChain ? index(row,"chain") : 0L) << 32) | index(row,"draw");
                String field = longFormat ? "value" : "beta";
                double value = NumbatTable.numeric(row.get(field),field,false);
                if (effects.computeIfAbsent(effect,k -> new LinkedHashMap<>()).putIfAbsent(draw,value) != null)
                    throw new IOException("Duplicate draw identity for an effect at row " + row.getRecordNumber());
            }
        }
        if (effects.isEmpty()) throw new IOException("No posterior draws found");
        if (sawGlobalIds) warnings.add("Used globally unique draw IDs within each effect. For chain-specific diagnostics supply the original Stan chain mapping.");
        return effects;
    }
    private static Map<Test,Map<String,Double>> readContrasts(Path path) throws IOException {
        var terms = new TreeMap<Test,Map<String,Double>>(TEST_ORDER);
        try (var in = new NumbatTable(path,"contrast","component","parameter","weight")) {
            for (CSVRecord row; (row=in.next())!=null;) {
                var test = new Test(component(row),SccompCli.label(row,"contrast"));
                String term = SccompCli.label(row,"parameter");
                double weight = NumbatTable.numeric(row.get("weight"),"weight",false);
                if (terms.computeIfAbsent(test,k -> new LinkedHashMap<>()).putIfAbsent(term,weight) != null)
                    throw new IOException("Duplicate term " + term + " in contrast " + test.parameter);
            }
        }
        if (terms.isEmpty()) throw new IOException("No contrasts found");
        return terms;
    }
    private static TreeMap<Effect,Map<Long,Double>> contrastDraws(Map<Effect,Map<Long,Double>> effects,
            Map<Test,Map<String,Double>> contrasts,Path work) throws IOException {
        var result = new TreeMap<Effect,Map<Long,Double>>(ORDER);
        try (var out = VariantScoreAnalysis.output(work,"contrast-draws.tsv","cell_group","parameter","component","chain","draw","value")) {
            for (var test : contrasts.entrySet()) {
                var groups = new TreeSet<String>(SccompCli.LABEL_ORDER);
                for (Effect e : effects.keySet()) if (e.component.equals(test.getKey().component)) groups.add(e.group);
                if (groups.isEmpty()) throw new IOException("No draws for contrast component " + test.getKey().component);
                for (String group : groups) {
                    var combined = new TreeMap<Long,Double>();
                    boolean first = true;
                    for (var term : test.getValue().entrySet()) {
                        var draws = effects.get(new Effect(test.getKey().component,term.getKey(),group));
                        if (draws == null || (!first && !draws.keySet().equals(combined.keySet())))
                            throw new IOException("Missing paired draws for " + group + " and contrast term " + term.getKey());
                        draws.forEach((id,value) -> combined.merge(id,term.getValue()*value,Double::sum));
                        first = false;
                    }
                    var effect = new Effect(test.getKey().component,test.getKey().parameter,group);
                    for (var draw : combined.entrySet()) {
                        if (!Double.isFinite(draw.getValue())) throw new IOException("Nonfinite linear contrast for " + effect.parameter);
                        long id = draw.getKey();
                        out.printRecord(group,effect.parameter,effect.component,(id>>>32)==0?"":Long.toString(id>>>32),id&0xffffffffL,draw.getValue());
                    }
                    result.put(effect,combined);
                }
            }
        }
        return result;
    }
}

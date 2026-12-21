/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Univariate twin analyses, including the adjusted fatty-acid models of R049. */
final class TwinAceCli {
    private TwinAceCli() {}

    private static final String HELP = """
            openmx ace --input twins.tsv --traits CSV [--covariates CSV] [--models ACE,AE,CE,E]
              [--missing complete|fiml] --out NEW
            openmx r049 --input twins.tsv --tissue adipose|serum --traits CSV --out NEW
              Complete pairs, ACE, shared age slope. Adipose adds three sensitivity models
              using BMI and/or adipocyte,macrophage,MVEC.
            Both: [--derived traits.tsv] [--transform raw|rank] [--offset 0.5]
              [--engine java|openmx] [--rscript PATH] [--timeout SECONDS]
              Long TSV columns pair, twin (1/2), zygosity (MZ/DZ), outcomes and covariates.
              Defaults: Java, ACE, complete pairs, raw for ace and rank for r049.
              Rank over all observed values per trait before exclusions. See docs/literature/openmx.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            boolean study = op.equals("r049");
            var keys = new HashSet<>(Set.of("input","traits","derived","transform","offset",
                    "engine","rscript","timeout","out"));
            if (study) keys.add("tissue");
            else if (op.equals("ace")) keys.addAll(List.of("covariates","models","missing"));
            else throw new IllegalArgumentException("Choose openmx ace or r049");
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return execute("openmx",op,o,out,err,(dir,m,w) -> analyze(study,o,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See openmx --help.");
            return 2;
        }
    }

    private record Adjustment(String name, List<String> terms) {}

    private static void analyze(boolean study, Map<String,String> o, Path dir, Map<String,Object> m,
                                List<String> w) throws Exception {
        String tissue = study ? required(o,"tissue") : "";
        boolean adipose = tissue.equals("adipose");
        if (study && !adipose && !tissue.equals("serum")) throw new IOException("Choose adipose or serum");
        boolean fiml = choose(o.getOrDefault("missing","complete"),"complete","fiml");
        boolean rank = choose(o.getOrDefault("transform",study ? "rank" : "raw"),"raw","rank");
        boolean external = choose(o.getOrDefault("engine","java"),"java","openmx");
        if (!external && (o.containsKey("rscript") || o.containsKey("timeout")))
            throw new IOException("Use --engine openmx with --rscript or --timeout");
        if (!rank && o.containsKey("offset")) throw new IOException("--offset requires --transform rank");
        double offset = number(o.getOrDefault("offset","0.5"),"offset");
        var models = List.of(o.getOrDefault("models","ACE").split(",",-1));
        if (!Set.of("ACE","AE","CE","E").containsAll(models) || new HashSet<>(models).size() != models.size())
            throw new IOException("Choose distinct models from ACE,AE,CE,E");
        var traits = List.of(required(o,"traits").split(",",-1));
        var sets = new ArrayList<Adjustment>();
        if (study) {
            sets.add(new Adjustment("age",List.of("age")));
            if (adipose) {
                sets.add(new Adjustment("age_cell_types",List.of("age","adipocyte","macrophage","MVEC")));
                sets.add(new Adjustment("age_bmi",List.of("age","BMI")));
                sets.add(new Adjustment("age_bmi_cell_types",List.of("age","BMI","adipocyte","macrophage","MVEC")));
            }
            w.add("R049 uses common linear covariate slopes here. The paper does not specify the exact mean model. "
                    + (rank ? "Check the assumed rank population, ties and offset." : "Verify that supplied traits are already normalized."));
        } else {
            sets.add(new Adjustment("custom",o.containsKey("covariates")
                    ? List.of(required(o,"covariates").split(",",-1)) : List.of()));
        }
        for (var set : sets) {
            if (set.terms.contains("(Intercept)") || new HashSet<>(set.terms).size() != set.terms.size())
                throw new IOException("Use distinct covariates and omit the implicit (Intercept)");
        }
        var terms = sets.stream().flatMap(s -> s.terms.stream()).distinct().toList();
        var file = input(o,"input");
        var derived = o.containsKey("derived") ? input(o,"derived") : null;
        m.put("input_sha256",file.sha256());
        if (derived != null) m.put("derived_sha256",derived.sha256());
        m.put("engine",external ? "openmx" : "java");
        m.put("missing",fiml ? "fiml" : "complete");
        m.put("transform",rank ? "rank" : "raw");
        if (rank) m.put("rank_offset",offset);
        m.put("models",models);
        m.put("traits",traits);
        var data = TwinAceData.read(file.path(),derived == null ? null : derived.path(),traits,terms,rank,offset);
        var mx = external ? new TwinAceOpenMx(dir,o,m,w) : null;
        try (var estimates = output(dir,"estimates.tsv","trait","adjustment","model","mz","dz","complete_mz",
                     "complete_dz","singletons","omitted_pairs","ranked_observations","A","C","E","h2","c2","e2",
                     "r_mz","r_dz","minus2ll","aic","boundary");
             var coefficients = output(dir,"coefficients.tsv","trait","adjustment","model","term","estimate")) {
            for (String trait : traits) for (var set : sets) {
                var s = data.sample(trait,set.terms,fiml);
                int mz = 0, cm = 0, cd = 0;
                for (int i = 0; i < s.y().length; i++) {
                    if (s.mz()[i]) mz++;
                    if (Double.isNaN(s.y()[i][0]) || Double.isNaN(s.y()[i][1])) continue;
                    if (s.mz()[i]) cm++;
                    else cd++;
                }
                String id = trait + " / " + set.name;
                int singles = s.y().length-cm-cd;
                if (s.incompletePairs() > 0) w.add(id + " omitted " + s.omittedPairs()
                        + " pairs and retained " + singles + " singletons. Check missing outcomes and covariates."
                        + (rank ? " Ranking precedes exclusions." : ""));
                if (study && (cm != (adipose ? 105 : 88) || cd != (adipose ? 138 : 107)))
                    w.add(id + " has " + cm + " MZ and " + cd + " DZ complete pairs. R049 reports "
                            + (adipose ? "105 MZ and 138 DZ." : "88 MZ and 107 DZ."));
                for (String model : models) {
                    var fit = external ? mx.fit(s,model) : TwinAceModel.fit(s.y(),s.x(),s.mz(),model);
                    double a = fit.a(), c = fit.c(), e = fit.e(), v = a+c+e;
                    double aic = fit.minus2LogLikelihood() + 2.0*(model.length()+fit.beta().length);
                    if (!Double.isFinite(v) || !(a >= 0 && c >= 0 && e > 0) || !Double.isFinite(aic))
                        throw new IOException("Invalid fit for " + id + " / " + model + ". Check outcome scale and design");
                    String edge = (model.contains("A") && a/v < 1e-7 ? "A" : "")
                            + (model.contains("C") && c/v < 1e-7 ? "C" : "") + (e/v < 1e-7 ? "E" : "");
                    if (!edge.isEmpty()) w.add(id + " / " + model + " near zero for " + edge
                            + ". Review boundary estimates before inference.");
                    estimates.printRecord(trait,set.name,model,mz,s.y().length-mz,cm,cd,singles,s.omittedPairs(),
                            s.rankedObservations(),a,c,e,a/v,c/v,e/v,(a+c)/v,(0.5*a+c)/v,
                            fit.minus2LogLikelihood(),aic,edge.isEmpty() ? "-" : edge);
                    for (int i = 0; i < fit.beta().length; i++) {
                        if (!Double.isFinite(fit.beta()[i])) throw new IOException("Nonfinite coefficient for " + id);
                        coefficients.printRecord(trait,set.name,model,i == 0 ? "(Intercept)" : set.terms.get(i-1),fit.beta()[i]);
                    }
                }
            }
        }
        file.check();
        if (derived != null) derived.check();
    }

    private static boolean choose(String s, String first, String second) throws IOException {
        if (first.equals(s)) return false;
        if (second.equals(s)) return true;
        throw new IOException("Choose " + first + " or " + second + ", found " + s);
    }
}

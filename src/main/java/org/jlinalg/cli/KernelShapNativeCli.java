/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

public final class KernelShapNativeCli {
    private KernelShapNativeCli() {}

    public static final String HELP = """
        kernelshap explain --model coefficients.tsv --link identity|logit --data X.tsv --background bg.tsv
          [--weights weights.tsv] --out NEW
        kernelshap explain --coalitions values.tsv --features names.txt --out NEW
        Both inputs accept --method auto|exact|hybrid|sampling, --hybrid-degree D, --paired true,
          --m EVEN, --max-iter N, --tol T, --seed INTEGER or --draws paired.tsv.
        Coefficients: feature plus output columns, including one (Intercept) row. X/background:
          sample plus numeric feature columns. Weights: sample, weight. For the study's log odds, use identity.
        Model-independent coalition values: sample, mask (0/1 in feature-file order), output columns.
          Supply predictions averaged over one common background for every coalition requested.
        Output shap.tsv (sample, output, feature, shap, se), predictions.tsv, diagnostics.tsv and manifest.
        Auto enumerates exactly through eight features. Exact enumeration grows exponentially.
        """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return args.length == 0 ? 2 : 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("model","link","data","background","weights","features",
                    "coalitions","out","method","hybrid-degree","paired","m","tol","max-iter","seed","draws"));
            return VariantScoreAnalysis.execute("kernelshap","explain",options,out,err,(dir,manifest,warnings) -> {
                KernelShapInputs.Input input;
                if (options.containsKey("coalitions")) {
                    for (String key : List.of("model","link","data","background","weights"))
                        if (options.containsKey(key)) throw new IOException("--coalitions cannot be combined with --" + key);
                    input = KernelShapInputs.coalitions(path(options,"features"),path(options,"coalitions"));
                    manifest.put("prediction_source","externally evaluated background-averaged coalition predictions");
                } else {
                    if (options.containsKey("features")) throw new IOException("--features is used with --coalitions");
                    input = KernelShapInputs.model(path(options,"model"),path(options,"data"),path(options,"background"),
                            options.containsKey("weights") ? path(options,"weights") : null,
                            FollowupSupport.required(options,"link"));
                    manifest.put("prediction_source","coefficient table, " + options.get("link") + " output");
                }
                int p = input.features().size();
                String method = options.getOrDefault("method","auto");
                if (!Set.of("auto","exact","hybrid","sampling").contains(method)) throw new IOException("Unknown --method " + method);
                int defaultDegree = p >= 4 && p <= 16 ? 2 : Math.min(p/2,1);
                int degree = FollowupSupport.integer(options,"hybrid-degree",method.equals("sampling") ? 0 : defaultDegree,0,p/2);
                if (method.equals("sampling") && degree != 0) throw new IOException("Pure sampling requires degree zero");
                boolean exact = p == 1 || method.equals("exact") || method.equals("auto") && p <= 8 || degree == p/2;
                if (!FollowupSupport.bool(options,"paired",true)) throw new IOException("Release 0.9.1 uses paired sampling; use --paired true");
                int m = FollowupSupport.integer(options,"m",Math.multiplyExact(p,degree == 0 ? 8 : 2),2,Integer.MAX_VALUE);
                if (m % 2 != 0) throw new IOException("--m must be even for paired sampling");
                int iterations = FollowupSupport.integer(options,"max-iter",100,1,Integer.MAX_VALUE);
                double tol = FollowupSupport.number(options,"tol",.005);
                if (tol < 0) throw new IOException("--tol must be nonnegative");
                int seed = FollowupSupport.integer(options,"seed",1,Integer.MIN_VALUE+1,Integer.MAX_VALUE);
                if (options.containsKey("draws") && (options.containsKey("seed") || exact))
                    throw new IOException("--draws requires a sampled fit and cannot be combined with --seed");
                var supplied = options.containsKey("draws")
                        ? readDraws(path(options,"draws"),new HashSet<>(input.samples()),p,m,degree,iterations) : null;
                var sampler = new KernelShapSampler(seed);
                var fit = new KernelShapRegression(p,new KernelShapRegression.Settings(exact,degree,m,tol,iterations));
                int failed = 0;
                try (var values = VariantScoreAnalysis.output(dir,"shap.tsv","sample","output","feature","shap","se");
                     var pred = VariantScoreAnalysis.output(dir,"predictions.tsv","sample","output","prediction","baseline");
                     var diagnostics = VariantScoreAnalysis.output(dir,"diagnostics.tsv","sample","iterations","converged")) {
                    for (String id : input.samples()) {
                        var result = fit.fit(input.game(id),i -> {
                            if (supplied == null) return sampler.draw(p,m,degree);
                            var rows = supplied.get(id).get(i);
                            if (rows == null) throw new IllegalArgumentException("Missing supplied paired draws for " + id + " iteration " + i);
                            return rows.toArray(boolean[][]::new);
                        });
                        diagnostics.printRecord(id,result.iterations(),result.converged());
                        if (!result.converged()) failed++;
                        for (int k = 0; k < input.outputs().size(); k++) {
                            String output = input.outputs().get(k);
                            pred.printRecord(id,output,result.prediction()[k],result.baseline()[k]);
                            for (int j = 0; j < p; j++) {
                                double se = result.se() == null ? Double.NaN : result.se()[j][k];
                                values.printRecord(id,output,input.features().get(j),result.phi()[j][k],Double.isFinite(se) ? se : "NA");
                            }
                        }
                    }
                }
                if (failed > 0) warnings.add(failed + " explained rows did not reach the requested precision. Retained their final estimates; increase --max-iter or --m and inspect diagnostics.tsv.");
                for (String name : List.of("model","data","background","weights","features","coalitions","draws"))
                    if (options.containsKey(name)) manifest.put(name+"_sha256",FollowupSupport.hash(path(options,name)));
                manifest.put("exact",exact);
                manifest.put("kernelshap_release","0.9.1");
                manifest.put("features",p);
                manifest.put("outputs",input.outputs().size());
                manifest.put("samples",input.samples().size());
                manifest.put("hybrid_degree",degree);
                manifest.put("batch_size",m);
                manifest.put("tolerance",tol);
                manifest.put("max_iterations",iterations);
                if (!exact && supplied == null) manifest.put("seed",seed);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See kernelshap explain --help.");
            return 2;
        }
    }

    private static Path path(Map<String,String> options,String key) {
        return Path.of(FollowupSupport.required(options,key));
    }

    private static Map<String,Map<Integer,List<boolean[]>>> readDraws(Path file,Set<String> ids,int p,int m,int degree,int maxIterations) throws IOException {
        Map<String,Map<Integer,List<boolean[]>>> result = new HashMap<>();
        try (var reader = FollowupSupport.textReader(file)) {
            if (!"sample\titeration\tmask".equals(reader.readLine())) throw new IOException("--draws header must be sample, iteration, mask");
            for (String line; (line = reader.readLine()) != null;) {
                String[] f = line.split("\t",-1);
                if (f.length != 3 || !ids.contains(f[0]) || f[2].length() != p || !f[2].matches("[01]+"))
                    throw new IOException("Invalid sample or mask in --draws");
                int iter = Integer.parseInt(f[1]);
                if (iter < 1 || iter > maxIterations) throw new IOException("Supplied iteration outside 1..--max-iter");
                boolean[] mask = new boolean[p];
                int size = 0;
                for (int j = 0; j < p; j++) if (f[2].charAt(j) == '1') { mask[j] = true; size++; }
                if (size <= degree || size >= p-degree) throw new IOException("Supplied mask outside sampled coalition sizes");
                result.computeIfAbsent(f[0],k -> new HashMap<>()).computeIfAbsent(iter,k -> new ArrayList<>()).add(mask);
            }
        }
        if (!result.keySet().equals(ids)) throw new IOException("--draws must cover every explained sample");
        for (var sample : result.values()) for (var batch : sample.values()) {
            if (batch.size() != m) throw new IOException("Each draw batch must contain --m masks");
            for (int i = 0; i < m/2; i++) for (int j = 0; j < p; j++)
                if (batch.get(i)[j] == batch.get(i+m/2)[j]) throw new IOException("Second half of draw batch must complement the first half");
        }
        return result;
    }
}

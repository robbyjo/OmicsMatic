/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.stats.SklearnPls;

final class SklearnPlsCli {
    private SklearnPlsCli() {}

    static final String HELP = """
            sklearn pls --matrix X.tsv[.gz] --response Y.tsv[.gz] --out NEW_DIR
              [--predict XNEW.tsv[.gz]] [--components 2] [--scale true|false]
              [--reference-version 1.3.0|1.3.2|1.7.1] [--max-iterations 500] [--tolerance 1e-6]
              [--python INTERPRETER]
            Fit dense partial least squares regression (PLS1 or PLS2) with numeric responses.
            Each TSV starts with sample followed by named columns. Responses are joined by sample ID.
            Prediction features are aligned by name. Supply numeric group codes explicitly for PLS-DA.
            Writes training scores, weights, loadings, rotations, coefficients, means, scales, VIP,
            and predictions and X scores for --predict (training rows when omitted).
            Default engine: native Java using the 1.7.1 convention. --python runs the selected
            scikit-learn release. For missing files or runtime see WARNINGS.md (SKIP3).
            """;
    private static final List<String> OUTPUTS = List.of("x-scores.tsv", "y-scores.tsv", "x-weights.tsv",
            "y-weights.tsv", "x-loadings.tsv", "y-loadings.tsv", "x-rotations.tsv", "y-rotations.tsv",
            "coefficients.tsv", "x-scaling.tsv", "y-scaling.tsv", "vip.tsv", "iterations.tsv",
            "predictions.tsv", "prediction-scores.tsv");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.stream(args).anyMatch(s -> s.equals("--help") || s.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("matrix","response","predict","out","components","scale","max-iterations",
                            "tolerance","reference-version","python"));
            return VariantScoreAnalysis.execute("sklearn","pls",options,out,err,
                    (dir, manifest, warnings) -> fit(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sklearn pls --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> options, Path dir, Map<String,Object> manifest,
                            List<String> warnings) throws IOException, InterruptedException {
        String version = options.getOrDefault("reference-version", "1.7.1");
        if (!Set.of("1.3.0","1.3.2","1.7.1").contains(version))
            throw new IllegalArgumentException("Choose reference version 1.3.0, 1.3.2 or 1.7.1");
        int components = Integer.parseInt(options.getOrDefault("components","2"));
        int maxIter = Integer.parseInt(options.getOrDefault("max-iterations","500"));
        double tolerance = Double.parseDouble(options.getOrDefault("tolerance","1e-6"));
        if (maxIter < 1 || !Double.isFinite(tolerance) || tolerance < 0)
            throw new IllegalArgumentException("Choose a positive integer iteration limit and a finite nonnegative tolerance");
        boolean scale = switch (options.getOrDefault("scale","true")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IllegalArgumentException("Choose --scale true or false");
        };
        var x = input(options,"matrix",manifest);
        var y = input(options,"response",manifest);
        if (x.samples().size() < 2) throw new IllegalArgumentException("Supply at least two training samples");
        int cap = version.equals("1.7.1") ? Math.min(x.samples().size(),x.features().size()) : x.features().size();
        if (components < 1 || components > cap)
            throw new IllegalArgumentException("Use between 1 and " + cap + " components for these data and release");
        int[] order = align(y.samples(),x.samples(),"response sample");
        double[][] aligned = new double[order.length][];
        for (int i=0;i<order.length;i++) aligned[i] = y.values()[order[i]];
        y = new SklearnCli.Matrix(x.samples(), y.features(), aligned);
        var next = x;
        if (options.containsKey("predict")) {
            var raw = input(options,"predict",manifest);
            if (raw.samples().isEmpty()) throw new IllegalArgumentException("Supply at least one prediction sample");
            int[] cols = align(raw.features(),x.features(),"prediction feature");
            double[][] reordered = new double[raw.samples().size()][cols.length];
            for (int i=0;i<reordered.length;i++)
                for (int j=0;j<cols.length;j++) reordered[i][j] = raw.values()[i][cols[j]];
            next = new SklearnCli.Matrix(raw.samples(),x.features(),reordered);
        }
        manifest.put("engine",options.containsKey("python") ? "scikit-learn" : "native-java");
        manifest.put("reference_version",version);
        manifest.put("components",components);
        manifest.put("max_iterations",maxIter);
        manifest.put("tolerance",tolerance);
        manifest.put("scale",scale);
        manifest.put("training_samples",x.samples().size());
        manifest.put("features",x.features().size());
        manifest.put("responses",y.features().size());
        manifest.put("prediction_samples",next.samples().size());
        manifest.put("prediction_source",next==x ? "training" : "supplied");
        manifest.put("coefficient_predictor_units",version.equals("1.7.1") || !scale ? "centered input" : "centered, scaled input");
        if (options.containsKey("python")) {
            original(options.get("python"),version,components,scale,maxIter,tolerance,x,y,next,dir,manifest,warnings);
            return;
        }
        var model = SklearnPls.fit(x.values(),y.values(),components,scale,maxIter,tolerance,version);
        warnings.addAll(model.warnings());
        String[] axes = new String[components];
        for (int k=0;k<components;k++) axes[k]="PLS"+(k+1);
        SklearnCli.writeCoordinates(dir,"x-scores.tsv","sample",x.samples(),axes,model.xScores());
        SklearnCli.writeCoordinates(dir,"y-scores.tsv","sample",y.samples(),axes,model.yScores());
        SklearnCli.writeCoordinates(dir,"x-weights.tsv","feature",x.features(),axes,model.xWeights());
        SklearnCli.writeCoordinates(dir,"y-weights.tsv","response",y.features(),axes,model.yWeights());
        SklearnCli.writeCoordinates(dir,"x-loadings.tsv","feature",x.features(),axes,model.xLoadings());
        SklearnCli.writeCoordinates(dir,"y-loadings.tsv","response",y.features(),axes,model.yLoadings());
        SklearnCli.writeCoordinates(dir,"x-rotations.tsv","feature",x.features(),axes,model.xRotations());
        SklearnCli.writeCoordinates(dir,"y-rotations.tsv","response",y.features(),axes,model.yRotations());
        SklearnCli.writeCoordinates(dir,"coefficients.tsv","response",y.features(),x.features().toArray(String[]::new),model.coefficients());
        scaling(dir,"x-scaling.tsv","feature",x.features(),model.xMean(),model.xStd());
        scaling(dir,"y-scaling.tsv","response",y.features(),model.yMean(),model.yStd());
        try (var out = VariantScoreAnalysis.output(dir,"vip.tsv","feature","VIP")) {
            double[] vip=model.vip();
            for (int i=0;i<vip.length;i++) out.printRecord(x.features().get(i),vip[i]);
        }
        try (var out = VariantScoreAnalysis.output(dir,"iterations.tsv","component","iterations")) {
            int[] it=model.iterations();
            for (int i=0;i<it.length;i++) out.printRecord(axes[i],it[i]);
        }
        SklearnCli.writeCoordinates(dir,"predictions.tsv","sample",next.samples(),y.features().toArray(String[]::new),model.predict(next.values()));
        SklearnCli.writeCoordinates(dir,"prediction-scores.tsv","sample",next.samples(),axes,model.transformX(next.values()));
    }

    private static SklearnCli.Matrix input(Map<String,String> options,String key,Map<String,Object> manifest) throws IOException {
        Path file = Path.of(FollowupSupport.required(options,key));
        var matrix = SklearnCli.read(file);
        manifest.put(key+"_sha256",FollowupSupport.hash(file));
        return matrix;
    }

    private static int[] align(List<String> actual, List<String> expected, String axis) {
        Map<String,Integer> positions = new HashMap<>();
        for (int i=0;i<actual.size();i++) positions.put(actual.get(i),i);
        int[] permutation = new int[expected.size()];
        for (int i=0;i<expected.size();i++) {
            Integer index = positions.get(expected.get(i));
            if (index==null) throw new IllegalArgumentException("Missing "+axis+" ID "+expected.get(i)+". Match IDs exactly");
            permutation[i] = index;
        }
        if (actual.size()!=expected.size()) throw new IllegalArgumentException("Unexpected additional "+axis+" IDs. Use exactly the training IDs");
        return permutation;
    }

    private static void scaling(Path dir,String file,String axis,List<String> ids,double[] mean,double[] std) throws IOException {
        try (var out = VariantScoreAnalysis.output(dir,file,axis,"mean","scale")) {
            for (int i=0;i<ids.size();i++) out.printRecord(ids.get(i),mean[i],std[i]);
        }
    }

    private static Path canonical(Path dir,String file,SklearnCli.Matrix m) throws IOException {
        SklearnCli.writeCoordinates(dir,file,"sample",m.samples(),m.features().toArray(String[]::new),m.values());
        return dir.resolve(file).toAbsolutePath();
    }

    private static void original(String python,String version,int components,boolean scale,int maxIter,
                                 double tolerance,SklearnCli.Matrix x,SklearnCli.Matrix y,SklearnCli.Matrix next,
                                 Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException, InterruptedException {
        Path inputs = Files.createDirectory(dir.resolve("aligned-inputs"));
        try {
            Path training = canonical(inputs,"x.tsv",x);
            Path response = canonical(inputs,"y.tsv",y);
            Path predict = next==x ? training : canonical(inputs,"predict.tsv",next);
            var products = new ArrayList<>(OUTPUTS);
            products.add("runtime.json");
            PythonFitWorker.run(python,"sklearn","scikit-learn",version,"pls.py",
                    List.of(training.toString(),response.toString(),predict.toString(),version,
                            Integer.toString(components),Boolean.toString(scale),Integer.toString(maxIter),Double.toString(tolerance)),
                    dir,products,false,manifest,warnings);
        } finally {
            FollowupSupport.removeTree(inputs);
        }
    }
}

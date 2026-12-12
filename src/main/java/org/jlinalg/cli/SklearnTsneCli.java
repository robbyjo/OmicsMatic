/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.embedding.SklearnTsne;
import org.jlinalg.stats.SklearnPca;

final class SklearnTsneCli {
    private SklearnTsneCli() {}

    static final String HELP = """
            sklearn tsne --matrix SAMPLES_BY_FEATURES.tsv[.gz] --out NEW_DIR
              [--reference-version 1.1.3|1.3.2|1.7.1] [--perplexity 30] [--iterations 1000]
              [--seed 0] [--standardize none|zscore] [--init default|pca|random]
              [--learning-rate default|auto|NUMBER] [--early-exaggeration 12] [--angle 0.5]
              [--method barnes_hut|exact] [--python INTERPRETER] [--verbose 0|1]
            The header starts with sample, followed by unique feature IDs. Supply finite values.
            Writes a two-dimensional Euclidean embedding and terminal fit statistics. zscore uses population SD.
            Barnes-Hut runs in Java. --python selects the specified scikit-learn release for either method.
            Exact mode uses python3 unless you supply an interpreter. Its memory requirement is quadratic in sample count.
            The default reference is 1.7.1 (PCA initialization and automatic learning rate).
            Reference 1.1.3 defaults to random initialization and learning rate 200. The default seed here is 0.
            A missing interpreter or release produces SKIP3. See WARNINGS.md for the action to take.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.stream(args).anyMatch(s -> s.equals("--help") || s.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("matrix", "out", "reference-version", "perplexity", "iterations", "seed",
                            "standardize", "init", "learning-rate", "angle", "early-exaggeration",
                            "method", "python", "verbose"));
            return VariantScoreAnalysis.execute("sklearn", "tsne", options, out, err,
                    (dir, manifest, warnings) -> fit(options, dir, manifest, warnings, out));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sklearn tsne --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> options, Path dir, Map<String,Object> manifest,
                            List<String> warnings, PrintStream out) throws IOException, InterruptedException {
        Path input = Path.of(FollowupSupport.required(options, "matrix")).toAbsolutePath();
        String version = choice(options, "reference-version", "1.7.1", "1.1.3", "1.3.2", "1.7.1");
        String method = choice(options, "method", "barnes_hut", "barnes_hut", "exact");
        String standardize = choice(options, "standardize", "none", "none", "zscore");
        String init = choice(options, "init", "default", "default", "pca", "random");
        boolean legacy = version.equals("1.1.3");
        String effectiveInit = init.equals("default") ? (legacy ? "random" : "pca") : init;
        String rateOption = options.getOrDefault("learning-rate", "default");
        double perplexity = number(options.getOrDefault("perplexity", "30"), "perplexity");
        int iterations = Integer.parseInt(options.getOrDefault("iterations", "1000"));
        long seed = Long.parseLong(options.getOrDefault("seed", "0"));
        double exaggeration = number(options.getOrDefault("early-exaggeration", "12"), "early-exaggeration");
        double angle = number(options.getOrDefault("angle", "0.5"), "angle");
        boolean verbose = choice(options, "verbose", "0", "0", "1").equals("1");
        if (iterations < 250) throw new IllegalArgumentException("Use at least 250 iterations");
        if (seed < 0 || seed > 0xffffffffL) throw new IllegalArgumentException("Set seed between 0 and 4294967295 inclusive");
        if (angle < 0 || angle > 1) throw new IllegalArgumentException("Set angle between 0 and 1 inclusive");
        if (exaggeration < 1) throw new IllegalArgumentException("Use early exaggeration of at least 1");
        var matrix = SklearnCli.read(input);
        int n = matrix.samples().size();
        int p = matrix.features().size();
        if (n < 2 || perplexity <= 0 || perplexity >= n)
            throw new IllegalArgumentException("Supply at least two rows and a perplexity strictly between zero and the sample count (" + n + ")");
        if (effectiveInit.equals("pca") && p < 2)
            throw new IllegalArgumentException("PCA initialization needs at least two features. Supply more features or use --init random");
        double rate = switch (rateOption) {
            case "default" -> legacy ? 200 : Math.max(n / (4 * exaggeration), 50);
            case "auto" -> Math.max(n / (4 * exaggeration), 50);
            default -> number(rateOption, "learning-rate");
        };
        if (rate <= 0) throw new IllegalArgumentException("Supply a positive learning rate or auto");
        manifest.put("matrix_sha256", FollowupSupport.hash(input));
        manifest.put("reference_version", version);
        manifest.put("method", method);
        manifest.put("samples", n);
        manifest.put("features", p);
        manifest.put("perplexity", perplexity);
        manifest.put("iterations", iterations);
        manifest.put("seed", seed);
        manifest.put("standardization", standardize);
        manifest.put("effective_init", effectiveInit);
        manifest.put("effective_learning_rate", rate);
        manifest.put("early_exaggeration", exaggeration);
        manifest.put("angle", angle);
        boolean original = options.containsKey("python") || method.equals("exact");
        manifest.put("engine", original ? "scikit-learn" : "native-java");
        if (original) {
            var arguments = new ArrayList<>(List.of(input.toString(), version, "--method", method,
                    "--perplexity", Double.toString(perplexity), "--iterations", Integer.toString(iterations),
                    "--seed", Long.toString(seed), "--init", init, "--learning-rate", rateOption,
                    "--early-exaggeration", Double.toString(exaggeration), "--angle", Double.toString(angle),
                    "--standardize", standardize, "--verbose", verbose ? "1" : "0"));
            PythonFitWorker.run(options.getOrDefault("python", "python3"), "sklearn", "scikit-learn",
                    version, "tsne.py", arguments, dir, List.of("embedding.tsv", "fit.tsv", "runtime.json"),
                    verbose, manifest, warnings);
            if (verbose) out.print(Files.readString(dir.resolve("progress.log")));
            return;
        }

        double[][] x = matrix.values();
        int constants = prepare(x, standardize.equals("zscore"));
        if (constants == p && effectiveInit.equals("pca"))
            throw new IllegalArgumentException("PCA initialization requires a varying feature. Check the matrix or use --init random");
        if (constants > 0) warnings.add(constants + " constant feature(s). Check whether these features should enter the fit.");
        var orientation = version.equals("1.7.1") ? SklearnPca.Orientation.FEATURE : SklearnPca.Orientation.SAMPLE;
        double[][] initial = effectiveInit.equals("pca") ? SklearnTsne.pcaInitialization(x, orientation, !legacy)
                : SklearnTsne.randomInitialization(n, seed);
        var fit = SklearnTsne.fit(x, initial, perplexity, iterations, rate, exaggeration, angle);
        SklearnCli.writeCoordinates(dir, "embedding.tsv", "sample", matrix.samples(), new String[]{"TSNE1","TSNE2"}, fit.coordinates());
        try (var table = VariantScoreAnalysis.output(dir, "fit.tsv", "n_samples", "n_features", "kl_divergence", "n_iter", "learning_rate")) {
            table.printRecord(n, p, fit.klDivergence(), fit.iterationIndex(), rate);
        }
        manifest.put("stop_reason", fit.stopReason());
        manifest.put("neighbors", fit.neighbors());
        if (iterations == 250 || fit.klDivergence() == Double.MAX_VALUE || !Double.isFinite(fit.klDivergence()))
            warnings.add("The fit has no evaluated post-exaggeration loss. Increase --iterations beyond 250 and rerun before interpreting convergence.");
        if (verbose) {
            String message = "Barnes-Hut fit finished at iteration index " + fit.iterationIndex()
                    + " with KL divergence " + fit.klDivergence() + " (" + fit.stopReason() + ").";
            Files.writeString(dir.resolve("progress.log"), message + "\n");
            out.println(message);
        }
    }

    private static String choice(Map<String,String> options, String name, String fallback, String... allowed) {
        String value = options.getOrDefault(name, fallback);
        if (!Arrays.asList(allowed).contains(value))
            throw new IllegalArgumentException("Choose --" + name + " from " + String.join(", ", allowed));
        return value;
    }

    private static double number(String text, String name) {
        try {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) {
            // All malformed and nonfinite settings use the same actionable error.
        }
        throw new IllegalArgumentException("Supply a finite number for --" + name);
    }

    /** Center and scale each column using the population variance and the StandardScaler constant bound. */
    static int prepare(double[][] values, boolean standardize) {
        int n = values.length;
        int constants = 0;
        for (int j = 0; j < values[0].length; j++) {
            double first = values[0][j];
            boolean constant = true;
            for (double[] row : values) if (row[j] != first) { constant = false; break; }
            if (constant) {
                constants++;
                if (standardize) for (double[] row : values) row[j] = 0;
            } else if (standardize) {
                double sum = 0;
                for (double[] row : values) sum += row[j];
                double mean = sum / n;
                double squared = 0;
                double correction = 0;
                for (double[] row : values) {
                    double centered = row[j] - mean;
                    squared += centered * centered;
                    correction += centered;
                }
                double variance = Math.max(0, (squared - correction * (correction / n)) / n);
                if (!Double.isFinite(variance)) throw new IllegalArgumentException("Feature scaling overflowed. Rescale feature " + (j + 1));
                double epsN = n * Math.ulp(1.0);
                double meanError = mean * epsN;
                double scale = variance <= epsN * variance + meanError * meanError ? 1 : Math.sqrt(variance);
                for (double[] row : values) row[j] = (row[j] - mean) / scale;
            }
        }
        return constants;
    }
}

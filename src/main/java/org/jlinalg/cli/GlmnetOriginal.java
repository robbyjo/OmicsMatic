/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;

final class GlmnetOriginal {
    private GlmnetOriginal() {}

    static void fit(GlmnetInput data, Path outputDir, String rscript) throws IOException {
        run(data, outputDir, rscript, List.of("fit"), List.of("path.tsv", "coefficients.tsv", "predictions.tsv", "selection.tsv"));
    }

    static void stability(GlmnetInput data, Path outputDir, String rscript, int seed, int repetitions,
                          double[] alphas, int priorCvCalls) throws IOException {
        String candidates = Arrays.stream(alphas).mapToObj(Double::toString).collect(Collectors.joining(","));
        var controls = new ArrayList<>(List.of("stability", Integer.toString(seed), Integer.toString(repetitions), candidates));
        if (priorCvCalls > 0) controls.add(Integer.toString(priorCvCalls));
        run(data, outputDir, rscript, controls,
                List.of("tuning.tsv", "repeated-coefficients.tsv", "stability.tsv", "features.tsv", "alpha-search.tsv"));
    }

    private static void run(GlmnetInput data, Path outputDir, String rscript,
                            List<String> controls, List<String> requiredTables) throws IOException {
        Path output = outputDir.toAbsolutePath().normalize();
        Path temp = Files.createTempDirectory(output, ".glmnet-r-");
        Path input = temp.resolve("data.tsv");
        Path grid = temp.resolve("lambdas.txt");
        Path script = temp.resolve("fit.R");
        Path log = output.resolve("original.log");
        try {
            writeInput(input, data);
            try (BufferedWriter writer = Files.newBufferedWriter(grid, StandardCharsets.UTF_8)) {
                for (double lambda : data.lambdas()) {
                    writer.write(Double.toString(lambda));
                    writer.newLine();
                }
            }
            try (InputStream resource = GlmnetOriginal.class.getResourceAsStream("/org/jlinalg/glmnet/fit.R")) {
                if (resource == null) throw new IOException("Rebuild the CLI with the bundled glmnet/fit.R resource.");
                Files.copy(resource, script);
            }
            List<String> command = new ArrayList<>(List.of(FollowupSupport.executable(rscript), "--vanilla", script.toString(),
                    input.toString(), grid.toString(), output.toString(), data.family(),
                    Double.toString(data.alpha()), Boolean.toString(data.standardize()),
                    Boolean.toString(data.intercept())));
            command.addAll(controls);
            command.add(Integer.toString(data.sampleIds().length));
            command.add(Integer.toString(data.featureNames().length));
            ProcessBuilder builder = new ProcessBuilder(command);
            builder.directory(temp.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            Process process;
            try {
                process = builder.start();
            } catch (IOException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript (" + rscript
                        + "). Supply the installed executable with --rscript and make glmnet available in R_LIBS_USER.");
            }
            int code;
            try {
                code = process.waitFor();
            } catch (InterruptedException e) {
                process.destroyForcibly();
                process.onExit().join();
                Thread.currentThread().interrupt();
                throw new IOException("Original glmnet fit interrupted.", e);
            }
            if (code != 0) {
                String diagnostic = diagnostic(log);
                if (code == 3) throw new VariantScoreAnalysis.Unavailable(diagnostic);
                throw new IOException("R glmnet exited " + code + ". " + diagnostic);
            }
            List<String> expectedFiles = new ArrayList<>(requiredTables);
            expectedFiles.add("runtime.tsv");
            for (String name : expectedFiles) {
                Path file = output.resolve(name);
                if (!Files.isRegularFile(file) || Files.size(file) == 0) {
                    throw new IOException("Original glmnet did not produce " + name + ". Confirm the R executable and package implement the documented cv.glmnet outputs.");
                }
            }
        } finally {
            Files.deleteIfExists(script);
            Files.deleteIfExists(grid);
            Files.deleteIfExists(input);
            Files.deleteIfExists(temp);
        }
    }

    private static void writeInput(Path path, GlmnetInput data) throws IOException {
        try (BufferedWriter writer = Files.newBufferedWriter(path, StandardCharsets.UTF_8)) {
            writer.write("sample_id\tfold\tresponse");
            for (String name : data.featureNames()) {
                writer.write('\t');
                writer.write(name);
            }
            writer.newLine();
            for (int i = 0; i < data.sampleIds().length; i++) {
                writer.write(data.sampleIds()[i]);
                writer.write('\t');
                if (data.folds().length != 0) writer.write(Integer.toString(data.folds()[i]));
                writer.write('\t');
                writer.write(Double.toString(data.y()[i]));
                for (double value : data.x()[i]) {
                    writer.write('\t');
                    writer.write(Double.toString(value));
                }
                writer.newLine();
            }
        }
    }

    private static String diagnostic(Path path) throws IOException {
        String last = "Check the R installation, family, fold assignments and predictor values.";
        try (BufferedReader reader = Files.newBufferedReader(path, StandardCharsets.UTF_8)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.startsWith("SKIP3. ") || line.startsWith("FAIL2. ")) return line.substring(7);
                if (!line.isBlank()) last = line;
            }
        }
        return last;
    }
}

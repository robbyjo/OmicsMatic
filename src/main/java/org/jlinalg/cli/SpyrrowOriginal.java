/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Comparator;

import org.jlinalg.singlecell.SpyrrowTables;

/** Run the bundled Spyrrow communication function with a caller-selected CPython. */
final class SpyrrowOriginal {
    private static final String RESOURCES = "/org/jlinalg/omics/spyrrow-communication/";

    private SpyrrowOriginal() { }

    static int run(Path expression, Path coordinates, Path interactions, double distance,
                   Path output, String python, PrintStream err) {
        Path stage = null;
        Process child = null;
        try {
            Path destination = output.toAbsolutePath();
            if (Files.exists(destination, LinkOption.NOFOLLOW_LINKS)) {
                throw new IOException("Output exists. Select a new output path.");
            }
            if (!Double.isFinite(distance) || distance < 0) {
                throw new IllegalArgumentException("Supply a finite nonnegative distance in the units of the coordinates.");
            }
            var input = SpyrrowTables.read(expression, coordinates, interactions);
            stage = Files.createTempDirectory(destination.getParent(), ".spyrrow-original-");
            writeExchange(stage, input);
            copyResource("original-runner.py", stage.resolve("runner.py"));
            for (String module : new String[] {"basic.py", "cn.py"}) {
                copyResource("original-spyrrow/spyrrow/commu/" + module, stage.resolve(module));
            }
            String result = destination.getFileName().toString().endsWith(".gz") ? "result.tsv.gz" : "result.tsv";
            Path executable = Path.of(python);
            String command = executable.getParent() == null ? python : executable.toAbsolutePath().toString();
            var process = new ProcessBuilder(command, "-B", "-s", "runner.py",
                    Double.toString(distance), result);
            process.directory(stage.toFile()).redirectErrorStream(true);
            Path diagnostic = stage.resolve("diagnostic.log");
            process.redirectOutput(diagnostic.toFile());
            var env = process.environment();
            env.remove("PYTHONHOME");
            env.remove("PYTHONPATH");
            env.put("PYTHONHASHSEED", "0");
            env.put("PYTHONIOENCODING", "utf-8");
            env.put("MPLCONFIGDIR", stage.resolve("mplconfig").toString());
            env.put("MPLBACKEND", "Agg");
            try {
                child = process.start();
            } catch (IOException ex) {
                err.println("SKIPPED Spyrrow original execution. Supply --python with an executable CPython "
                        + "3.10.5 installation containing the scientific dependencies, or use the native engine. " + ex.getMessage());
                return 3;
            }
            int code = child.waitFor();
            try (var lines = Files.lines(diagnostic, StandardCharsets.UTF_8)) {
                lines.forEach(err::println);
            }
            if (code == 3) return 3;
            if (code != 0) {
                err.println("ERROR Spyrrow original execution exited with status " + code
                        + ". Check the diagnostic above before retrying with a new output path.");
                return 2;
            }
            Path scores = stage.resolve(result);
            if (!Files.isRegularFile(scores, LinkOption.NOFOLLOW_LINKS) || Files.size(scores) == 0) {
                throw new IOException("The original runner produced no score file.");
            }
            Files.move(scores, destination);
            return 0;
        } catch (InterruptedException ex) {
            if (child != null && child.isAlive()) {
                child.destroyForcibly();
                try {
                    child.waitFor();
                } catch (InterruptedException waitInterrupted) {
                    // Restore the interrupt below, including a second interruption during termination.
                }
            }
            Thread.currentThread().interrupt();
            err.println("ERROR Spyrrow original execution was interrupted. Retry with a new output path.");
            return 2;
        } catch (IOException | IllegalArgumentException ex) {
            err.println("ERROR Spyrrow original execution. " + ex.getMessage());
            return 2;
        } finally {
            if (stage != null) {
                try {
                    removeStage(stage);
                } catch (IOException ex) {
                    err.println("WARNING Could not remove the temporary Spyrrow directory " + stage
                            + ". Remove it after the process exits. " + ex.getMessage());
                }
            }
        }
    }

    private static void writeExchange(Path stage, SpyrrowTables.Input input) throws IOException {
        var counts = input.counts();
        Files.write(stage.resolve("genes.txt"), counts.genes(), StandardCharsets.UTF_8);
        double[] x = input.x();
        double[] y = input.y();
        try (BufferedWriter writer = Files.newBufferedWriter(stage.resolve("cells.tsv"), StandardCharsets.UTF_8)) {
            for (int i = 0; i < counts.cells().size(); i++) {
                writer.write(counts.cells().get(i) + "\t" + x[i] + "\t" + y[i] + "\n");
            }
        }
        try (FileChannel channel = FileChannel.open(stage.resolve("expression.f64"),
                StandardOpenOption.WRITE, StandardOpenOption.CREATE_NEW)) {
            ByteBuffer buffer = ByteBuffer.allocate(counts.genes().size() * Double.BYTES).order(ByteOrder.BIG_ENDIAN);
            for (double[] row : counts.expression()) {
                buffer.clear();
                for (double value : row) buffer.putDouble(value);
                buffer.flip();
                while (buffer.hasRemaining()) channel.write(buffer);
            }
        }
        var pairs = input.database();
        try (BufferedWriter writer = Files.newBufferedWriter(stage.resolve("pairs.tsv"), StandardCharsets.UTF_8)) {
            for (int i = 0; i < pairs.ligands().size(); i++) {
                writer.write(pairs.ligands().get(i) + "\t" + pairs.receptors().get(i) + "\n");
            }
        }
    }

    private static void copyResource(String name, Path out) throws IOException {
        try (var stream = SpyrrowOriginal.class.getResourceAsStream(RESOURCES + name)) {
            if (stream == null) throw new IOException("Missing packaged source " + name + ". Rebuild the CLI JAR.");
            Files.copy(stream, out);
        }
    }

    private static void removeStage(Path stage) throws IOException {
        try (var paths = Files.walk(stage)) {
            for (Path path : paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(path);
        }
    }
}

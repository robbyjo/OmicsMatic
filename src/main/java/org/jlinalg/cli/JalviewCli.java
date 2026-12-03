/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.jlinalg.sequence.JalviewConservation;
import org.jlinalg.sequence.MafftSequences;
import static org.jlinalg.cli.FollowupSupport.*;

final class JalviewCli {
    private JalviewCli() { }
    private static final String JAR_SHA = "6d13dfdbf3b9831b685cc7ca38a461667392ae0a35a89d24777b91cd18dd47b5";
    private static final String INSTALL = "Download the official Jalview 2.11.3.2 executable JAR, verify its SHA-256 in docs/jalview.md and supply --jar PATH.";
    private static final Set<String> SCORE = Set.of("fasta", "method", "out", "window", "max-gap-percent");
    private static final Set<String> RENDER = Set.of("fasta", "method", "out", "jar", "alphabet", "timeout");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    jalview --method conservation --fasta ALIGNED_PROTEIN.fa --out NEW_DIR [--max-gap-percent 25] [--window 5]
                    jalview --method render --fasta ALIGNMENT.fa --jar JALVIEW_2.11.3.2.jar --out NEW_DIR [--alphabet protein|dna] [--timeout 300]
                    Conservation uses native Java. Render writes a headless SVG using the original Jalview release.
                    Supply aligned, equal-length FASTA rows. See docs/jalview.md for column scores and setup.
                    """);
            return 0;
        }
        try {
            var allowed = new HashSet<>(SCORE);
            allowed.addAll(RENDER);
            var options = options(args, allowed);
            String method = required(options, "method");
            boolean render = method.equals("render");
            if (!render && !method.equals("conservation")) throw new IllegalArgumentException("Choose conservation or render.");
            for (String key : options.keySet()) if (!(render ? RENDER : SCORE).contains(key))
                throw new IllegalArgumentException("--" + key + " is inapplicable to " + method);
            int[] status = {0};
            externalTransaction(options, "jalview-" + method, (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    Path jar = null;
                    if (render) {
                        String runtime = options.get("jar");
                        if (runtime == null || !Files.isReadable(Path.of(runtime)) || !Files.isRegularFile(Path.of(runtime))
                                || !JAR_SHA.equals(hash(Path.of(runtime)))) {
                            status[0] = 3;
                            throw new IOException("The qualified Jalview JAR is missing, unreadable or has a different digest. " + INSTALL);
                        }
                        jar = Path.of(runtime).toRealPath();
                        manifest.put("runtime_sha256", JAR_SHA);
                    }
                    String alphabet = options.getOrDefault("alphabet", "protein");
                    if (!Set.of("protein", "dna").contains(alphabet)) throw new IOException("Choose --alphabet protein or dna.");
                    Path input = Path.of(required(options, "fasta")).toRealPath();
                    String digest = hash(input);
                    var data = MafftSequences.readFasta(input, alphabet.equals("protein") ? MafftSequences.Alphabet.PROTEIN : MafftSequences.Alphabet.NUCLEOTIDE,
                            MafftSequences.Symbols.ANY_PRINTABLE, MafftSequences.Headers.WHOLE_HEADER,
                            MafftSequences.Layout.ALIGNMENT, MafftSequences.Gaps.ALLOW, MafftSequences.Limits.defaults());
                    String valid = alphabet.equals("protein") ? "ABCDEFGHIJKLMNOPQRSTUVWXYZ*.-" : "ACGTURYSWKMBDHVNX.-";
                    for (var row : data.rows())
                        for (int i = 0; i < row.sequence().length(); i++)
                            if (valid.indexOf(Character.toUpperCase(row.sequence().charAt(i))) < 0)
                                throw new IOException("Invalid " + alphabet + " residue at alignment column " + (i + 1));
                    if (render) {
                        render(jar, work, dir.resolve("jalview.log"), data, alphabet, integer(options, "timeout", 300, 1, 86400));
                        if (!JAR_SHA.equals(hash(jar))) throw new IOException("Jalview JAR changed during rendering.");
                    } else {
                        int window = integer(options, "window", 5, 1, Integer.MAX_VALUE);
                        int cutoff = integer(options, "max-gap-percent", 25, 0, 100);
                        JalviewConservation.write(data, cutoff, window, work.resolve("conservation.tsv"));
                        manifest.put("centered_window", window);
                        manifest.put("max_gap_percent", cutoff);
                    }
                    if (!digest.equals(hash(input))) throw new IOException("The input changed during analysis.");
                    manifest.put("alignment_sha256", digest);
                    manifest.put("sequences", data.rows().size());
                    manifest.put("alignment_columns", data.columns());
                    Files.move(work, dir.resolve("results"));
                    manifest.put("analysis_status", "completed");
                } catch (Exception failure) {
                    if (status[0] == 0) status[0] = 2;
                    String state = status[0] == 3 ? "skipped-dependency-unavailable" : "failed";
                    manifest.put("analysis_status", state);
                    String message = "JALVIEW " + state.toUpperCase(Locale.ROOT) + ". " + failure.getMessage();
                    Files.writeString(dir.resolve("WARNINGS.md"), "# " + message + "\n\nCheck the inputs and any runtime log, then retry with a new output directory.\n");
                    err.println(message);
                } finally {
                    if (Files.exists(work)) try (var files = Files.walk(work)) {
                        for (Path p : files.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            return status[0];
        } catch (Exception failure) {
            err.println("JALVIEW FAILED. " + failure.getMessage());
            return 2;
        }
    }

    private static void render(Path jar, Path work, Path log, MafftSequences.Data data, String alphabet, int seconds) throws Exception {
        Path sandbox = Files.createDirectory(work.resolve("runtime"));
        try {
            Path fasta = sandbox.resolve("alignment.fa");
            try (var writer = Files.newBufferedWriter(fasta)) {
                for (var row : data.rows()) {
                    writer.write(">" + row.originalHeader() + "\n" + row.sequence() + "\n");
                }
            }
            Path props = Files.createFile(sandbox.resolve(".jalview_properties"));
            Path java = ProcessHandle.current().info().command().map(Path::of)
                    .filter(p -> p.getFileName().toString().matches("(?i)java(w)?(\\.exe)?"))
                    .orElseGet(() -> Path.of(System.getProperty("java.home"), "bin", System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java"));
            var command = List.of(java.toString(), "-Djava.awt.headless=true", "-Duser.home=" + sandbox,
                    "-jar", jar.toString(), "--headless", "--props=" + props, "--nonews", "--nowebservicediscovery",
                    "--open=alignment.fa", "--colour=" + (alphabet.equals("protein") ? "clustal" : "nucleotide"),
                    "--showannotations", "--image=view.svg");
            var process = new ProcessBuilder(command).directory(sandbox.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
            try {
                if (!process.waitFor(seconds, TimeUnit.SECONDS)) throw new IOException("Jalview exceeded --timeout. Inspect jalview.log.");
                if (process.exitValue() != 0) throw new IOException("Jalview exited " + process.exitValue() + ". Inspect jalview.log.");
            } finally {
                if (process.isAlive()) {
                    OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                    process.destroyForcibly();
                    process.waitFor();
                }
            }
            Path svg = sandbox.resolve("view.svg");
            if (!Files.isRegularFile(svg) || Files.size(svg) == 0) throw new IOException("Jalview produced no alignment image. Inspect jalview.log.");
            Files.move(svg, work.resolve("alignment.svg"));
        } finally {
            try (var files = Files.walk(sandbox)) {
                for (Path p : files.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
            }
        }
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.FutureTask;
import java.util.concurrent.TimeUnit;
import java.util.zip.ZipInputStream;

final class PmdtoolsOriginal {
    static final Set<String> OPTIONS = PmdtoolsArguments.OPTIONS;
    private static final Map<String, String> OUTPUTS = Map.of("terminal", "filtered.sam", "filter", "filtered.sam",
            "score", "scores.txt", "deamination", "deamination.tsv", "first", "first.txt");
    private static final String RESOURCES = "/org/jlinalg/cli/pmdtools/";
    private static final String TAG_SHA = "415dcb39850e4e0ba225b5ce4bcc86b24506a9b3660fd7d0d098305532b0d943";
    private static final String LINK_SHA = "d8b11255be41b63a9cbb14945a4179703b9eb0f6e3b8dc14d2b9a2a9222a1436";
    private PmdtoolsOriginal() {}

    static void run(Map<String, String> options, Path dir, Map<String, Object> manifest, List<String> warnings) throws Exception {
        String op = FollowupSupport.required(options, "operation");
        var flags = PmdtoolsArguments.flags(options, op);
        String edition = options.getOrDefault("edition", "tag");
        if (!Set.of("tag", "paper-link").contains(edition))
            throw new IllegalArgumentException("Select --edition tag or paper-link");
        if (!options.containsKey("input")) throw new VariantScoreAnalysis.Unavailable("Supply --input with an MD-tagged SAM or BAM");
        Path input = GgdistData.file(options, "input", manifest);
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        Path scratch = Files.createDirectory(dir.resolve("runtime"));
        Path log = dir.getParent().resolve("original.log");
        try {
            Path script = extract(edition, scratch);
            Path launcher = scratch.resolve("run_pmdtools.py");
            try (var resource = PmdtoolsOriginal.class.getResourceAsStream(RESOURCES + "run_pmdtools.py")) {
                if (resource == null) throw new IOException("Reinstall the package with its PMDtools launcher");
                Files.copy(resource, launcher);
            }
            boolean windows = System.getProperty("os.name").toLowerCase(Locale.ROOT).startsWith("windows");
            String defaultPython = edition.equals("tag") ? (windows ? "python" : "python3") : (windows ? "python2" : "python2.7");
            var cmd = new ArrayList<>(List.of(FollowupSupport.executable(options.getOrDefault("python", defaultPython)),
                    "-B", launcher.toString(), edition, script.toString()));
            cmd.addAll(flags);
            Path output = dir.resolve(OUTPUTS.get(op));
            Process child;
            try {
                child = new ProcessBuilder(cmd).directory(scratch.toFile()).redirectOutput(output.toFile())
                        .redirectError(log.toFile()).start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Select the installed " + (edition.equals("tag") ? "Python 3" : "Python 2.7 or PyPy2")
                        + " executable with --python, or use the native terminal or score command");
            }
            var feed = new FutureTask<>(() -> streamInput(input, child, flags.contains("--writesamfield")));
            var thread = new Thread(feed, "omicsmatic-pmdtools-input");
            thread.setDaemon(true);
            thread.start();
            try {
                if (!child.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("Original PMDtools exceeded --timeout-seconds. Check the input size and timeout");
                if (child.exitValue() == 3 || child.exitValue() == 9009)
                    throw new VariantScoreAnalysis.Unavailable("Select " + (edition.equals("tag") ? "Python 3" : "Python 2.7 or PyPy2")
                            + " with --python for " + edition + ". See original.log");
                if (child.exitValue() != 0) {
                    if (op.equals("first") && edition.equals("tag") && PmdtoolsOutput.contains(log, "name 'n' is not defined"))
                        throw new IOException("The tagged 0.60 --first code references undefined n. Use --edition paper-link with Python 2.7 for this statistic. See original.log");
                    throw new IOException("Original PMDtools failed. Inspect original.log for its error and check MD tags, read lengths, CIGARs and positions");
                }
                InputCount counts;
                try { counts = feed.get(); }
                catch (ExecutionException ex) {
                    if (ex.getCause() instanceof Exception cause) throw cause;
                    throw ex;
                }
                manifest.put("input_alignments", counts.records);
                if (counts.records == 0) throw new IOException("SAM input contains no alignment records");
                if (counts.md == 0) throw new VariantScoreAnalysis.Unavailable("No alignment has an MD:Z tag. Restore MD-tagged alignments or use samtools calmd with the matching reference");
                if (!FollowupSupport.hash(input).equals(manifest.get("input_sha256")))
                    throw new IOException("Alignment input changed during the run");
                manifest.put("python_version", Files.readString(scratch.resolve("python-version.txt")).strip());
                manifest.put("source_edition", edition);
                manifest.put("source_sha256", FollowupSupport.hash(script));
                PmdtoolsOutput.verify(op, output, log, options, manifest, warnings);
            } finally {
                if (child.isAlive()) {
                    OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly().waitFor();
                }
                thread.join();
            }
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    private static final class InputCount {
        long records;
        long md;
    }

    private static InputCount streamInput(Path input, Process child, boolean recompute) throws Exception {
        var count = new InputCount();
        try (var writer = new BufferedWriter(new OutputStreamWriter(child.getOutputStream(), StandardCharsets.UTF_8))) {
            PmdtoolsInput.read(input, line -> {
                if (!line.startsWith("@")) {
                    count.records++;
                    if (line.contains("\tMD:Z:")) count.md++;
                    if (!recompute && line.contains("\tDS:Z:"))
                        throw new IOException("Input contains cached DS:Z scores. Use --existing-score recompute for a fresh calculation from MD tags");
                }
                writer.write(line);
                writer.write('\n');
            });
        }
        return count;
    }

    static Path extract(String edition, Path scratch) throws IOException {
        String archive = edition.equals("tag") ? "PMDtools-0.60.zip" : "PMDtools-paper-link.zip";
        String hash = edition.equals("tag") ? TAG_SHA : LINK_SHA;
        Path target = scratch.resolve("pmdtools.0.60.py");
        try (var resource = PmdtoolsOriginal.class.getResourceAsStream(RESOURCES + archive)) {
            if (resource == null) throw new IOException("Reinstall OmicsMatic with its PMDtools source archive");
            try (var zip = new ZipInputStream(resource)) {
                for (var entry = zip.getNextEntry(); entry != null; entry = zip.getNextEntry()) {
                    if (entry.getName().equals("pmdtools.0.60.py")) Files.copy(zip, target);
                }
            }
        }
        if (!Files.isRegularFile(target) || !FollowupSupport.hash(target).equals(hash))
            throw new IOException("Bundled PMDtools source checksum failed. Reinstall the package");
        return target;
    }
}

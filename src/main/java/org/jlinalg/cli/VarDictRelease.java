/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

final class VarDictRelease {
    static final String VERSION = "1.8.3";
    static final String SETUP = "Install the official VarDictJava 1.8.3 binary distribution (bin/ and lib/), Java, Rscript and Perl; select its root with --runtime.";
    private static final String FINGERPRINTS = "/org/jlinalg/omics/vardict/RELEASE.sha256";

    private VarDictRelease() {}

    static Path program(String value) throws IOException {
        if (value.isBlank()) throw new VarDictFiles.Missing("Select a readable executable. " + SETUP);
        Path requested = Path.of(value);
        boolean explicit = requested.isAbsolute() || requested.getParent() != null || Files.exists(requested);
        List<Path> candidates = new ArrayList<>();
        if (explicit) {
            candidates.add(requested);
        } else {
            for (String parent : System.getenv().getOrDefault("PATH", "").split(Pattern.quote(File.pathSeparator))) {
                if (!parent.isBlank()) candidates.add(Path.of(parent).resolve(value));
            }
        }
        for (Path candidate : candidates) {
            if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return candidate.toAbsolutePath().normalize();
            if (System.getProperty("os.name").startsWith("Windows")) {
                Path windows = Path.of(candidate + ".exe");
                if (Files.isRegularFile(windows) && Files.isExecutable(windows)) return windows.toAbsolutePath().normalize();
            }
        }
        throw new VarDictFiles.Missing("Cannot find an executable " + value + ". " + SETUP);
    }

    static Path launcherJava() throws IOException {
        String home = System.getenv("JAVA_HOME");
        if (home == null || home.isBlank()) return program("java");
        Path legacy = Path.of(home, "jre", "sh", "java");
        return program((Files.isExecutable(legacy) ? legacy : Path.of(home, "bin", "java")).toString());
    }

    static Map<Path, VarDictFiles.Stamp> check(Path home) throws IOException {
        if (!Files.isDirectory(home)) throw new VarDictFiles.Missing(SETUP + " Missing " + home);
        Map<Path, VarDictFiles.Stamp> checked = new LinkedHashMap<>();
        try (var stream = VarDictRelease.class.getResourceAsStream(FINGERPRINTS)) {
            if (stream == null) throw new IOException("Embedded VarDict release fingerprints missing. Rebuild the OmicsMatic JAR.");
            try (var reader = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8))) {
                for (String line; (line = reader.readLine()) != null;) {
                    if (line.isBlank() || line.startsWith("#")) continue;
                    String[] pair = line.split("\\s+", 2);
                    if (pair.length != 2 || !pair[0].matches("[0-9a-f]{64}")) throw new IOException("Invalid embedded VarDict release manifest.");
                    Path file = VarDictFiles.readable(home.resolve(pair[1]), "official VarDict release file");
                    var initial = VarDictFiles.Stamp.of(file);
                    if (!FollowupSupport.hash(file).equals(pair[0])) {
                        throw new VarDictFiles.Missing("The selected distribution differs from the pinned release at " + pair[1] + ". " + SETUP);
                    }
                    checked.put(file, initial);
                }
            }
        }
        if (checked.size() < 6 || !checked.containsKey(home.resolve("bin/VarDict"))) throw new IOException("Incomplete embedded release manifest.");
        if (!Files.isExecutable(home.resolve("bin/VarDict"))) throw new VarDictFiles.Missing("Restore execute permission on bin/VarDict. " + SETUP);
        return checked;
    }

    static void stage(List<String> command, Path working, Path input, Path output, Path log, int timeout,
                      List<String> warnings) throws IOException, InterruptedException {
        ProcessBuilder builder = new ProcessBuilder(command).directory(working.toFile())
                .redirectOutput(output.toFile()).redirectError(log.toFile());
        if (input != null) builder.redirectInput(input.toFile());
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new VarDictFiles.Missing("Cannot start " + command.get(0) + ". " + SETUP + " " + e.getMessage()); }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Stage exceeded --timeout-seconds. Inspect " + log.getFileName() + " and retry with sufficient time.");
            int status = process.exitValue();
            boolean diagnostic = false;
            try (var lines = Files.newBufferedReader(log)) {
                for (String line; (line = lines.readLine()) != null;) {
                    if (line.isBlank()) continue;
                    diagnostic = true;
                    if (line.contains("There was Exception while processing") || line.startsWith("Exception in thread ")
                            || line.startsWith("VarDictJava fails (")) {
                        throw new IOException("VarDict reported an incomplete call. Inspect " + log.getFileName() + ".");
                    }
                    if (line.contains("JAVA_HOME is set to an invalid directory") || line.contains("no 'java' command could be found")
                            || line.contains("UnsupportedClassVersionError") || line.contains("Can't locate ") && line.contains("in @INC")
                            || line.contains("there is no package called")) {
                        throw new VarDictFiles.Missing("The upstream runtime is incomplete. Inspect " + log.getFileName() + ". " + SETUP);
                    }
                }
            }
            if (status != 0) throw new IOException("Stage exited " + status + ". Inspect " + log.getFileName() + ".");
            if (diagnostic) warnings.add("The original program wrote diagnostics to " + log.getFileName() + ". Read this log alongside the calls.");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }
}

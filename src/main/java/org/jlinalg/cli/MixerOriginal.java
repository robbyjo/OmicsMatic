/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.concurrent.TimeUnit;

final class MixerOriginal {
    private MixerOriginal() {}
    static final String RELEASE = "1.3.0";
    static final String COMMIT = "ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b";
    static final String IMAGE_LIB = "87d941501df9b5b259dc3c611879349f99ab28be7d6a85cd6744f656816bbd44";
    private static final Map<String,String> SOURCES = Map.of(
            "mixer.py", "3318e3297d3a9e60b4225f06704ca8c2ad71f0490d4822c91ca7b7e82840a71d",
            "mixer/cli.py", "8d9d24320f3173e51423e139824d900d7ff2f2e562a04a2ff2af96dd34709e02",
            "mixer/libbgmg.py", "8aa21801c8e79e649e0952776692ed6eae4b621ba2ae94582c214cd7e7f16880",
            "mixer/utils.py", "b29ff1374489051c182365f773f4e7025f77498a0bf4982dd200071188aad41f");

    static void run(String op, Map<String,String> opts, Path stage, Map<String,Object> evidence, List<String> warnings)
            throws Exception {
        List<String> arguments = MixerOriginalInputs.arguments(op, opts, evidence);
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        Path defaultRoot = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "mixer", RELEASE);
        Path root = Path.of(opts.getOrDefault("runtime-dir", defaultRoot.toString())).toAbsolutePath().normalize();
        Path driver = MixerOriginalInputs.regular(Path.of(opts.getOrDefault("mixer-py", root.resolve("precimed/mixer.py").toString())));
        Path lib = MixerOriginalInputs.regular(Path.of(opts.getOrDefault("lib", root.resolve("lib/libbgmg.so").toString())));
        String python = FollowupSupport.executable(opts.getOrDefault("python", root.resolve("bin/python").toString()));
        var hashes = new LinkedHashMap<String,String>();
        for (var expected : SOURCES.entrySet()) {
            Path file = expected.getKey().equals("mixer.py") ? driver : driver.getParent().resolve(expected.getKey());
            String hash = FollowupSupport.hash(MixerOriginalInputs.regular(file));
            hashes.put(expected.getKey(), hash);
            if (!hash.equals(expected.getValue())) throw new NoSuchFileException("MiXeR source differs from tagged distribution at " + file +
                    ". Install the original source from commit " + COMMIT);
        }
        String libHash = FollowupSupport.hash(lib);
        evidence.put("source_commit", COMMIT);
        evidence.put("release", RELEASE);
        evidence.put("original_engine_masthead", "1.2.0");
        evidence.put("source_sha256", hashes);
        evidence.put("shared_library_sha256", libHash);
        if (!libHash.equals(IMAGE_LIB)) warnings.add("The shared library differs from the official MiXeR 1.3.0 Linux image. Verify that your platform build comes from the recorded source commit. See manifest.yaml for its SHA-256.");
        Path products = Files.createDirectory(stage.resolve("original"));
        var command = new ArrayList<>(List.of(python, driver.toString(), op, "--lib", lib.toString(), "--out", "original/model"));
        command.addAll(arguments);
        evidence.put("command", command);
        Path log = stage.resolve("runtime.log");
        ProcessBuilder builder = new ProcessBuilder(command).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PYTHONDONTWRITEBYTECODE", "1");
        int code = execute(builder, timeout);
        evidence.put("upstream_exit", code);
        String tail = inspectLog(log, warnings);
        inspectLog(products.resolve("model.log"), warnings);
        if (code != 0) {
            String line = tail.toLowerCase(Locale.ROOT);
            if (line.contains("modulenotfounderror") || line.contains("importerror:") || line.contains("cannot open shared object file") ||
                    line.contains("undefined symbol:") || line.contains("wrong elf class") || line.contains("interp2d") && line.contains("has been removed"))
                throw new NoSuchFileException("The original Python or native dependencies could not load. Restore the MiXeR 1.3.0 environment. " + tail);
            throw new IOException("Original " + op + " exited " + code + ". " + tail);
        }
        MixerOriginalResults.publish(products.resolve("model.json"), stage.resolve("results.tsv"), op, warnings, evidence);
    }

    private static String inspectLog(Path file, List<String> warnings) throws IOException {
        if (!Files.isRegularFile(file)) return "";
        var last = new ArrayDeque<String>();
        int warningCount = 0;
        try (BufferedReader reader = Files.newBufferedReader(file)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                if (last.size() == 6) last.removeFirst();
                last.addLast(line.length() > 500 ? line.substring(0,500) : line);
                if (line.toLowerCase(Locale.ROOT).contains("warning")) warningCount++;
            }
        }
        if (warningCount > 0) warnings.add("The original process reported " + warningCount + " warning lines in " + file.getFileName() + ". Review them before interpreting the fitted model or diagnostic curves.");
        return String.join(" | ", last);
    }

    private static int execute(ProcessBuilder builder, int timeout) throws Exception {
        Process child;
        try { child = builder.start(); }
        catch (IOException e) { throw new NoSuchFileException("Unable to launch MiXeR Python. Select --python or --runtime-dir. " + e.getMessage()); }
        try {
            if (!child.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Original MiXeR exceeded --timeout-seconds=" + timeout);
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                var descendants = OwnedProcesses.descendants(child).toList();
                descendants.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
                for (var process : descendants) if (process.isAlive()) process.onExit().get(10, TimeUnit.SECONDS);
            }
        }
    }
}

/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Invokes a registered local installation through its original argument interface. */
final class GisticRuntime {
    private GisticRuntime() {}
    private record Argument(String name, String flag) {}
    private static final List<Argument> FILES = List.of(new Argument("segments","-seg"), new Argument("refgene","-refgene"),
            new Argument("markers","-mk"), new Argument("cnv","-cnv"), new Argument("sample-list","-alf"));
    private static final List<Argument> PARAMETERS = List.of(new Argument("amp-threshold","-ta"), new Argument("del-threshold","-td"),
            new Argument("cap","-cap"), new Argument("confidence","-conf"), new Argument("q-cutoff","-qvt"),
            new Argument("broad-analysis","-broad"), new Argument("arm-peel","-armpeel"), new Argument("gene-gistic","-genegistic"),
            new Argument("resolution","-res"), new Argument("broad-length","-brlen"), new Argument("max-segments","-maxseg"),
            new Argument("join-segments","-js"), new Argument("sample-center","-scent"),
            new Argument("remove-x","-rx"), new Argument("save-gene","-savegene"), new Argument("save-data","-savedata"),
            new Argument("save-seg","-saveseg"));
    private static final Pattern ALL_LESIONS = Pattern.compile("all_lesions(\\.conf_[0-9.]+\\.txt)");

    static void run(Map<String,String> options, Path work, Path stage, Map<String,Object> manifest) throws Exception {
        Path executable = executable(options.getOrDefault("executable", System.getenv("GISTIC_EXECUTABLE")));
        Path mcr = options.containsKey("mcr-root") ? matlabRoot(Path.of(options.get("mcr-root"))) : null;
        int timeout = options.containsKey("timeout-seconds") ? FollowupSupport.integer(options,"timeout-seconds",0,1,Integer.MAX_VALUE) : 0;
        Path raw = Files.createDirectory(work.resolve("raw")).toAbsolutePath();
        List<String> command = arguments(options, executable, raw);
        Path stdout = stage.resolve("gistic.stdout.log"), stderr = stage.resolve("gistic.stderr.log");
        Path cwd = raw;
        // The original Broad gistic2 shell wrapper executes ./gp_gistic2_from_seg relative to its installation.
        if (executable.getFileName().toString().equals("gistic2")
                && Files.isRegularFile(executable.getParent().resolve("gp_gistic2_from_seg"))) cwd = executable.getParent();
        var pb = new ProcessBuilder(command).directory(cwd.toFile())
                .redirectOutput(stdout.toFile()).redirectError(stderr.toFile());
        manifest.put("runtime_argv", List.copyOf(command));
        manifest.put("runtime_cwd", cwd.toString());
        manifest.put("runtime_stdout", stdout.getFileName().toString());
        manifest.put("runtime_stderr", stderr.getFileName().toString());
        String digest = FollowupSupport.hash(executable);
        manifest.put("runtime_executable_sha256", digest);
        if (mcr != null) {
            manifest.put("matlab_runtime_root", mcr.toString());
            configureMatlab(pb.environment(), mcr);
        }
        Process child;
        try {
            child = pb.start();
        } catch (IOException e) {
            throw new NoSuchFileException("Cannot start " + executable + ". Check execute permission, the wrapper interpreter, "
                    + "platform and MATLAB runtime. " + e.getMessage());
        }
        try {
            child.getOutputStream().close();
            if (timeout == 0) child.waitFor();
            else if (!child.waitFor(timeout, TimeUnit.SECONDS)) {
                manifest.put("runtime_timed_out", true);
                throw new IOException("GISTIC exceeded --timeout-seconds. Review both gistic logs and allow more time.");
            }
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().onExit().join();
            }
            if (!child.isAlive()) manifest.put("runtime_exit", child.exitValue());
        }
        if (!digest.equals(FollowupSupport.hash(executable))) throw new IOException("GISTIC executable changed during this run.");
        if (child.exitValue() != 0) {
            if (missingMatlab(stderr) || missingMatlab(stdout))
                throw new NoSuchFileException("The registered executable could not load MATLAB Compiler Runtime. Configure its "
                        + "matching runtime and wrapper or supply --mcr-root for the compiled binary. Inspect gistic.stderr.log.");
            throw new IOException("GISTIC exited " + child.exitValue() + ". Check the segment, reference and run options in gistic.stderr.log and gistic.stdout.log.");
        }
        manifest.put("upstream_report_rows", validate(raw, work));
    }

    static List<String> arguments(Map<String,String> options, Path exe, Path raw) throws IOException {
        List<String> args = new ArrayList<>(List.of(exe.toString(), "-b", raw.toAbsolutePath() + File.separator));
        for (Argument opt : FILES) {
            String value = options.get(opt.name);
            if (value == null) {
                if (opt.name.equals("segments") || opt.name.equals("refgene"))
                    throw new IOException("Missing required --" + opt.name + ".");
                continue;
            }
            Path path = Path.of(value).toAbsolutePath().normalize();
            if (!Files.isRegularFile(path)) throw new NoSuchFileException("Supply an existing --" + opt.name + " file: " + path);
            args.add(opt.flag);
            args.add(path.toString());
        }
        for (Argument opt : PARAMETERS) {
            if (!options.containsKey(opt.name)) continue;
            String value = options.get(opt.name);
            args.add(opt.flag);
            args.add(switch (opt.name) {
                case "broad-analysis", "arm-peel", "gene-gistic", "remove-x", "save-gene", "save-data", "save-seg" -> bool(value, opt.name);
                case "max-segments", "join-segments" -> {
                    FollowupSupport.integer(options,opt.name,0,1,Integer.MAX_VALUE);
                    yield value;
                }
                case "sample-center" -> {
                    if (!Set.of("mean","median","none").contains(value))
                        throw new IOException("--sample-center accepts mean, median or none.");
                    yield value;
                }
                default -> decimal(value, opt.name);
            });
        }
        return args;
    }

    private static String bool(String value, String key) throws IOException {
        return switch (value.toLowerCase(Locale.ROOT)) {
            case "true", "1" -> "1";
            case "false", "0" -> "0";
            default -> throw new IOException("--" + key + " must be 0, 1, true or false.");
        };
    }

    private static String decimal(String text, String key) throws IOException {
        try {
            BigDecimal v = new BigDecimal(text);
            boolean bounded = Set.of("confidence","q-cutoff","broad-length").contains(key);
            boolean strictlyPositive = Set.of("cap","confidence","resolution","broad-length").contains(key);
            if (v.signum() >= (strictlyPositive ? 1 : 0) && (!bounded || v.compareTo(BigDecimal.ONE) <= 0))
                return text;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid --" + key + " value '" + text + "'. Check its documented numeric range.");
    }

    private static Path executable(String value) throws IOException {
        if (value == null || value.isBlank())
            throw new NoSuchFileException("Supply --executable or set GISTIC_EXECUTABLE to your registered local GISTIC installation.");
        Path path = Path.of(value);
        if (!Files.isRegularFile(path) && path.getParent() == null) {
            for (String dir : System.getenv().getOrDefault("PATH","").split(Pattern.quote(File.pathSeparator))) {
                if (dir.isBlank()) continue;
                Path candidate = Path.of(dir).resolve(path);
                if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return candidate.toAbsolutePath().normalize();
            }
        }
        if (!Files.isRegularFile(path) || !Files.isExecutable(path))
            throw new NoSuchFileException("Set --executable to an executable, licensed local GISTIC program or configured wrapper: " + value);
        return path.toAbsolutePath().normalize();
    }

    private static Path matlabRoot(Path path) throws IOException {
        Path root = path.toAbsolutePath().normalize();
        if (!Files.isDirectory(root.resolve("runtime/glnxa64")) && Files.isDirectory(root.resolve("v83"))) root = root.resolve("v83");
        if (!Files.isDirectory(root.resolve("runtime/glnxa64")))
            throw new NoSuchFileException("Set --mcr-root to the installed Linux MATLAB Runtime with runtime/glnxa64 "
                    + "(v83 for GISTIC 2.0.23): " + path);
        return root;
    }

    private static void configureMatlab(Map<String,String> env, Path root) {
        List<String> paths = new ArrayList<>();
        for (String sub : List.of("runtime/glnxa64", "bin/glnxa64", "sys/os/glnxa64","sys/opengl/lib/glnxa64"))
            if (Files.isDirectory(root.resolve(sub))) paths.add(root.resolve(sub).toString());
        String old = env.get("LD_LIBRARY_PATH");
        if (old != null && !old.isEmpty()) paths.add(old);
        env.put("LD_LIBRARY_PATH", String.join(File.pathSeparator, paths));
        env.put("MCR_ROOT", root.toString());
        env.put("XAPPLRESDIR", root.resolve("X11/app-defaults").toString());
    }

    private static boolean missingMatlab(Path log) throws IOException {
        try (BufferedReader lines = Files.newBufferedReader(log)) {
            for (String line; (line = lines.readLine()) != null;) {
                String s = line.toLowerCase(Locale.ROOT);
                if (s.contains("could not find") && (s.contains("matlab runtime") || s.contains("matlab compiler runtime"))
                        || s.contains("error while loading shared libraries") && s.contains("libmw")) return true;
            }
        }
        return false;
    }

    static Map<String,Long> validate(Path raw, Path normalized) throws IOException {
        List<Path> lesionFiles;
        try (var tree = Files.walk(raw)) {
            var paths = tree.toList();
            for (Path p : paths) if (!Files.isDirectory(p, LinkOption.NOFOLLOW_LINKS) && !Files.isRegularFile(p, LinkOption.NOFOLLOW_LINKS))
                throw new IOException("Original result contains a non-regular output: " + raw.relativize(p));
            lesionFiles = paths.stream().filter(p -> p.getParent().equals(raw)
                    && ALL_LESIONS.matcher(p.getFileName().toString()).matches()).toList();
        }
        if (lesionFiles.size() != 1) throw new IOException("Expected one original all_lesions.conf_*.txt in the GISTIC output.");
        Path lesions = lesionFiles.get(0);
        String suffix = lesions.getFileName().toString().substring("all_lesions".length());
        Path amp = optional(raw.resolve("amp_genes" + suffix)), del = optional(raw.resolve("del_genes" + suffix));
        Path scores = raw.resolve("scores.gistic"), broad = optional(raw.resolve("broad_significance_results.txt"));
        if (!Files.isRegularFile(scores)) throw new IOException("GISTIC exited successfully but scores.gistic is missing. Inspect the original logs.");
        var counts = GisticResults.write(lesions, amp, del, scores, broad, normalized);
        if (!counts.get("lesions.tsv").equals(counts.getOrDefault("gene-peaks.tsv", 0L)))
            throw new IOException("Lesion and gene reports have different peak counts. Check the original GISTIC logs and tables.");
        return counts;
    }

    private static Path optional(Path file) throws IOException {
        return Files.isRegularFile(file) && Files.size(file) > 0 ? file : null;
    }
}

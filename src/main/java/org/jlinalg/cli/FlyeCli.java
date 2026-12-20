/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs a pinned Flye release and publishes its verified terminal assembly products. */
final class FlyeCli {
    private static final String HELP = """
            flye assemble-original (--reads FILE | --reads-list FILE) --read-type TYPE --out NEW
              [--runtime-version 2.4.1|2.8.1|2.9-b1768|2.9.3] [--executable PATH]
              [--genome-size SIZE] [--threads 1] [--iterations 1] [--min-overlap BP]
              [--hifi-error RATE] [--meta true|false] [--min-read-cov-cutoff N] [--timeout-seconds 86400]
            FILE is long-read FASTA/FASTQ (optionally gzipped). A list has one path per line.
            Relative read paths in the list resolve against its directory. Use one read technology per run.
            Historical plant default 2.4.1 requires --genome-size (e.g. 160k). Every version
            accepts nano-raw, nano-corr, pacbio-raw and pacbio-corr. Later releases add pacbio-hifi;
            2.9 and 2.9.3 also accept nano-hq. --min-overlap and --iterations follow the stock release.
            --hifi-error supplies the published 2.8.1 pacbio-hifi error fraction. The 2.9 releases
            support the named minimum read coverage setting; --meta enables uneven-coverage mode.
            Outputs assembly.fasta, assembly_info.txt, assembly_graph.gfa, assembly_graph.gv and flye.log.
            """;
    private static final Set<String> OPTIONS = Set.of("reads", "reads-list", "read-type", "out",
            "runtime-version", "executable", "genome-size", "threads", "iterations", "min-overlap",
            "hifi-error", "meta", "min-read-cov-cutoff", "timeout-seconds");
    private static final Map<String,String> VERSIONS = Map.of("2.4.1", "2.4.1-release", "2.8.1", "2.8.1-b1676",
            "2.9", "2.9-b1768", "2.9.3", "2.9.3-b1797");
    private static final Set<String> CLASSIC_TYPES = Set.of("nano-raw", "nano-corr", "pacbio-raw", "pacbio-corr");
    private static final List<String> PRODUCTS = List.of("assembly.fasta", "assembly_info.txt", "assembly_graph.gfa", "assembly_graph.gv", "flye.log");
    private FlyeCli() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            out.print(FlyeInspect.HELP);
            return 0;
        }
        if (args[0].equals("inspect")) return FlyeInspect.run(args, out, err);
        if (!args[0].equals("assemble-original")) {
            err.println("FAIL2. Choose flye assemble-original or flye inspect.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("flye", args[0], options, out, err,
                    (work, manifest, warnings) -> assemble(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See flye assemble-original --help.");
            return 2;
        }
    }

    private static Path readable(Path path, String option) throws IOException {
        Path file = path.toAbsolutePath().normalize();
        if (!Files.isReadable(file) || !Files.isRegularFile(file))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable " + option + " file " + file);
        return file;
    }

    private static List<Path> reads(Map<String,String> options) throws IOException {
        if (options.containsKey("reads") == options.containsKey("reads-list"))
            throw new IllegalArgumentException("Supply exactly one of --reads or --reads-list");
        if (options.containsKey("reads")) return List.of(readable(Path.of(options.get("reads")), "--reads"));
        Path list = readable(Path.of(options.get("reads-list")), "--reads-list");
        List<Path> result = new ArrayList<>();
        Set<Path> seen = new HashSet<>();
        for (String name : Files.readAllLines(list)) {
            if (name.isBlank()) continue;
            Path read = readable(list.getParent().resolve(name), "long reads");
            if (!seen.add(read.toRealPath())) throw new IllegalArgumentException("Duplicate read file in --reads-list " + read);
            result.add(read);
        }
        if (result.isEmpty()) throw new IllegalArgumentException("Add at least one read path to --reads-list");
        return result;
    }

    private static Path executable(Map<String,String> options, String version) throws IOException {
        if (options.containsKey("executable")) return readable(Path.of(options.get("executable")), "--executable");
        Path installed = Path.of(System.getProperty("user.home"), ".local", "share", "omicsmatic", "flye", version, "bin", "flye");
        if (Files.isRegularFile(installed)) return installed;
        for (String folder : System.getenv().getOrDefault("PATH", "").split(java.io.File.pathSeparator)) {
            if (folder.isBlank()) continue;
            for (String name : List.of("flye", "flye.exe")) {
                Path candidate = Path.of(folder).resolve(name).toAbsolutePath();
                if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return candidate;
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Install Flye " + version + " on a supported system and specify --executable PATH");
    }

    private static int invoke(List<String> command, Path directory, Path log, int seconds) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(command).directory(directory.toFile())
                    .redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot launch " + command.get(0)
                    + ". Install the original executable and its supported Python interpreter; supply --executable");
        }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(seconds, TimeUnit.SECONDS))
                throw new IOException("Flye exceeded --timeout-seconds; inspect upstream.log before retrying");
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                process.descendants().forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }

    private static void assemble(Map<String,String> options, Path work, Map<String,Object> manifest,
                                 List<String> warnings) throws Exception {
        String edition = options.getOrDefault("runtime-version", "2.4.1");
        String version = edition.equals("2.9-b1768") ? "2.9" : edition;
        if (!VERSIONS.containsKey(version)) throw new IllegalArgumentException("Choose --runtime-version 2.4.1, 2.8.1, 2.9-b1768 or 2.9.3");
        String type = FollowupSupport.required(options, "read-type");
        boolean supported = CLASSIC_TYPES.contains(type) || type.equals("pacbio-hifi") && !version.equals("2.4.1")
                || type.equals("nano-hq") && version.startsWith("2.9");
        if (!supported) throw new IllegalArgumentException("Unsupported --read-type " + type + " for Flye " + version + ". See flye assemble-original --help");
        String size = options.get("genome-size");
        if (size == null && version.equals("2.4.1")) throw new IllegalArgumentException("Supply --genome-size for Flye 2.4.1");
        if (size != null && (!size.matches("[0-9]+|[0-9]+(?:\\.[0-9]+)?[kKmMgG]") || !(Double.parseDouble(size.replaceAll("[kKmMgG]$", "")) > 0)))
            throw new IllegalArgumentException("Supply a positive --genome-size in bp or with a k, m or g suffix");
        int threads = FollowupSupport.integer(options, "threads", 1, 1, 128);
        int iterations = FollowupSupport.integer(options, "iterations", 1, 0, 10);
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        int overlap = FollowupSupport.integer(options, "min-overlap", 1000, 1000, 10000);
        boolean meta = FollowupSupport.bool(options, "meta", false);
        if (options.containsKey("hifi-error")) {
            if (version.equals("2.4.1") || !type.equals("pacbio-hifi"))
                throw new IllegalArgumentException("--hifi-error requires pacbio-hifi reads and Flye 2.8.1 or later");
            double rate = FollowupSupport.finite(options.get("hifi-error"), "--hifi-error");
            if (!(rate > 0 && rate < 1)) throw new IllegalArgumentException("--hifi-error must be a fraction between 0 and 1");
        }
        if (options.containsKey("min-read-cov-cutoff") && !version.startsWith("2.9"))
            throw new IllegalArgumentException("--min-read-cov-cutoff needs the named configuration override available in Flye 2.9 or later");
        int coverageCutoff = FollowupSupport.integer(options, "min-read-cov-cutoff", 3, 0, Integer.MAX_VALUE);
        List<Path> input = reads(options);
        List<String> command = new ArrayList<>();
        Path program = executable(options, version);
        Path runtime = work.getParent().resolve("runtime.log");
        if (invoke(List.of(program.toString(), "--version"), work, runtime, Math.min(timeout, 30)) != 0
                || !Files.readString(runtime).trim().equals(VERSIONS.get(version)))
            throw new VariantScoreAnalysis.Unavailable("Expected Flye " + VERSIONS.get(version)
                    + ". Check runtime.log and supply the matching --executable and interpreter");
        Map<String,String> hashes = new LinkedHashMap<>();
        command.add(program.toString());
        command.add("--" + type);
        for (Path file : input) {
            try (var in = FollowupSupport.textReader(file)) {
                String header = in.readLine();
                if (header == null) throw new VariantScoreAnalysis.Unavailable("No reads in " + file + ". Restore the intended long-read FASTA or FASTQ");
                if (header.length() < 2 || !(header.startsWith(">") || header.startsWith("@")))
                    throw new IOException("Expected a FASTA/FASTQ read header in " + file);
            }
            hashes.put(file.toString(), FollowupSupport.hash(file));
            command.add(file.toString());
        }
        Path staging = work.resolve("upstream-work");
        command.addAll(List.of("--out-dir", staging.toString(), "--threads", Integer.toString(threads), "--iterations", Integer.toString(iterations)));
        if (size != null) command.addAll(List.of("--genome-size", size));
        if (options.containsKey("min-overlap")) command.addAll(List.of("--min-overlap",
                Integer.toString(overlap)));
        if (meta) command.add("--meta");
        if (options.containsKey("hifi-error")) command.addAll(List.of("--hifi-error", options.get("hifi-error")));
        if (options.containsKey("min-read-cov-cutoff"))
            command.addAll(List.of("--extra-params", "min_read_cov_cutoff=" + coverageCutoff));
        manifest.put("upstream_arguments", List.copyOf(command));
        manifest.put("version", VERSIONS.get(version));
        manifest.put("read_type", type);
        manifest.put("reads_sha256", hashes);
        manifest.put("executable_sha256", FollowupSupport.hash(program));
        manifest.put("threads", threads);
        manifest.put("iterations", iterations);
        Path log = work.getParent().resolve("upstream.log");
        int status = invoke(command, work, log, timeout);
        try (var lines = Files.lines(log)) {
            lines.filter(line -> line.contains(" WARN") || line.contains(" WARNING")).distinct().forEach(warnings::add);
        }
        if (status != 0) throw new IOException("Flye exited " + status
                + ". See upstream.log for read format, usable overlaps, coverage and runtime diagnostics");
        for (String name : PRODUCTS) {
            Path file = staging.resolve(name);
            if (!Files.isRegularFile(file) || Files.size(file) == 0)
                throw new IOException("Flye returned zero but did not produce a nonempty " + name + ". Inspect upstream.log");
        }
        manifest.put("verified_fragments", FlyeInspect.validateAssembly(staging.resolve("assembly_info.txt"), staging.resolve("assembly.fasta")));
        for (String name : PRODUCTS) Files.move(staging.resolve(name), work.resolve(name));
        FollowupSupport.removeTree(staging);
    }
}

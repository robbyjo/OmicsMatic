/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/** Linux executable bundles distributed by the upstream authors for the named releases. */
final class MegaHitOriginal {
    private MegaHitOriginal() {}
    static final List<String> PRODUCTS = List.of("final.contigs.fa", "log", "opts.txt", "options.json", "intermediate_contigs");
    record Release(String tag, String commit, String banner, String settings, Map<String,String> programs) {}

    static Release release(String name) throws IOException {
        return switch (name) {
            case "1.1.4" -> new Release(name, "b70d24b8d719af9161e5329005bc41111110dc18", "MEGAHIT v1.1.3", "opts.txt",
                    Map.of("megahit", "423fe6f430d3a393e9d6786edbfc6589cbc90978e338cb6a66f2bf38b1e5e578",
                           "megahit_asm_core", "c4dbcdc62f94c38781e303bdb70ca50734b1fdd0053e3cc684a0bccd855e2486",
                           "megahit_sdbg_build", "cfbfb5f7f5dd218c9c9a050c0fb065d6dbdf188a6063ff0244aaed7dcb5a9fe9",
                           "megahit_toolkit", "5de6de2b8b339ae2cce7a8b4c16ce2c37619c60b741d9643ebd769413deb408e"));
            case "1.2.9" -> new Release(name, "d729cca1e201ca16749b67f750b0bc5465c9a990", "MEGAHIT v1.2.9", "options.json",
                    Map.of("megahit", "723f8a4993c0777c4259d26b9576dcbbd14496ccd9325344505c9447f6344d98",
                           "megahit_core", "f2c35a6ab518d2ff33a089b9f0208b66ef281acb92220117eaa188a010500c4f",
                           "megahit_core_popcnt", "e3f37e95b85527b8812a0c7e308cd4f4b746e6078dc772fa70ce83a873303bb5",
                           "megahit_core_no_hw_accel", "2f9cfb075bf32b4270f67b917d01f8c9f03a08a553c46bbfc58cd14df401241e"));
            default -> throw new IOException("--release must be 1.1.4 or 1.2.9");
        };
    }

    static List<String> originalSettings(Map<String,String> opts) throws IOException {
        List<String> args = new ArrayList<>();
        for (String key : List.of("threads", "min-count", "min-contig-len")) {
            if (!opts.containsKey(key)) continue;
            int min = key.equals("min-count") ? 1 : 0;
            int number = FollowupSupport.integer(opts, key, min, min, Integer.MAX_VALUE);
            args.addAll(List.of(key.equals("threads") ? "-t" : "--" + key, Integer.toString(number)));
        }
        if (opts.containsKey("memory")) {
            double memory = FollowupSupport.number(opts, "memory", 0);
            if (memory <= 0) throw new IOException("--memory must be a positive byte count or a fraction less than one");
            args.addAll(List.of("-m", opts.get("memory")));
        }
        if (opts.containsKey("k-list")) {
            int[] sizes = Arrays.stream(opts.get("k-list").split(",", -1)).map(String::trim).mapToInt(Integer::parseInt).sorted().toArray();
            for (int i = 0; i < sizes.length; i++) {
                if (sizes[i] < 15 || sizes[i] > 255 || sizes[i] % 2 == 0 || (i > 0 && sizes[i] - sizes[i-1] > 28))
                    throw new IOException("--k-list must contain odd sizes 15..255 with adjacent sorted increments at most 28");
            }
            args.addAll(List.of("--k-list", String.join(",", Arrays.stream(sizes).mapToObj(Integer::toString).toList())));
        }
        if (opts.containsKey("presets")) {
            String preset = opts.get("presets");
            if (!Set.of("meta-sensitive", "meta-large").contains(preset)) throw new IOException("Unknown original --presets " + preset);
            args.addAll(List.of("--presets", preset));
        }
        return args;
    }

    private static void verifyPrograms(Path bin, Release release) throws IOException {
        for (var entry : release.programs.entrySet()) {
            Path path = MegaHitLibraries.readable(bin.resolve(entry.getKey()), "Original MEGAHIT " + release.tag + " " + entry.getKey());
            if (!Files.isExecutable(path) || !FollowupSupport.hash(path).equals(entry.getValue()))
                throw new NoSuchFileException("Restore authenticated MEGAHIT " + release.tag + " " + entry.getKey()
                        + " with SHA-256 " + entry.getValue() + " under --runtime-dir/bin");
        }
    }

    private static void requireUtility(String command) throws NoSuchFileException {
        for (String prefix : System.getenv().getOrDefault("PATH", "").split(java.io.File.pathSeparator)) {
            if (prefix.isBlank()) continue;
            Path candidate = Path.of(prefix).resolve(command);
            if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) return;
        }
        throw new NoSuchFileException("Original MEGAHIT needs " + command + " on PATH");
    }

    static Map<String,Object> assemble(Map<String,String> opts, Path output, List<String> warnings) throws Exception {
        Release release = release(FollowupSupport.required(opts, "release"));
        List<String> settings = originalSettings(opts);
        boolean intermediates = FollowupSupport.bool(opts, "keep-intermediates", false);
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 0, 0, Integer.MAX_VALUE);
        MegaHitLibraries inputs = MegaHitLibraries.read(opts);
        Path defaultPrefix = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "megahit", release.tag);
        Path bin = Path.of(opts.getOrDefault("runtime-dir", System.getenv().getOrDefault("MEGAHIT_RUNTIME", defaultPrefix.toString())))
                .toAbsolutePath().normalize().resolve("bin");
        verifyPrograms(bin, release);
        if (!System.getProperty("os.name").equalsIgnoreCase("Linux") ||
                !Set.of("amd64", "x86_64").contains(System.getProperty("os.arch")))
            throw new NoSuchFileException("The pinned upstream executables require x86-64 Linux. Use a Linux host with the release installed");
        requireUtility("cat");
        for (String codec : inputs.files.values().stream().map(MegaHitLibraries.FileInfo::compression).distinct().toList()) {
            if (codec.equals(".gz")) requireUtility("gzip");
            if (codec.equals(".bz2")) requireUtility("bzip2");
        }
        // The original launchers build shell commands from some paths. Only generated safe paths enter those commands.
        Path work = Files.createTempDirectory(Path.of("/tmp"), "omicsmatic-megahit-");
        try {
            Path localBin = Files.createDirectory(work.resolve("bin"));
            for (String name : release.programs.keySet()) {
                if (name.equals("megahit")) Files.copy(bin.resolve(name), localBin.resolve(name));
                else Files.createSymbolicLink(localBin.resolve(name), bin.resolve(name));
            }
            Path privatePython = bin.resolve("python");
            String interpreter = Files.isExecutable(privatePython) ? privatePython.toString() : "python3";
            List<String> command = new ArrayList<>(List.of(interpreter, localBin.resolve("megahit").toString()));
            command.addAll(inputs.originalArguments(work));
            command.addAll(settings);
            Path assembled = work.resolve("assembly");
            command.addAll(List.of("-o", assembled.toString()));
            Path log = output.resolve("runtime.log");
            ProcessBuilder builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            builder.environment().remove("PYTHONPATH");
            builder.environment().remove("PYTHONHOME");
            builder.environment().put("PYTHONDONTWRITEBYTECODE", "1");
            builder.environment().put("PYTHONNOUSERSITE", "1");
            builder.environment().put("TMPDIR", work.toString());
            Process proc;
            try {
                proc = builder.start();
            } catch (IOException failure) {
                throw new NoSuchFileException("Unable to launch Python 3 for the original assembler. Install python3 or provide bin/python under --runtime-dir: " + failure.getMessage());
            }
            try {
                proc.getOutputStream().close();
                if (timeout > 0 && !proc.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Original assembly exceeded --timeout-seconds=" + timeout);
                int exitCode = proc.waitFor();
                if (exitCode != 0) throw new IOException("Original MEGAHIT exited " + exitCode + ". Check the release log, reads, available memory and disk space");
            } finally {
                if (proc.isAlive()) {
                    var children = OwnedProcesses.descendants(proc).toList();
                    children.forEach(ProcessHandle::destroyForcibly);
                    proc.destroyForcibly().waitFor();
                    for (ProcessHandle child : children) {
                        if (child.isAlive()) child.onExit().get(10, TimeUnit.SECONDS);
                    }
                }
            }
            Map<String,Object> evidence = new LinkedHashMap<>(inspectAssembly(assembled, release,
                    FollowupSupport.integer(opts, "min-contig-len", 200, 0, Integer.MAX_VALUE), warnings));
            inputs.verifyUnchanged();
            verifyPrograms(bin, release);
            for (String name : List.of("final.contigs.fa", "log", release.settings)) Files.copy(assembled.resolve(name), output.resolve(name));
            if (intermediates) {
                Path target = Files.createDirectory(output.resolve("intermediate_contigs"));
                try (var files = Files.list(assembled.resolve("intermediate_contigs"))) {
                    for (Path file : files.toList()) {
                        if (Files.isSymbolicLink(file) || !Files.isRegularFile(file)) throw new IOException("Unexpected original intermediate path: " + file.getFileName());
                        Files.copy(file, target.resolve(file.getFileName()));
                    }
                }
            }
            evidence.put("release", release.tag);
            evidence.put("source_commit", release.commit);
            evidence.put("reported_banner", release.banner);
            evidence.put("original_program_sha256", release.programs);
            evidence.put("original_arguments", command.subList(2, command.size()));
            evidence.put("inputs", inputs.evidence());
            evidence.put("libraries", inputs.libraries.stream().map(lib -> Map.of("type", lib.type(),
                    "read1", lib.first().toString(), "read2", lib.second() == null ? "" : lib.second().toString())).toList());
            if (inputs.sheet != null) evidence.put("library_table", Map.of("path", inputs.sheet.toString(), "sha256", inputs.sheetSha));
            if (release.tag.equals("1.1.4")) warnings.add("The verified upstream v1.1.4 tag and release binaries identify themselves as MEGAHIT v1.1.3. The manifest records their exact source and executable hashes.");
            if (opts.containsKey("presets") && (opts.containsKey("k-list") || opts.containsKey("min-count")))
                warnings.add("The original preset can override your explicit k-mer or minimum-count settings. See the original log and settings file.");
            return evidence;
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    private static final Pattern TOTAL = Pattern.compile("(\\d+) contigs, total (\\d+) bp, min (\\d+) bp, max (\\d+) bp,");

    static Map<String,Object> inspectAssembly(Path assembled, Release release, int min, List<String> warnings) throws IOException {
        Path log = assembled.resolve("log"), fasta = assembled.resolve("final.contigs.fa");
        if (!Files.isRegularFile(log) || !Files.isRegularFile(fasta) ||
                !Files.isRegularFile(assembled.resolve(release.settings)) || Files.size(assembled.resolve(release.settings)) == 0)
            throw new IOException("Original assembly is missing its final FASTA, original log or settings file");
        boolean done = false, banner = false;
        long[] printed = null;
        try (BufferedReader lines = Files.newBufferedReader(log)) {
            String line;
            while ((line = lines.readLine()) != null) {
                banner |= line.contains(release.banner);
                done |= line.contains("ALL DONE.");
                if (line.contains("cat:") && line.contains("No such file") && line.matches(".*[/ ]k\\d+\\.contigs\\.fa.*"))
                    throw new IOException("The original merge could not read its final-k contigs");
                Matcher match = TOTAL.matcher(line);
                if (match.find()) printed = new long[]{Long.parseLong(match.group(1)), Long.parseLong(match.group(2)),
                        Long.parseLong(match.group(3)), Long.parseLong(match.group(4))};
            }
        }
        if (!done || !banner || printed == null) throw new IOException("Original completion, matching version banner or final-contig statistics are missing");
        long[] observed = {0, 0, Long.MAX_VALUE, 0};
        var scan = MegaHitSequences.scan(List.of(fasta), (name, comment, seq, fastq) -> {
            if (fastq || seq.isEmpty() || seq.length() < min) throw new IOException("Invalid original final FASTA record: " + name);
            observed[0]++;
            observed[1] = Math.addExact(observed[1], seq.length());
            observed[2] = Math.min(observed[2], seq.length());
            observed[3] = Math.max(observed[3], seq.length());
        });
        if (scan.records() == 0) observed[2] = 0;
        if (scan.truncatedQuality() || !Arrays.equals(printed, observed))
            throw new IOException("Final FASTA does not match original count, bases or length extrema");
        if (observed[0] == 0) warnings.add("Original MEGAHIT completed with zero contigs meeting the requested output length. Inspect the read coverage, original k list, and minimum contig length.");
        return Map.of("contigs", observed[0], "bases", observed[1], "shortest", observed[2], "longest", observed[3]);
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.PosixFilePermissions;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Run both pinned upstream programs on a private, fixed-name FASTQ. */
final class LongReadQcRuntime {
    private LongReadQcRuntime() {}

    private static final Map<String,String> PORECHOP = Map.ofEntries(
            Map.entry("porechop-runner.py", "3c4dfcab03f23b9fb28c403ef47b6fadae464124c41fcc49e5c164e313c9ff7e"),
            Map.entry("porechop/__init__.py", "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"),
            Map.entry("porechop/adapters.py", "2797d2e21904777da7b33df23cb6dc62622cb0058c891bf04186ad35b8fab5ae"),
            Map.entry("porechop/cpp_function_wrappers.py", "80d34307ebc9890b761b709a827d65903a683de621d64809982f0d7e2f3651dd"),
            Map.entry("porechop/misc.py", "8cc8f2cb926fb3c1acedccec445b3082dcf42bea32b5b05389e77c4ae87dffdf"),
            Map.entry("porechop/nanopore_read.py", "f7b1992660368746a5a0a36d6c36a92acd4dc428d714f0a02c23bc50b4d2bad2"),
            Map.entry("porechop/porechop.py", "201083747252e2537fc2178843e5783a660f8425a950b4364d5c8d732ddd6576"),
            Map.entry("porechop/version.py", "aee2f3c9c3682e104dbd929d65c076de631bb7eaa8b7b3046d94e3ba7680b026"));
    private static final Map<String,String> HIFI = Map.ofEntries(
            Map.entry("DB/pacbio_vectors_db", "1abdff6547c146b2485a042dee2183b467da115a53def59265c1b4d25e09d60c"),
            Map.entry("DB/pacbio_vectors_db.ndb", "9da4854a9888c5f35be75a7b1dbfd6b410aa97fd2937071bca619c7200d98fc1"),
            Map.entry("DB/pacbio_vectors_db.nhr", "eb5f28ab7c5a66e6dec8594f6df85c37d495148762ac750ec89e0b809b46b922"),
            Map.entry("DB/pacbio_vectors_db.nin", "3c2dad7e4ebab2f52372dc96d17cf61714e7cd44f3325951ac2f2158657ea32d"),
            Map.entry("DB/pacbio_vectors_db.nog", "5e4534b0b0caf02033b0bdf90c7117419265f99587230b0c5ab47567bd32d94e"),
            Map.entry("DB/pacbio_vectors_db.nos", "53b1062d4cde85d013bf778ec97ab133c2cd2fdb5893cc8bee2ffb937691ef00"),
            Map.entry("DB/pacbio_vectors_db.not", "7b0a91667ad8d58a00256b3e213b31e2ba8604b9db04b58e6fe5c8f1e693acfc"),
            Map.entry("DB/pacbio_vectors_db.nsq", "48e655920b148955596254a4f676a43f10697c54e3eeee4b63b71bb9cb4a5cb4"),
            Map.entry("DB/pacbio_vectors_db.ntf", "65708ee8b88788b03256fcb4c909a5c5d78f9b8d8ca0c24b5358246bcae0295b"),
            Map.entry("DB/pacbio_vectors_db.nto", "0db201e8371010e5cd3b719cf6c131cea86e18ef7c5bdd394e23b352b8e54f9e"),
            Map.entry("hifiadapterfilt.sh", "c1b9ce009a4a5114f4a84a51d98712130584ea4580d5dc26ed1cba439609eb67"));

    private static Path required(Map<String,String> opts, String key) throws IOException {
        if (!opts.containsKey(key))
            throw new VariantScoreAnalysis.Unavailable("Supply --" + key + " with the program path");
        Path p = Path.of(opts.get(key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p) || (!key.equals("script") && !Files.isExecutable(p)))
            throw new VariantScoreAnalysis.Unavailable("Check the file and permissions for --" + key + " " + p);
        return p.toRealPath();
    }

    private static void source(Path dir, Map<String,String> expected) throws IOException {
        for (var entry : expected.entrySet()) {
            Path p = dir.resolve(entry.getKey());
            if (!Files.isRegularFile(p))
                throw new VariantScoreAnalysis.Unavailable("Restore the release file " + p);
            if (!FollowupSupport.hash(p).equals(entry.getValue()))
                throw new IOException("Release hash mismatch for " + p + ". Restore an unmodified checkout");
        }
    }

    static boolean porechop(Path dir, Map<String,String> options, int seconds, long reads,
                         Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path exe = required(options, "executable");
        Path src = exe.getParent();
        if (!exe.getFileName().toString().equals("porechop-runner.py"))
            throw new IOException("Use the built v0.2.4 source checkout's porechop-runner.py");
        source(src, PORECHOP);
        Path library = src.resolve("porechop/cpp_functions.so");
        if (!Files.isRegularFile(library))
            throw new VariantScoreAnalysis.Unavailable("Run make in the v0.2.4 source directory to build " + library);
        var lib = AnalysisFileSupport.Pin.read(library);
        manifest.put("porechop_sources", PORECHOP);
        manifest.put("cpp_functions_sha256", lib.sha256());
        var version = dir.getParent().resolve("version.log");
        Map<String,String> env = Map.of("PYTHONDONTWRITEBYTECODE", "1");
        execute(List.of(exe.toString(), "--version"), env, dir, version, Math.min(seconds, 60), true);
        if (!Files.readString(version).lines().anyMatch(s -> s.strip().equals("0.2.4")))
            throw new IOException("Expected Porechop 0.2.4. Inspect version.log");
        Path log = dir.getParent().resolve("conversion.log");
        execute(List.of(exe.toString(), "-i", "reads.fastq", "-o", "trimmed.fastq",
                "--format", "fastq", "-t", "1"), env, dir, log, seconds, false);
        boolean end = false, loaded = false, unchanged = false;
        try (var reader = Files.newBufferedReader(log)) {
            for (String s; (s = reader.readLine()) != null;) {
                var m = LOADED.matcher(s);
                if (m.find()) loaded = Long.parseLong(m.group(1).replace(",", "")) == reads;
                if (s.contains("No adapters found")) {
                    unchanged = true;
                    warnings.add("WARNING. Porechop found no adapters. Check conversion.log and the input source.");
                }
                if (s.startsWith("Saved result to ")) end = true;
            }
        }
        if (!end || !loaded || !Files.isRegularFile(dir.resolve("trimmed.fastq")))
            throw new IOException("Incomplete Porechop output or input count mismatch. Inspect conversion.log");
        source(src, PORECHOP);
        verify(lib);
        return unchanged;
    }

    private static final Pattern LOADED = Pattern.compile("([0-9,]+) reads loaded");

    static void hifi(Path dir, Map<String,String> options, int seconds, Map<String,Object> manifest) throws Exception {
        Path script = required(options, "script"), blast = required(options, "blastn");
        if (!script.getFileName().toString().equals("hifiadapterfilt.sh"))
            throw new IOException("Choose the hifiadapterfilt.sh file from HiFiAdapterFilt v3.0.0");
        if (!Files.isExecutable(Path.of("/bin/bash")) || !dir.getFileSystem().supportedFileAttributeViews().contains("posix"))
            throw new VariantScoreAnalysis.Unavailable("Use Linux with Bash, GNU sed, awk and gzip");
        for (String program : List.of("sed", "grep", "awk", "sort", "cat", "zcat", "gzip", "cut", "rm",
                "date", "dirname", "paste", "ls", "tr", "wc", "touch")) {
            if (!Files.isExecutable(Path.of("/usr/bin", program)) && !Files.isExecutable(Path.of("/bin", program)))
                throw new VariantScoreAnalysis.Unavailable("Install " + program + " on the Linux host");
        }
        Path sed = dir.getParent().resolve("sed-version.log");
        execute(List.of("/bin/sed", "--version"), Map.of("LC_ALL", "C"), dir, sed, Math.min(30, seconds), true);
        if (!Files.readString(sed).contains("GNU sed"))
            throw new VariantScoreAnalysis.Unavailable("Use GNU sed for the upstream FASTQ conversion");
        Path src = script.getParent();
        source(src, HIFI);
        var program = AnalysisFileSupport.Pin.read(blast);
        manifest.put("hifi_sources", HIFI);
        manifest.put("blastn_sha256", program.sha256());
        // This release discovers its DB through PATH. Use fixed relative paths even in folders with spaces.
        Path db = Files.createDirectories(dir.resolve("HiFiAdapterFilt/DB"));
        for (String item : HIFI.keySet()) {
            Path destination = item.startsWith("DB/") ? db.resolve(Path.of(item).getFileName()) : dir.resolve(item);
            Files.copy(src.resolve(item), destination);
            if (!FollowupSupport.hash(destination).equals(HIFI.get(item))) throw new IOException("Staging mismatch for " + item);
        }
        Path version = dir.getParent().resolve("version.log");
        execute(List.of("/bin/bash", "hifiadapterfilt.sh", "-v"), Map.of(), dir, version, Math.min(30, seconds), true);
        if (!Files.readString(version).strip().equals("3.0.1"))
            throw new IOException("Expected the v3.0.0 release's 3.0.1 banner. Inspect version.log");
        Path blastVersion = dir.getParent().resolve("blast-version.log");
        execute(List.of(blast.toString(), "-version"), Map.of(), dir, blastVersion, Math.min(30, seconds), true);
        if (!Files.readString(blastVersion).startsWith("blastn: "))
            throw new IOException("Expected NCBI blastn. Inspect blast-version.log");

        // Record the actual exit code. Upstream's background job can fail while the script reports success.
        Path witness = Files.createDirectory(dir.resolve("checked")).resolve("blastn");
        Files.writeString(witness, """
                #!/bin/sh
                "$OMICS_QC_BLASTN" "$@"
                rc=$?
                printf '%s\\n' "$rc" >> blast.exit
                exit "$rc"
                """);
        Files.setPosixFilePermissions(witness, PosixFilePermissions.fromString("r-x------"));
        if (!Files.isExecutable(witness))
            throw new VariantScoreAnalysis.Unavailable("Use a working volume that permits running the exit-status check");
        Map<String,String> env = Map.of("OMICS_QC_BLASTN", blast.toString(),
                "PATH", "./checked:./HiFiAdapterFilt/DB:/usr/bin:/bin", "LC_ALL", "C");
        Path log = dir.getParent().resolve("conversion.log");
        execute(List.of("/bin/bash", "hifiadapterfilt.sh", "-p", "reads", "-t", "1", "-o", "."),
                env, dir, log, seconds, false);
        Path exit = dir.resolve("blast.exit");
        if (!Files.isRegularFile(exit) || !Files.readAllLines(exit).equals(List.of("0")))
            throw new IOException("No successful blastn exit recorded. Check conversion.log, permissions and the database");
        try (var lines = Files.lines(log)) {
            if (lines.anyMatch(s -> s.contains("command not found") || s.contains("No such file")
                    || s.contains("Permission denied") || s.contains("Error:") || s.contains("error:")))
                throw new IOException("Upstream command failed. Inspect conversion.log");
        }
        for (String suffix : List.of("stats", "blocklist", "contaminant.blastout", "filt.fastq.gz"))
            if (!Files.isRegularFile(dir.resolve("reads." + suffix)))
                throw new IOException("Missing reads." + suffix + ". Inspect conversion.log");
        source(src, HIFI);
        verify(program);
    }

    private static void verify(AnalysisFileSupport.Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Runtime changed during analysis");
    }

    private static void execute(List<String> cmd, Map<String,String> env, Path dir, Path log,
                                int seconds, boolean prerequisite) throws Exception {
        var builder = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().putAll(env);
        Process p;
        try {
            p = builder.start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot execute " + cmd.get(0) + ". Check installation and permissions");
        }
        try {
            p.getOutputStream().close();
            if (!p.waitFor(seconds, TimeUnit.SECONDS))
                throw new IOException("Timeout. Check " + log.getFileName() + " and --timeout");
            if (p.exitValue() != 0) {
                String msg = "Exit " + p.exitValue() + ". Inspect " + log.getFileName();
                if (prerequisite) throw new VariantScoreAnalysis.Unavailable("Cannot run prerequisite. " + msg);
                throw new IOException(msg);
            }
        } finally {
            if (p.isAlive()) {
                OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();
            }
        }
    }
}

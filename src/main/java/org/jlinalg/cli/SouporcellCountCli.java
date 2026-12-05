/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Original VarTrix coverage counting at supplied sites in a barcode-tagged alignment. */
final class SouporcellCountCli {
    static final String SHA = "a1e4f5e1dc5937d0b09bfcdcac3970d76a13f9e6beac5fdf10c78f1d6e517417";
    private static final String INSTALL = "Install original VarTrix 1.1.22 for Linux x86-64 as documented in "
            + "docs/literature/souporcell/COUNT.md and select it with --executable.";
    private static final String HELP = """
            souporcell count --bam ALIGNMENTS.bam --vcf SITES.vcf[.gz] --fasta REFERENCE.fa
              --barcodes CELLS.tsv[.gz] --out NEW [--mapq 30] [--umi true|false] [--threads 1]
              [--timeout-seconds 86400] [--executable VARTRIX]
            Supply a coordinate-sorted indexed BAM, its matching uncompressed FASTA with .fai,
            and unique CB barcodes in matrix order. Default UMI coverage uses UB tags.
            Results include paired ref.mtx and alt.mtx, barcodes.tsv and VarTrix display labels.
            Missing inputs/runtime return 3. Invalid inputs/upstream failures return 2.
            """;

    private SouporcellCountCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("bam", "vcf", "fasta", "barcodes", "out", "mapq",
                    "umi", "threads", "timeout-seconds", "executable"));
            int[] exit = {2};
            boolean[] interrupted = {false};
            FollowupSupport.externalTransaction(opts, "souporcell-count", (dest, manifest) -> {
                var warnings = new ArrayList<String>();
                Path pending = Files.createDirectory(dest.resolve(".work"));
                try {
                    count(opts, dest, pending, manifest, warnings);
                    exit[0] = 0;
                } catch (NoSuchFileException | AccessDeniedException | Unavailable failure) {
                    warnings.add("SKIP3. " + failure.getMessage());
                    exit[0] = 3;
                } catch (InterruptedException failure) {
                    interrupted[0] = true;
                    warnings.add("FAIL2. VarTrix was interrupted. Inspect vartrix.log and retry in a new output directory.");
                } catch (IOException | IllegalArgumentException failure) {
                    warnings.add("FAIL2. " + failure.getMessage()
                            + " Check that the BAM, index, barcodes, sites and reference match, inspect vartrix.log, "
                            + "and retry in a new directory.");
                } finally {
                    PredictDbTraining.remove(pending);
                }
                manifest.put("analysis_status", exit[0] == 3 ? "skipped" : exit[0] == 2 ? "failed"
                        : warnings.isEmpty() ? "completed" : "completed-with-warnings");
                if (!warnings.isEmpty()) {
                    Files.write(dest.resolve("WARNINGS.md"), warnings);
                    warnings.forEach(err::println);
                }
            });
            if (interrupted[0]) Thread.currentThread().interrupt();
            return exit[0];
        } catch (Exception failure) {
            err.println("SOUPORCELL COUNT FAIL2. " + failure.getMessage()
                    + " Check --help and select a new writable output directory.");
            return 2;
        }
    }

    private static void count(Map<String,String> opts, Path dest, Path pending,
                              Map<String,Object> manifest, List<String> warnings) throws IOException, InterruptedException {
        Path bam = input(opts, "bam"), fasta = input(opts, "fasta"), sites = input(opts, "vcf"), cells = input(opts, "barcodes");
        Path bai = bamIndex(bam), fai = readable(Path.of(fasta + ".fai"), "FASTA index");
        int mapq = FollowupSupport.integer(opts, "mapq", 30, 0, 255);
        int threads = FollowupSupport.integer(opts, "threads", 1, 1, Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        boolean umi = FollowupSupport.bool(opts, "umi", true);
        String defaultExe = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "vartrix", "1.1.22", "bin", "vartrix").toString();
        Path exe = Path.of(opts.getOrDefault("executable", System.getenv().getOrDefault("VARTRIX", defaultExe))).toAbsolutePath();
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe) || !SHA.equals(FollowupSupport.hash(exe))) {
            throw new Unavailable(INSTALL + " Expected executable SHA-256 " + SHA + ".");
        }
        if (fasta.toString().endsWith(".gz")) throw new IOException("Supply the matching uncompressed FASTA and .fai.");
        var ordered = SouporcellCountInputs.readBarcodes(cells);
        var inputs = Map.of("bam", bam, "bam_index", bai, "fasta", fasta, "fasta_index", fai, "vcf", sites, "barcodes", cells);
        var versions = new LinkedHashMap<Path,BasicFileAttributes>();
        var hashes = new TreeMap<String,String>();
        for (var item : inputs.entrySet()) {
            versions.put(item.getValue(), Files.readAttributes(item.getValue(), BasicFileAttributes.class));
            hashes.put(item.getKey(), FollowupSupport.hash(item.getValue()));
        }
        manifest.put("input_sha256", hashes);
        manifest.put("original", Map.of("software", "VarTrix", "version", "1.1.22", "binary_sha256", SHA,
                "source_commit", "7f640f2ab390c3cc85cba8f421db7f0759625341"));
        manifest.put("settings", Map.of("umi", umi, "mapq", mapq, "threads", threads, "scoring_method", "coverage",
                "timeout_seconds", timeout));
        Path results = Files.createDirectory(pending.resolve("counts"));
        var command = new ArrayList<>(List.of(exe.toString(), "--bam", bam.toString(), "--fasta", fasta.toString(),
                "--vcf", sites.toString(), "--cell-barcodes", cells.toString(), "--scoring-method", "coverage",
                "--mapq", Integer.toString(mapq), "--threads", Integer.toString(threads),
                "--ref-matrix", "ref.mtx", "--out-matrix", "alt.mtx", "--out-barcodes", "barcodes.tsv",
                "--out-variants", "variants.tsv"));
        if (umi) command.add("--umi");
        Path log = dest.resolve("vartrix.log");
        Process process;
        try {
            process = new ProcessBuilder(command).directory(results.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException failure) {
            throw new Unavailable(INSTALL + " " + failure.getMessage());
        }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("VarTrix exceeded --timeout-seconds.");
            if (process.exitValue() != 0) throw new IOException("VarTrix exited " + process.exitValue() + ".");
        } finally {
            if (process.isAlive()) { process.destroyForcibly(); process.waitFor(); }
        }
        var counts = SouporcellCountInputs.inspect(results.resolve("ref.mtx"), results.resolve("alt.mtx"), results.resolve("barcodes.tsv"));
        if (!ordered.equals(counts.barcodes())) throw new IOException("VarTrix barcode order differs from the supplied whitelist.");
        verifyVariants(sites, results.resolve("variants.tsv"), counts.shape().loci());
        for (var input : versions.entrySet()) {
            var before = input.getValue();
            var after = Files.readAttributes(input.getKey(), BasicFileAttributes.class);
            if (before.size() != after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime())
                    || !Objects.equals(before.fileKey(), after.fileKey())) {
                throw new IOException("An input changed during counting. Restore a stable copy: " + input.getKey());
            }
        }
        if (!counts.positiveRef() || !counts.positiveAlt()) {
            String missing = counts.positiveRef() ? "alternate" : counts.positiveAlt() ? "reference" : "reference or alternate";
            warnings.add("WARNING. No " + missing + " coverage was detected. Inspect CB/UB tags, whitelist, mapping quality "
                    + "and site coverage. Donor clustering requires informative alleles.");
        }
        manifest.put("dimensions", Map.of("loci", counts.shape().loci(), "cells", counts.shape().cells(), "paired_entries", counts.shape().entries()));
        Files.move(results, dest.resolve("results"));
    }

    static void verifyVariants(Path sites, Path labels, int expected) throws IOException {
        try (var vcf = FollowupSupport.textReader(sites); var display = Files.newBufferedReader(labels)) {
            long count = 0;
            for (String line; (line = vcf.readLine()) != null;) {
                if (line.isEmpty() || line.startsWith("#")) continue;
                String[] fields = line.split("\t", 3);
                if (fields.length < 3) throw new IOException("Malformed VCF record.");
                long position = Long.parseLong(fields[1]);
                if (position < 1 || !(fields[0] + "_" + (position - 1)).equals(display.readLine())) {
                    throw new IOException("VarTrix labels differ from original VCF chromosome and one-based position.");
                }
                count++;
            }
            if (count != expected || display.readLine() != null) throw new IOException("VCF or label row count differs from the matrix.");
        }
    }

    private static Path input(Map<String,String> options, String key) throws IOException {
        return readable(Path.of(FollowupSupport.required(options, key)), "--" + key);
    }

    private static Path readable(Path path, String name) throws IOException {
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new Unavailable("Restore the readable " + name + " at " + path);
        // Retain the user's path to allow conventionally named adjacent indexes on symlinks.
        return path.toAbsolutePath().normalize();
    }

    private static Path bamIndex(Path bam) throws IOException {
        String name = bam.toString();
        if (!name.toLowerCase(Locale.ROOT).endsWith(".bam")) throw new IOException("Supply a coordinate-sorted BAM (.bam).");
        for (Path candidate : List.of(Path.of(name + ".bai"), Path.of(name.substring(0, name.length()-4) + ".bai"))) {
            if (Files.isRegularFile(candidate) && Files.isReadable(candidate)) return candidate;
        }
        throw new Unavailable("Restore a readable BAM index next to " + bam + " (.bam.bai or .bai).");
    }

    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }
}

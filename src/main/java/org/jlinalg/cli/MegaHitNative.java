/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.io.Writer;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Final-length filtering, merge order and summary conventions from the tagged MEGAHIT releases. */
final class MegaHitNative {
    private static final Set<String> PRODUCTS = Set.of("final.contigs.fa", "contig-stats.txt", "contig-stats.tsv",
            "read-stat.txt", "read-stats.tsv");

    private static final class Lengths {
        final TreeMap<Integer,Long> frequencies = new TreeMap<>();
        long count, bases;

        void add(int length) {
            frequencies.merge(length, 1L, Math::addExact);
            count = Math.incrementExact(count);
            bases = Math.addExact(bases, length);
        }

        int shortest() { return count == 0 ? 0 : frequencies.firstKey(); }
        int longest() { return count == 0 ? 0 : frequencies.lastKey(); }
        int n50() {
            long covered = 0;
            long half = bases / 2 + bases % 2;
            for (var bin : frequencies.descendingMap().entrySet()) {
                covered += Math.multiplyExact((long)bin.getKey(), bin.getValue());
                if (covered >= half) return bin.getKey();
            }
            return 0;
        }

        int reportedMean(boolean old) {
            if (count == 0) return 0;
            // The older histogram divides a double sum; 1.2.9 performs integer division before rounding.
            return old ? (int)((double)bases / count + 0.5) : (int)(bases / count);
        }
    }

    private static List<Path> stages(Path intermediates, int finalK) throws IOException {
        var paths = new ArrayList<Path>();
        try (var files = Files.list(intermediates)) {
            files.filter(p -> !p.getFileName().toString().startsWith(".") && p.getFileName().toString().endsWith(".final.contigs.fa"))
                    .sorted(Comparator.comparing(p -> p.getFileName().toString())).forEach(paths::add);
        }
        // The shell glob for local/finalized parts is sorted lexically, then the final iteration is appended.
        paths.add(intermediates.resolve("k" + finalK + ".contigs.fa"));
        return paths;
    }

    private static Path input(Path path, Map<String,String> hashes) throws IOException {
        Path absolute = path.toAbsolutePath().normalize();
        if (!Files.exists(absolute)) throw new NoSuchFileException(absolute.toString());
        if (!Files.isRegularFile(absolute)) throw new IOException("Expected a regular sequence input: " + absolute);
        if (!hashes.containsKey(absolute.toString())) hashes.put(absolute.toString(), FollowupSupport.hash(absolute));
        return absolute;
    }

    private static String cString(String value) {
        int zero = value.indexOf('\0');
        return zero < 0 ? value : value.substring(0, zero);
    }

    private static void readSummary(Path dir, Lengths stats) throws IOException {
        String mean = stats.count == 0 ? "-nan" : new BigDecimal((double)stats.bases / stats.count)
                .setScale(6, RoundingMode.HALF_EVEN).toPlainString();
        int min = stats.count == 0 ? 999999999 : Math.min(999999999, stats.shortest());
        Files.writeString(dir.resolve("read-stat.txt"), "number reads: " + stats.count + "\ntotal size: " + stats.bases
                + "\nlongest: " + stats.longest() + "\nshortest: " + min + "\navg: " + mean + "\n");
        Files.writeString(dir.resolve("read-stats.tsv"), "count\ttotal_bases\tlongest\tshortest\tmean_length\n"
                + stats.count + "\t" + stats.bases + "\t" + stats.longest() + "\t" + min + "\t" + mean + "\n");
    }

    private static void contigSummary(Path dir, Lengths stats, boolean old) throws IOException {
        int mean = stats.reportedMean(old), n50 = stats.n50();
        Files.writeString(dir.resolve("contig-stats.txt"), stats.count + " contigs, total " + stats.bases
                + " bp, min " + stats.shortest() + " bp, max " + stats.longest() + " bp, avg " + mean + " bp, N50 " + n50 + " bp\n");
        Files.writeString(dir.resolve("contig-stats.tsv"), "contigs\ttotal_bases\tshortest\tlongest\tmean_length\tn50\n"
                + stats.count + "\t" + stats.bases + "\t" + stats.shortest() + "\t" + stats.longest() + "\t" + mean + "\t" + n50 + "\n");
    }

    private static void calculate(String op, Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                  Map<String,String> hashes, List<String> warnings) throws IOException {
        String release = opts.getOrDefault("release", "1.2.9");
        if (!Set.of("1.1.4", "1.2.9").contains(release)) throw new IOException("Select release 1.1.4 or 1.2.9");
        boolean old = release.equals("1.1.4");
        boolean reading = op.equals("read-stat");
        int threshold = FollowupSupport.integer(opts, "min-contig-len", 200, 0, Integer.MAX_VALUE);
        var files = new ArrayList<Path>();
        Path intermediates = null;
        int finalK = 0;
        if (op.equals("finalize")) {
            intermediates = Path.of(FollowupSupport.required(opts, "intermediates")).toAbsolutePath().normalize();
            FollowupSupport.required(opts, "final-k");
            finalK = FollowupSupport.integer(opts, "final-k", 0, 1, Integer.MAX_VALUE);
            for (Path file : stages(intermediates, finalK)) files.add(input(file, hashes));
        } else {
            Path list = input(Path.of(FollowupSupport.required(opts, "inputs")), hashes);
            for (String item : Files.readAllLines(list))
                if (!item.isBlank()) files.add(input(list.getParent().resolve(item.strip()), hashes));
            if (files.isEmpty()) throw new IOException("The input file list is empty");
        }

        var lengths = new Lengths();
        MegaHitSequences.Scan result;
        try (Writer fasta = reading ? Writer.nullWriter() :
                Files.newBufferedWriter(dir.resolve("final.contigs.fa"), StandardCharsets.ISO_8859_1)) {
            result = MegaHitSequences.scan(files, (name, comment, sequence, fastq) -> {
                int length = sequence.length();
                if (reading || length >= threshold) {
                    lengths.add(length);
                    if (!reading) {
                        fasta.write('>'); fasta.write(cString(name)); fasta.write(' ');
                        fasta.write(comment == null ? "(null)" : cString(comment)); fasta.write('\n');
                        fasta.write(cString(sequence)); fasta.write('\n');
                    }
                }
            });
        }
        for (var e : hashes.entrySet())
            if (!e.getValue().equals(FollowupSupport.hash(Path.of(e.getKey())))) throw new IOException("Input changed: " + e.getKey());
        if (intermediates != null && !files.equals(stages(intermediates, finalK)))
            throw new IOException("The set of intermediate contigs changed during finalization");

        if (result.truncatedQuality())
            warnings.add("FASTQ quality was truncated or had the wrong length. The historical utility stops at that record. Results cover the complete prefix only. Repair the source file and rerun before using these totals.");
        if (reading) readSummary(dir, lengths);
        else contigSummary(dir, lengths, old);
        if (lengths.count == 0) warnings.add(reading ?
                "No complete reads were counted. The historical shortest-length sentinel and undefined mean are retained. Check the input sequences." :
                "No contigs passed the length cutoff. Check the inputs and minimum contig length before interpreting the empty FASTA.");
        if (!reading && result.missingComments() > 0)
            warnings.add("At least one header lacked a comment. The original filter prints the preceding comment buffer or (null). Check the source headers before interpreting the text after the identifier.");
        manifest.put("release", release);
        manifest.put("ordered_sequence_inputs", files.stream().map(Path::toString).toList());
        manifest.put("summary", Map.of("input_records", result.records(), "retained_records", lengths.count, "retained_bases", lengths.bases));
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        String op = args[0];
        try {
            Set<String> allowed = switch (op) {
                case "read-stat" -> Set.of("release", "inputs", "out");
                case "filter-contigs" -> Set.of("release", "inputs", "min-contig-len", "out");
                case "finalize" -> Set.of("release", "intermediates", "final-k", "min-contig-len", "out");
                default -> throw new IllegalArgumentException("Unknown native MEGAHIT operation " + op);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            int[] exit = {0};
            FollowupSupport.transaction(opts, "megahit-" + op, (dir, manifest) -> {
                var hashes = new LinkedHashMap<String,String>();
                var warnings = new ArrayList<String>();
                try {
                    calculate(op, opts, dir, manifest, hashes, warnings);
                } catch (NoSuchFileException missing) {
                    exit[0] = 3;
                    warnings.add("SKIP3. Restore missing input " + missing.getMessage() + " and retry in a new directory.");
                } catch (IOException | RuntimeException invalid) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + invalid.getMessage() + ". Check the input files and options, then rerun in a new directory.");
                }
                if (exit[0] != 0) for (String product : PRODUCTS) Files.deleteIfExists(dir.resolve(product));
                if (!warnings.isEmpty()) {
                    String message = String.join("\n\n", warnings);
                    Files.writeString(dir.resolve("WARNINGS.md"), "# MEGAHIT analysis warnings\n\n" + message + "\n");
                    err.println(message);
                }
                String status = exit[0] == 0 ? (warnings.isEmpty() ? "completed" : "completed-with-warnings") :
                        (exit[0] == 3 ? "skipped" : "failed");
                manifest.put("input_sha256", hashes);
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                Files.writeString(dir.resolve("analysis-status.json"), new Gson().toJson(Map.of("status",status,"exit_code",exit[0])) + "\n");
            });
            if (exit[0] == 0) out.println("Wrote MEGAHIT " + op + " results to " + opts.get("out"));
            return exit[0];
        } catch (Exception bad) {
            err.println("FAIL2. " + bad.getMessage() + ". See megahit --help.");
            return 2;
        }
    }

    private MegaHitNative() {}
}

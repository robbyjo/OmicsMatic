/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Version-specific execution, sample checks and per-file completion checks for prepared sketches. */
final class SylphRuntime {
    private SylphRuntime() {}
    private static final String RELEASE = "sylph 0.6.1";
    private static final Pattern COUNT = Pattern.compile("(.+) has ([0-9]+) genomes passing profiling threshold\\.");
    private static final String PREFIX = "[sylph::contain] ";

    static long run(Map<String,String> opts, Map<Path,String> inputs, Path dir,
                    Map<String,Object> manifest, List<String> warnings) throws Exception {
        int threads = integer(opts, "threads", 1, 1, 1024);
        int timeout = integer(opts, "timeout", 86400, 1, Integer.MAX_VALUE);
        Path db = SylphCli.input(inputs, Path.of(required(opts, "database")));
        Path sheet = SylphCli.input(inputs, Path.of(required(opts, "samples")));
        if (!db.toString().endsWith(".syldb")) throw new IOException("Use a .syldb database");
        var samples = readSheet(sheet, inputs);
        Path binary = SylphCli.input(inputs, Path.of(required(opts, "sylph")));
        if (!Files.isExecutable(binary)) throw new AccessDeniedException("Enable execution of " + binary);
        if (!System.getProperty("os.name").equals("Linux"))
            throw new NoSuchFileException("Use a Linux installation of " + RELEASE);
        for (var e : samples.entrySet()) verifyName(e.getKey(), e.getValue());
        Path version = dir.resolve("version.txt");
        Path log = dir.resolve("sylph.log");
        run(List.of(binary.toString(), "--version"), dir, version, log, Math.min(timeout, 30));
        if (!Files.readString(version).strip().equals(RELEASE))
            throw new NoSuchFileException("Install " + RELEASE + " and point --sylph to that executable");
        Path list = dir.resolve("sketches.txt");
        try (var writer = Files.newBufferedWriter(list)) {
            for (Path file : samples.keySet()) writer.write(file + "\n");
        }
        Path raw = dir.resolve("profile.tsv");
        run(List.of(binary.toString(), "profile", "-t", String.valueOf(threads),
                db.toString(), "--list", list.toString()), dir, raw, log, timeout);
        var expected = counts(log, samples);
        long rows = SylphProfiles.validate(raw, expected, dir);
        long empty = expected.values().stream().filter(n -> n == 0).count();
        if (empty > 0) warnings.add("WARNING. " + empty + " samples have no reported genomes. See samples.tsv.");
        try (var lines = Files.lines(log)) {
            if (lines.anyMatch(line -> line.contains(" WARN ")))
                warnings.add("WARNING. The original program emitted warnings. Inspect sylph.log before using results.");
        }
        manifest.put("runtime", RELEASE);
        manifest.put("threads", threads);
        manifest.put("samples", samples.size());
        manifest.put("samples_without_matches", empty);
        manifest.put("units", "taxonomic and sequence percentages relative to the matched catalog");
        return rows;
    }

    private static Map<Path,String> readSheet(Path sheet, Map<Path,String> inputs) throws IOException {
        var samples = new LinkedHashMap<Path,String>();
        var labels = new HashSet<String>();
        try (var reader = Files.newBufferedReader(sheet)) {
            if (!"sample_file\tsketch".equals(reader.readLine()))
                throw new IOException("Expected tab-separated sample_file and sketch columns");
            String line;
            int index = 1;
            while ((line = reader.readLine()) != null) {
                index++;
                String[] fields = line.split("\t", -1);
                if (fields.length != 2 || fields[0].isBlank() || fields[1].isBlank()
                        || fields[0].chars().anyMatch(Character::isISOControl))
                    throw new IOException("Invalid sample sheet row " + index);
                if (!labels.add(fields[0])) throw new IOException("Duplicate sample_file " + fields[0]);
                Path file = sheet.resolveSibling(fields[1]).normalize();
                if (!file.toString().endsWith(".sylsp") || file.toString().chars().anyMatch(Character::isISOControl))
                    throw new IOException("Expected a .sylsp path on row " + index);
                samples.put(SylphCli.input(inputs, file), fields[0]);
            }
        }
        if (samples.isEmpty()) throw new IOException("Supply at least one sample sketch");
        return samples;
    }

    // v0.6.1 SequencesSketchEncode stores a vector of (u64, u32), c, k, file_name and optional sample_name.
    // Check the embedded identity even when a sample has no output or two samples have the same hit count.
    private static void verifyName(Path file, String declared) throws IOException {
        try (var f = new RandomAccessFile(file.toFile(), "r")) {
            long n = Long.reverseBytes(f.readLong());
            if (n < 0 || n > (f.length() - 24) / 12) throw new IOException("Invalid sketch length for " + file);
            f.seek(24 + 12 * n);
            String label = string(f);
            int present = f.readUnsignedByte();
            if (present == 1) label = string(f);
            if (present > 1 || f.length() - f.getFilePointer() != 9)
                throw new IOException("Invalid 0.6.1 sketch layout for " + file);
            if (!declared.equals(label)) throw new IOException("sample_file disagrees with the label in " + file);
        } catch (EOFException e) {
            throw new IOException("Truncated sketch " + file, e);
        }
    }

    private static String string(RandomAccessFile f) throws IOException {
        long n = Long.reverseBytes(f.readLong());
        if (n < 0 || n > f.length() - f.getFilePointer() || n > 1_048_576)
            throw new IOException("Invalid sketch label length");
        byte[] bytes = new byte[(int)n];
        f.readFully(bytes);
        return StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(bytes)).toString();
    }

    private static Map<String,Integer> counts(Path log, Map<Path,String> samples) throws IOException {
        var hits = new HashMap<String,Integer>();
        var finished = new HashSet<String>();
        boolean done = false;
        try (var reader = Files.newBufferedReader(log)) {
            String line;
            while ((line = reader.readLine()) != null) {
                int i = line.indexOf(PREFIX);
                if (i < 0) continue;
                String body = line.substring(i + PREFIX.length()).stripTrailing();
                Matcher m = COUNT.matcher(body);
                if (m.matches()) {
                    if (hits.putIfAbsent(m.group(1), Integer.valueOf(m.group(2))) != null)
                        throw new IOException("Duplicate result count in the sylph log");
                } else if (body.startsWith("Finished sample ") && body.endsWith(".")) {
                    String key = body.substring("Finished sample ".length(), body.length() - 1);
                    if (!finished.add(key)) throw new IOException("Repeated completion in the sylph log");
                } else if (body.equals("sylph finished.")) done = true;
            }
        }
        if (!done || hits.size() != samples.size() || !finished.equals(hits.keySet()))
            throw new IOException("Incomplete sample records in the sylph log");
        var expected = new LinkedHashMap<String,Integer>();
        for (var entry : samples.entrySet()) {
            Integer count = hits.get(entry.getKey().toString());
            if (count == null) throw new IOException("Missing completion for " + entry.getKey());
            expected.put(entry.getValue(), count);
        }
        return expected;
    }

    private static void run(List<String> cmd, Path dir, Path stdout, Path log, int timeout) throws Exception {
        var builder = new ProcessBuilder(cmd).directory(dir.toFile())
                .redirectOutput(stdout.toFile()).redirectError(log.toFile());
        builder.environment().remove("RUST_LOG");
        Process process;
        try {
            process = builder.start();
        } catch (IOException e) {
            throw new NoSuchFileException("Cannot launch " + RELEASE + ". Check executable access and dependencies");
        }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("sylph timed out. Check capacity and increase --timeout if needed");
            if (process.exitValue() != 0) {
                String first;
                try (var lines = Files.lines(log)) {
                    first = lines.filter(line -> !line.isBlank() && !line.contains(" INFO "))
                            .findFirst().orElse("Inspect the database and sketches with sylph 0.6.1");
                }
                String cause = first.substring(0, Math.min(first.length(), 500));
                if (first.contains("error while loading shared libraries"))
                    throw new NoSuchFileException("Install the missing runtime libraries. " + cause);
                throw new IOException("sylph exited with code " + process.exitValue() + ". " + cause);
            }
        } finally {
            if (process.isAlive()) {
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }
}

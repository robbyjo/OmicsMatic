/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayDeque;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.concurrent.TimeUnit;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Pinned analysis inputs, quoted TSV fields, and external process diagnostics. */
final class AnalysisFileSupport {
    private AnalysisFileSupport() {}

    record Pin(Path path, BasicFileAttributes initial, String sha256) {
        static Pin read(Path p) throws IOException {
            if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Restore the required local file " + p);
            var a = Files.readAttributes(p, BasicFileAttributes.class);
            if (a.size() == 0) throw new IOException("Empty file: " + p);
            var pin = new Pin(p, a, FollowupSupport.hash(p));
            pin.check();
            return pin;
        }
        void check() throws IOException {
            var b = Files.readAttributes(path, BasicFileAttributes.class);
            if (b.size() != initial.size() || !b.lastModifiedTime().equals(initial.lastModifiedTime())
                    || !Objects.equals(b.fileKey(), initial.fileKey())) throw new IOException("Input changed during analysis: " + path);
        }
    }

    static Pin input(Map<String,String> opts, String name) throws IOException {
        return Pin.read(Path.of(FollowupSupport.required(opts, name)).toAbsolutePath().normalize());
    }

    static CSVParser open(Path file, String... required) throws IOException {
        return open(file, CSVFormat.TDF, required);
    }

    static CSVParser open(Path file, CSVFormat format, String... required) throws IOException {
        CSVParser table = format.builder().setHeader().setSkipHeaderRecord(true).get()
                .parse(FollowupSupport.textReader(file));
        List<String> header = table.getHeaderNames();
        if (header.contains("") || new HashSet<>(header).size() != header.size()
                || !header.containsAll(List.of(required))) {
            table.close();
            throw new IOException("Check " + file + " for unique column names including " + Arrays.toString(required));
        }
        return table;
    }

    static String field(CSVRecord row, String name) throws IOException {
        if (!row.isConsistent() || row.get(name).isBlank()) {
            throw new IOException("Missing " + name + " or inconsistent fields at row " + row.getRecordNumber());
        }
        return row.get(name);
    }

    static int positive(String value, String name) throws IOException {
        try {
            int n = Integer.parseInt(value);
            if (n > 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a positive integer for " + name + ", found " + value);
    }

    static double number(String value, String name) throws IOException {
        try {
            double n = Double.parseDouble(value);
            if (Double.isFinite(n)) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite " + name + ", found " + value);
    }

    static int process(List<String> cmd, Path log, Path cwd, int seconds) throws Exception {
        Process proc;
        try {
            proc = new ProcessBuilder(cmd).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start " + cmd.get(0) + ". Supply an installed executable");
        }
        try {
            proc.getOutputStream().close();
            if (!proc.waitFor(seconds, TimeUnit.SECONDS)) throw new IOException("Process exceeded the configured timeout; rerun with --timeout SECONDS");
            return proc.exitValue();
        } finally {
            if (proc.isAlive()) {
                OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);
                proc.destroyForcibly().waitFor();
            }
        }
    }

    static String diagnostic(Path log) throws IOException {
        var tail = new ArrayDeque<String>();
        try (var reader = Files.newBufferedReader(log)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                if (tail.size() == 4) tail.removeFirst();
                tail.addLast(line.substring(0, Math.min(300, line.length())));
            }
        }
        return String.join(" | ", tail);
    }
}

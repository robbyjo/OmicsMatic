/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import htsjdk.tribble.readers.TabixReader;
import static org.jlinalg.cli.NextflowFiles.*;

/** Lossless full decoded VCF transport; independent whole-contig tabix checks. */
final class WhatsHapTransport {
    private WhatsHapTransport() { }
    private static MessageDigest digest() {
        try { return MessageDigest.getInstance("SHA-256"); } catch (NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
    }
    static Pin decoded(Path input, Path newPlain, long maximum, Runnable check) throws IOException {
        var hash = digest(); long count = 0;
        try (var raw = new BufferedInputStream(Files.newInputStream(input))) {
            raw.mark(2); int first = raw.read(), second = raw.read(); raw.reset();
            try (InputStream data = first == 31 && second == 139 ? new RepeatGzip(raw, check) : raw;
                    OutputStream output = newPlain == null ? OutputStream.nullOutputStream() : Files.newOutputStream(newPlain, StandardOpenOption.CREATE_NEW)) {
                byte[] buffer = new byte[65536];
                for (int n; (n = data.read(buffer)) >= 0;) {
                    check.run(); count = Math.addExact(count, n);
                    if (count > maximum) throw new IOException("Complete decoded VCF exceeds declared capacity; no transport prefix admitted");
                    hash.update(buffer, 0, n); output.write(buffer, 0, n);
                }
            }
        }
        return new Pin(count, HexFormat.of().formatHex(hash.digest()));
    }
    private static final class Population {
        long count; final MessageDigest hash = digest();
        void add(String line) { count++; hash.update(line.getBytes(StandardCharsets.UTF_8)); hash.update((byte)'\n'); }
    }
    static void verifyIndex(Path bgzf, Path index, long maximumRows, int maximumContigs, int maximumLine, Runnable check) throws IOException {
        var sequential = new LinkedHashMap<String, Population>(); long rows = 0;
        try (var reader = new TabixReader(bgzf.toString(), index.toString())) {
            for (String line; (line = reader.readLine()) != null;) {
                check.run(); if (line.length() > maximumLine) throw new IOException("Whole indexed VCF record exceeds native capacity");
                if (line.startsWith("#")) continue;
                int tab = line.indexOf('\t'); if (tab < 1 || ++rows > maximumRows) throw new IOException("Whole indexed VCF row capacity/format differs");
                String contig = line.substring(0, tab); sequential.computeIfAbsent(contig, key -> new Population()).add(line);
                if (sequential.size() > maximumContigs) throw new IOException("Complete tabix contig population exceeds capacity");
            }
            if (!reader.getChromosomes().equals(sequential.keySet())) throw new IOException("Tabix index does not name the complete original populated contig set");
            for (var item : sequential.entrySet()) {
                check.run(); var observed = new Population(); var query = reader.query(item.getKey(), 0, Integer.MAX_VALUE);
                if (query != null) for (String line; (line = query.next()) != null;) {
                    check.run(); if (line.length() > maximumLine || observed.count >= maximumRows) throw new IOException("Complete tabix query capacity exceeded"); observed.add(line);
                }
                if (item.getValue().count != observed.count || !Arrays.equals(item.getValue().hash.digest(), observed.hash.digest()))
                    throw new IOException("Tabix query differs from the complete ordered original contig population");
            }
        } catch (RuntimeException bad) { throw new IOException("Complete original VCF/tabix index validation failed", bad); }
    }
}

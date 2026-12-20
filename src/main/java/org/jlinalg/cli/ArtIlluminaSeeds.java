/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.HexFormat;
import java.util.List;
import java.util.regex.Pattern;

/** The published P247 sim_seeds.txt table, in file order, with one-based replicates. */
final class ArtIlluminaSeeds {
    private ArtIlluminaSeeds() {}

    static final String SHA256 = "f8306e7e46922352f752e79f4b5d25b2b4d54ba489c684c4e5dfcd9348e06248";
    private static final int BYTES = 25_095;
    private static final int SAMPLES = 44, REPLICATES = 15;
    private static final Pattern ROW = Pattern.compile("((?:HG|NA)[0-9]{5})\\.([12])\t([0-3][0-9A-F]{7})");

    record Run(String sample, int hap, int replicate, String hex, int seed) {}

    static List<Run> read(Path seeds, String sample) throws IOException {
        if (!Files.isRegularFile(seeds)) throw new IOException("Supply the original P247 sim_seeds.txt.gz or plain table.");
        byte[] bytes;
        try (var input = new BufferedInputStream(Files.newInputStream(seeds))) {
            input.mark(2);
            boolean gzip = input.read() == 0x1f && input.read() == 0x8b;
            input.reset();
            try (InputStream decoded = gzip ? new RepeatGzip(input, () -> {}) : input) {
                // One byte past the expected end forces gzip trailer and physical EOF checks.
                bytes = decoded.readNBytes(BYTES + 1);
            }
        }
        try {
            if (bytes.length != BYTES || !SHA256.equals(HexFormat.of().formatHex(
                    MessageDigest.getInstance("SHA-256").digest(bytes)))) {
                throw new IOException("P247 seed table checksum mismatch. Restore the original sim_seeds.txt.gz "
                        + "or its exact decompressed bytes, including LF line endings.");
            }
        } catch (NoSuchAlgorithmException e) {
            throw new IOException("Cannot verify the P247 seed table. Check Java SHA-256 support.", e);
        }
        return parse(bytes, sample);
    }

    // Validate the entire table before returning a selection, including all other samples.
    static List<Run> parse(byte[] bytes, String sample) throws IOException {
        String[] lines = new String(bytes, StandardCharsets.US_ASCII).split("\n", -1);
        int count = SAMPLES * 2 * REPLICATES;
        if (!lines[0].equals("haplotype\tseed") || lines.length != count + 2 || !lines[count + 1].isEmpty())
            throw new IOException("Expected the P247 haplotype and seed header and 1,320 LF-terminated rows.");
        var runs = new ArrayList<Run>();
        var seen = new HashSet<String>();
        var withinHaplotype = new HashSet<String>();
        String current = null;
        for (int i = 0; i < count; i++) {
            var row = ROW.matcher(lines[i + 1]);
            int hap = (i / REPLICATES) % 2 + 1;
            int replicate = i % REPLICATES + 1;
            if (!row.matches() || Integer.parseInt(row.group(2)) != hap)
                throw new IOException("Invalid P247 haplotype or hexadecimal seed at line " + (i + 2) + ".");
            if (replicate == 1) {
                // HG02109 has a seed shared by its two haplotypes. Only within-haplotype repeats are invalid.
                withinHaplotype.clear();
                if (hap == 1) {
                    current = row.group(1);
                    if (!seen.add(current)) throw new IOException("Repeated P247 sample block at line " + (i + 2) + ".");
                }
            }
            if (!row.group(1).equals(current))
                throw new IOException("Unexpected P247 sample change at line " + (i + 2) + ".");
            String hex = row.group(3);
            if (!withinHaplotype.add(hex))
                throw new IOException("Repeated P247 seed within a haplotype at line " + (i + 2) + ".");
            if (sample == null || sample.equals(current))
                runs.add(new Run(current, hap, replicate, hex, Integer.parseInt(hex, 16)));
        }
        if (runs.isEmpty()) throw new IOException("Unknown P247 sample. Use an exact sample ID from sim_seeds.txt.");
        return List.copyOf(runs);
    }
}

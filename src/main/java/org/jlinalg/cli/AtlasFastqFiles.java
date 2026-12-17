/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashMap;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Pattern;

/** Full, synchronized R046 converter output audit. Only per-file statistics leave this class. */
final class AtlasFastqFiles {
    private AtlasFastqFiles() {}

    private static final Pattern SRA = Pattern.compile("(.+)_([12])\\.fastq\\.gz");
    private static final Pattern BAM = Pattern.compile(
            "([^/]+/bamtofastq_S1_L[0-9]{3,})_(R1|R2|I1)_([0-9]{3,})\\.fastq\\.gz");
    // The upstream BAM converter writes up to 50 million records per file by default.
    private static final FastpFastq.Limits LIMITS = new FastpFastq.Limits(
            1_000_000_000_000L, 4_000_000_000_000L, 1_000_000_000L, 1_000_000_000_000L, 1_000_000, 16_384);

    static long audit(Path dir, boolean bam, int expectedBases, Path inventory) throws IOException {
        if (expectedBases < 0) throw new IOException("R1 length must be nonnegative");
        if (!Files.isDirectory(dir, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Expected a converter output directory without symlinks");
        Map<String, Map<String, Path>> groups = new TreeMap<>();
        // Restrict traversal to the converter's known directory layout. Never follow links.
        try (var entries = Files.walk(dir, bam ? 2 : 1)) {
            for (Path file : entries.skip(1).toList()) {
                Path rel = dir.relativize(file);
                String name = portable(rel);
                if (name.chars().anyMatch(Character::isISOControl) || name.contains("\\"))
                    throw new IOException("Invalid converter output file name");
                if (bam && rel.getNameCount() == 1 && Files.isDirectory(file, LinkOption.NOFOLLOW_LINKS)) continue;
                var match = (bam ? BAM : SRA).matcher(name);
                if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS) || !match.matches())
                    throw new IOException("Unexpected converter output or symlink " + name);
                String group = bam ? match.group(1) + "_" + match.group(3) : match.group(1);
                String read = bam ? match.group(2) : "R" + match.group(2);
                if (groups.computeIfAbsent(group, k -> new HashMap<>()).put(read, file) != null)
                    throw new IOException("Duplicate " + read + " file for " + group);
            }
        }
        if (!bam && groups.size() > 1) throw new IOException("Expected just one pair of SRA FASTQ files");
        StringBuilder table = new StringBuilder("file\tread\trecords\tmin_length\tmax_length\tsha256\n");
        long pairs = 0;
        for (var group : groups.entrySet()) {
            var files = group.getValue();
            Path a = files.get("R1"), b = files.get("R2"), i = files.get("I1");
            if (a == null || b == null) throw new IOException("Missing R1 or R2 for " + group.getKey());
            if (Files.isSameFile(a, b) || i != null && (Files.isSameFile(i, a) || Files.isSameFile(i, b)))
                throw new IOException("Expected distinct read files for " + group.getKey());
            try (var first = reader(a); var second = reader(b); var index = i == null ? null : reader(i)) {
                while (true) {
                    FastpFastq.Read r1 = first.next(), r2 = second.next(), idx = index == null ? null : index.next();
                    if (r1 == null && r2 == null && idx == null) break;
                    if (r1 == null || r2 == null || index != null && idx == null)
                        throw new IOException("Different record counts across read files");
                    if (!r1.token().equals(r2.token()) || idx != null && !r1.token().equals(idx.token()))
                        throw new IOException("Read names or order differ at record " + r1.ordinal());
                    if (expectedBases != 0 && r1.sequence().length() != expectedBases)
                        throw new IOException("Expected R1 length " + expectedBases + " at record " + r1.ordinal()
                                + ", observed " + r1.sequence().length());
                }
                pairs += append(table, dir, "R1", a, first);
                append(table, dir, "R2", b, second);
                if (i != null) append(table, dir, "I1", i, index);
            } catch (IOException ex) {
                throw new IOException("Check FASTQ group " + group.getKey() + ". " + ex.getMessage(), ex);
            }
        }
        Files.writeString(inventory, table, StandardOpenOption.CREATE_NEW);
        return pairs;
    }

    private static String portable(Path path) {
        return path.toString().replace(File.separatorChar, '/');
    }

    private static FastpFastq.Reader reader(Path file) throws IOException {
        return new FastpFastq.Reader(file, LIMITS, FastpFastq.Encoding.PHRED33, FastpFastq.Alphabet.UPPER_ACGTN,
                FastpFastq.Plus.MATCH_FIRST_TOKEN_OR_EMPTY, false, () -> {});
    }

    private static long append(StringBuilder table, Path dir, String read, Path file,
                               FastpFastq.Reader reader) throws IOException {
        var stats = reader.completeStats();
        if (!stats.gzip()) throw new IOException("Expected gzip data in " + file.getFileName());
        if (stats.unterminatedFinalLine()) throw new IOException("Incomplete final FASTQ line in " + file.getFileName());
        table.append(portable(dir.relativize(file))).append('\t').append(read).append('\t').append(stats.reads())
                .append('\t').append(stats.minimumLength()).append('\t').append(stats.maximumLength())
                .append('\t').append(FollowupSupport.hash(file)).append('\n');
        return stats.reads();
    }
}

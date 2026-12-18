/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.TextTagCodec;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** P113 alignment-level SAMtools view -q 10 then optional unsplit BEDTools intersect -v. */
final class EuSeqAlignments {
    private EuSeqAlignments() {}

    private static final Pattern READ_NAME = Pattern.compile("[!-?A-~]{1,254}");
    private static final Pattern REFERENCE = Pattern.compile("[!-)+-<>-~][!-~]*");
    private static final Pattern SEQUENCE = Pattern.compile("[a-zA-Z=.]+");
    private static final Pattern QUALITY = Pattern.compile("[!-~]+");
    private static final Pattern TAG = Pattern.compile("[a-zA-Z][a-zA-Z0-9]:[AifZHB]:.*");

    /** Flag counts describe the input and may overlap. Exclusions are counted only once, in order. */
    static long filter(Path sam, Path mask, Path out) throws IOException {
        var filter = new EuSeqAlignments();
        var created = new ArrayList<Path>();
        try (var input = reader(sam);
             var alignments = output(out.resolve("filtered.sam"), created);
             var counts = output(out.resolve("counts.tsv"), created)) {
            long number = 0;
            String line;
            while ((line = input.readLine()) != null && line.startsWith("@")) {
                number++;
                try {
                    filter.header(line, number);
                } catch (IllegalArgumentException e) {
                    throw invalid(sam, number, e);
                }
                alignments.write(line + "\n");
            }
            if (number == 0 && line == null) throw new IOException("Empty SAM file " + sam);
            if (mask != null) filter.loadMask(mask);
            for (; line != null; line = input.readLine()) {
                number++;
                try {
                    if (filter.keep(line)) alignments.write(line + "\n");
                } catch (IllegalArgumentException e) {
                    throw invalid(sam, number, e);
                }
            }
            counts.write("input_records\tsecondary\tsupplementary\tunmapped\tlow_mapq\tmasked\tretained\n");
            counts.write(filter.records + "\t" + filter.secondary + "\t" + filter.supplementary + "\t"
                    + filter.unmapped + "\t" + filter.low + "\t" + filter.masked + "\t" + filter.retained + "\n");
        } catch (IOException | RuntimeException e) {
            for (Path path : created) {
                try { Files.deleteIfExists(path); }
                catch (IOException cleanup) { e.addSuppressed(cleanup); }
            }
            throw e;
        }
        return filter.retained;
    }

    private final Map<String, Integer> lengths = new HashMap<>();
    private final Map<String, NavigableMap<Integer, Integer>> masks = new HashMap<>();
    private final TextTagCodec tags = new TextTagCodec();
    private long records, secondary, supplementary, unmapped, low, masked, retained;

    private void header(String line, long number) {
        String[] f = line.split("\t", -1);
        if (f[0].equals("@CO")) return;
        require(Set.of("@HD", "@SQ", "@PG", "@RG").contains(f[0]), "Unknown SAM header");
        var values = new HashMap<String, String>();
        for (int i = 1; i < f.length; i++) {
            require(f[i].length() >= 4 && f[i].charAt(2) == ':', "Malformed SAM header field");
            String key = f[i].substring(0, 2);
            require(key.matches("[A-Za-z][A-Za-z0-9]") && values.put(key, f[i].substring(3)) == null,
                    "Invalid or repeated SAM header tag");
        }
        switch (f[0]) {
            case "@HD" -> require(number == 1 && values.getOrDefault("VN", "").matches("[0-9]+\\.[0-9]+"),
                    "Expected @HD first with VN");
            case "@SQ" -> {
                String name = values.getOrDefault("SN", "");
                int length = unsigned(values.getOrDefault("LN", ""), Integer.MAX_VALUE);
                require(length > 0 && REFERENCE.matcher(name).matches() && lengths.putIfAbsent(name, length) == null,
                        "Invalid or duplicate @SQ sequence or length");
            }
            default -> require(values.containsKey("ID"), "Missing SAM header ID");
        }
    }

    private void loadMask(Path path) throws IOException {
        try (var input = reader(path)) {
            long number = 0;
            String line;
            while ((line = input.readLine()) != null) {
                number++;
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser "))
                    continue;
                try {
                    String[] f = line.split("\t", 4);
                    require(f.length >= 3, "Expected at least three tab-delimited BED fields");
                    int start = unsigned(f[1], Integer.MAX_VALUE);
                    int end = unsigned(f[2], Integer.MAX_VALUE);
                    require(start < end && end <= lengths.getOrDefault(f[0], 0),
                            "Expected nonempty BED interval within a declared SAM chromosome");
                    masks.computeIfAbsent(f[0], k -> new TreeMap<>()).merge(start, end, Math::max);
                } catch (IllegalArgumentException e) {
                    throw invalid(path, number, e);
                }
            }
        }
        // A prefix maximum handles nested, duplicate and unsorted BED intervals.
        for (var intervals : masks.values()) {
            int max = 0;
            for (var entry : intervals.entrySet()) {
                max = Math.max(max, entry.getValue());
                entry.setValue(max);
            }
        }
    }

    private boolean keep(String line) {
        String[] f = line.split("\t", -1);
        require(f.length >= 11 && READ_NAME.matcher(f[0]).matches(), "Invalid SAM record or read name");
        int flag = unsigned(f[1], 65535);
        int pos = unsigned(f[3], Integer.MAX_VALUE);
        int mapq = unsigned(f[4], 255);
        boolean mapped = (flag & 4) == 0;
        int length = coordinate(f[2], pos);
        require(!mapped || (pos > 0 && !f[5].equals("*")), "Missing mapped position or CIGAR");
        coordinate(f[6].equals("=") ? f[2] : f[6], unsigned(f[7], Integer.MAX_VALUE));
        Integer.parseInt(f[8]); // signed TLEN
        require(f[9].equals("*") || SEQUENCE.matcher(f[9]).matches(), "Malformed SEQ");
        require(f[10].equals("*") || (!f[9].equals("*") && f[9].length() == f[10].length()
                && QUALITY.matcher(f[10]).matches()), "Malformed QUAL or SEQ/QUAL length mismatch");
        int span = f[5].equals("*") ? 0 : span(f[5], f[9]);
        int start = pos - 1;
        require(!mapped || (span > 0 && span <= length - start), "CIGAR outside declared chromosome");
        if (f.length > 11) {
            Set<String> names = new HashSet<>();
            for (int i = 11; i < f.length; i++) {
                require(TAG.matcher(f[i]).matches() && names.add(f[i].substring(0, 2)),
                        "Malformed or repeated auxiliary tag");
                try { tags.decode(f[i]); }
                catch (RuntimeException e) { throw new IllegalArgumentException("Invalid auxiliary tag value", e); }
            }
        }

        records++;
        if ((flag & 0x100) != 0) secondary++;
        if ((flag & 0x800) != 0) supplementary++;
        if (!mapped) unmapped++;
        if (mapq < 10) {
            low++;
            return false;
        }
        // Neither flag nor unavailable MAPQ (255) is a quality exclusion.
        // A placed unmapped mate has no aligned span and cannot hit a BED interval.
        var intervals = masks.get(f[2]);
        if (mapped && intervals != null) {
            var hit = intervals.lowerEntry(start + span);
            if (hit != null && hit.getValue() > start) {
                masked++;
                return false;
            }
        }
        retained++;
        return true;
    }

    private int coordinate(String name, int pos) {
        int length = name.equals("*") ? 0 : lengths.getOrDefault(name, -1);
        require(pos <= length, "Unknown chromosome or position outside the SAM dictionary");
        return length;
    }

    private static int span(String cigar, String sequence) {
        long ref = 0, query = 0;
        int i = 0;
        boolean leading = true;
        while (i < cigar.length()) {
            int start = i;
            while (i < cigar.length() && cigar.charAt(i) >= '0' && cigar.charAt(i) <= '9') i++;
            require(i > start && i < cigar.length(), "Expected CIGAR length and operation");
            int n = Integer.parseInt(cigar, start, i, 10);
            require(n > 0 && n <= 0x0fffffff, "Invalid CIGAR length");
            char op = cigar.charAt(i++);
            switch (op) {
                case 'M', '=', 'X' -> { ref += n; query += n; }
                case 'D', 'N' -> ref += n;
                case 'I' -> query += n;
                case 'P' -> { /* padding consumes neither */ }
                case 'H' -> require(start == 0 || i == cigar.length(), "Internal hard clip");
                case 'S' -> {
                    require(leading || i == cigar.length() || (cigar.endsWith("H")
                            && cigar.substring(i).matches("[0-9]+H")), "Internal soft clip");
                    query += n;
                }
                default -> throw new IllegalArgumentException("Invalid CIGAR operation");
            }
            if (op != 'H') leading = false;
        }
        require(ref <= Integer.MAX_VALUE && query <= Integer.MAX_VALUE, "CIGAR length overflow");
        require(sequence.equals("*") || query == sequence.length(), "CIGAR and SEQ lengths differ");
        return (int) ref;
    }

    private static int unsigned(String text, int max) {
        require(!text.isEmpty() && text.charAt(0) >= '0' && text.charAt(0) <= '9', "Expected unsigned integer");
        int n = Integer.parseInt(text);
        require(n <= max, "Integer out of range");
        return n;
    }

    private static void require(boolean test, String message) {
        if (!test) throw new IllegalArgumentException(message);
    }

    private static IOException invalid(Path path, long line, IllegalArgumentException e) {
        return new IOException(path + " line " + line + ". " + e.getMessage(), e);
    }

    private static BufferedReader reader(Path path) throws IOException {
        var raw = new BufferedInputStream(Files.newInputStream(path));
        try {
            raw.mark(2);
            boolean gzip = raw.read() == 0x1f && raw.read() == 0x8b;
            raw.reset();
            return new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(raw) : raw,
                    StandardCharsets.UTF_8.newDecoder()));
        } catch (IOException e) {
            raw.close();
            throw e;
        }
    }

    private static BufferedWriter output(Path path, List<Path> created) throws IOException {
        var writer = Files.newBufferedWriter(path, StandardOpenOption.CREATE_NEW);
        created.add(path);
        return writer;
    }
}

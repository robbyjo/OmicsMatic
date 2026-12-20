/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.Reader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Streaming structural and genotype audit of prepared RTG VCF inputs and outputs. */
final class RtgMergeQc {
    private RtgMergeQc() {}

    // Count calls per sample slot. Variant type and repeated position counts are per record.
    record Stats(List<String> samples, long records, long phased, long unphased, long missing,
                 long haploid, long symbolic, long multiallelic, long repeatedPositions,
                 Map<String, Long> contigs) {
        Stats {
            samples = List.copyOf(samples);
            contigs = Collections.unmodifiableMap(new LinkedHashMap<>(contigs));
        }
    }

    private static final int MAX_LINE = 16 * 1024 * 1024;
    private static final int MAX_CONTIGS = 65536;
    private static final int MAX_FORMATS = 1024;
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final Pattern BASES = Pattern.compile("[ACGTNacgtn]++");
    private static final Pattern SYMBOL = Pattern.compile("<[^<>\\[\\],\\s]++>");
    private static final Pattern BREAKEND = Pattern.compile(
            "(?:[ACGTNacgtn]++(?:\\.|([\\[\\]])[^\\[\\],:\\s]++:[0-9]++\\1)"
            + "|(?:\\.|([\\[\\]])[^\\[\\],:\\s]++:[0-9]++\\2)[ACGTNacgtn]++)");
    private static final Pattern QUALITY = Pattern.compile(
            "[+-]?(?:[0-9]++(?:\\.[0-9]*+)?|\\.[0-9]++)(?:[Ee][+-]?[0-9]++)?");

    private final Map<String, Long> lengths = new LinkedHashMap<>();
    private final Set<String> declared = new HashSet<>(), seen = new HashSet<>();
    private List<String> samples;
    private String current;
    private long lastPos, lineNumber, records, phased, unphased, missing, haploid, symbolic, multiallelic, repeated;

    static Stats inspect(Path path) throws IOException {
        if (!Files.isRegularFile(path)) throw new IOException("Supply a regular VCF file.");
        try (var raw = new BufferedInputStream(Files.newInputStream(path))) {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            try (InputStream data = gzip ? new RepeatGzip(raw, () -> {}) : raw;
                 Reader reader = new InputStreamReader(data, StandardCharsets.UTF_8.newDecoder())) {
                return new RtgMergeQc().read(reader);
            }
        }
    }

    private IOException error(String text) {
        return new IOException("VCF line " + lineNumber + ". " + text);
    }

    // Bound line growth before a newline is found, including on compressed inputs.
    private Stats read(Reader reader) throws IOException {
        char[] buffer = new char[65536];
        var line = new StringBuilder();
        int n;
        while ((n = reader.read(buffer)) != -1) {
            for (int i = 0; i < n; i++) {
                char c = buffer[i];
                if (c == '\n') {
                    int end = line.length();
                    if (end > 0 && line.charAt(end - 1) == '\r') line.setLength(end - 1);
                    accept(line.toString());
                    line.setLength(0);
                } else {
                    if (line.length() >= MAX_LINE) throw new IOException("VCF line " + (lineNumber + 1)
                            + " exceeds " + MAX_LINE + " characters.");
                    line.append(c);
                }
            }
        }
        if (line.length() > 0) accept(line.toString());
        if (samples == null) throw new IOException("Missing VCF #CHROM header with sample names.");
        return new Stats(samples, records, phased, unphased, missing, haploid, symbolic, multiallelic, repeated, lengths);
    }

    private void accept(String line) throws IOException {
        lineNumber++;
        if (line.isEmpty() || line.chars().anyMatch(c -> c != '\t' && Character.isISOControl(c)))
            throw error("Blank line or control character.");
        if (lineNumber == 1) {
            if (!line.matches("##fileformat=VCFv4\\.[0-9]+")) throw error("Expected a VCFv4 fileformat line.");
            return;
        }
        if (samples == null) {
            if (line.startsWith("##")) {
                if (line.startsWith("##fileformat=") || line.indexOf('=') < 3)
                    throw error("Invalid or repeated VCF metadata.");
                if (line.startsWith("##contig=")) contig(line);
                return;
            }
            if (!line.startsWith(COLUMNS)) throw error("Expected the nine fixed VCF columns and sample IDs.");
            String[] ids = line.substring(COLUMNS.length()).split("\t", 3);
            if (ids.length > 2 || (ids.length == 2 && ids[0].equals(ids[1])))
                throw error("Expected one or two distinct sample IDs.");
            for (String id : ids) if (!identifier(id)) throw error("Invalid sample ID.");
            samples = List.of(ids);
            return;
        }
        if (line.startsWith("#")) throw error("Unexpected header after #CHROM.");
        String[] f = line.split("\t", 12);
        if (f.length != samples.size() + 9) throw error("Record width disagrees with #CHROM.");
        for (String field : f) if (field.isEmpty()) throw error("Empty field. Use a dot for missing data.");
        if (!identifier(f[0])) throw error("Invalid CHROM.");
        long pos = number(f[1], 0, f[1].length(), "POS");
        if (pos == 0 || pos > Integer.MAX_VALUE) throw error("POS outside the supported RTG coordinate range.");
        if (!f[0].equals(current)) {
            if (!seen.add(f[0])) throw error("A contig reappeared. Group records by chromosome.");
            if (seen.size() > MAX_CONTIGS) throw error("Too many distinct contigs.");
            current = f[0];
        } else if (pos < lastPos) {
            throw error("Positions decrease within a contig. Sort each input before merging.");
        } else if (pos == lastPos) {
            repeated++;
        }
        lastPos = pos;
        if (!BASES.matcher(f[3]).matches()) throw error("Invalid REF bases.");
        int alleles = alternates(f[4]);
        if (!f[5].equals(".") && (!QUALITY.matcher(f[5]).matches() || !Double.isFinite(Double.parseDouble(f[5]))))
            throw error("Expected numeric QUAL or a dot.");
        String[] keys = f[8].split(":", MAX_FORMATS + 1);
        if (keys.length > MAX_FORMATS) throw error("Too many FORMAT keys.");
        int gt = -1;
        Set<String> unique = new HashSet<>();
        for (int j = 0; j < keys.length; j++) {
            if (keys[j].equals(".") && keys.length == 1) continue;
            if (!identifier(keys[j]) || !unique.add(keys[j])) throw error("Invalid or repeated FORMAT key.");
            if ("GT".equals(keys[j])) gt = j;
        }
        for (int i = 9; i < f.length; i++) {
            String[] values = f[i].split(":", keys.length + 1);
            if (values.length > keys.length || (f[8].equals(".") && !f[i].equals(".")))
                throw error("Sample fields disagree with FORMAT.");
            for (String v : values) if (v.isEmpty()) throw error("Empty sample subfield. Use a dot for missing data.");
            if (gt < 0 || gt >= values.length) missing++;
            else genotype(values[gt], alleles);
        }
        records++;
    }

    private static boolean identifier(String id) {
        return !id.isEmpty() && id.length() <= 1024 && !id.equals(".") && id.chars().noneMatch(Character::isWhitespace);
    }

    private long number(String s, int start, int end, String field) throws IOException {
        if (start == end) throw error("Missing " + field + ".");
        long value = 0;
        for (int i = start; i < end; i++) {
            int digit = s.charAt(i) - '0';
            if (digit < 0 || digit > 9 || value > (Long.MAX_VALUE - digit) / 10)
                throw error("Invalid nonnegative integer for " + field + ".");
            value = value * 10 + digit;
        }
        return value;
    }

    // Other metadata fields can contain commas, including quoted descriptions.
    private void contig(String line) throws IOException {
        if (!line.startsWith("##contig=<") || !line.endsWith(">")) throw error("Invalid contig declaration.");
        int start = "##contig=<".length();
        String id = null;
        Long length = null;
        boolean quoted = false;
        for (int i = start; i < line.length(); i++) {
            char c = line.charAt(i);
            if (c == '\\' && quoted) { i++; continue; }
            if (c == '"') quoted = !quoted;
            if (quoted || (c != ',' && i != line.length() - 1)) continue;
            String field = line.substring(start, i);
            start = i + 1;
            int eq = field.indexOf('=');
            if (eq <= 0 || eq == field.length() - 1) throw error("Malformed contig attribute.");
            String key = field.substring(0, eq);
            String value = field.substring(eq + 1);
            if (value.startsWith("\"") && value.endsWith("\"") && value.length() >= 2)
                value = value.substring(1, value.length() - 1);
            if (key.equals("ID")) {
                if (id != null || !identifier(value)) throw error("Invalid or repeated contig ID.");
                id = value;
            } else if (key.equalsIgnoreCase("length")) {
                if (length != null) throw error("Repeated contig length.");
                length = number(value, 0, value.length(), "contig length");
                if (length == 0) throw error("Contig length must be positive.");
            }
        }
        if (quoted || id == null || !declared.add(id)) throw error("Invalid or duplicate contig declaration.");
        if (declared.size() > MAX_CONTIGS) throw error("Too many declared contigs.");
        if (length != null) lengths.put(id, length);
    }

    private int alternates(String field) throws IOException {
        if (field.equals(".")) return 0;
        boolean special = false;
        int count = 0;
        for (int start = 0; ; ) {
            int end = field.indexOf(',', start);
            String allele = end < 0 ? field.substring(start) : field.substring(start, end);
            if (!BASES.matcher(allele).matches()) {
                if (!allele.equals("*") && !SYMBOL.matcher(allele).matches() && !BREAKEND.matcher(allele).matches())
                    throw error("Malformed ALT allele or breakend.");
                special = true;
            }
            count++;
            if (end < 0) break;
            start = end + 1;
        }
        if (special) symbolic++;
        if (count > 1) multiallelic++;
        return count;
    }

    private void genotype(String gt, int nAlt) throws IOException {
        boolean absent = false, slash = false, pipe = false;
        int start = 0;
        for (int i = 0; i <= gt.length(); i++) {
            char c = i == gt.length() ? '\0' : gt.charAt(i);
            if (c != '\0' && c != '/' && c != '|') continue;
            if (i == start + 1 && gt.charAt(start) == '.') absent = true;
            else if (number(gt, start, i, "GT allele") > nAlt) throw error("GT allele exceeds ALT count.");
            if (c == '/') slash = true;
            if (c == '|') pipe = true;
            start = i + 1;
        }
        if (absent) missing++;
        else if (slash) unphased++;
        else if (pipe) phased++;
        else haploid++;
    }
}

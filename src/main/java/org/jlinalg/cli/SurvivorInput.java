/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Streaming preflight for the original SURVIVOR 1.0.3 and 1.0.6 merge readers. */
final class SurvivorInput {
    private SurvivorInput() {}

    /** A file is one caller even if it contains multiple sample columns. */
    record Summary(String sample, long records, long outsideLimit) {}

    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final Pattern CONTIG = Pattern.compile("##contig=<ID=([^,<>\\s]+),length=([0-9]+)(?:,[^<>]+)?>");
    private static final Pattern BASES = Pattern.compile("[ACGTNacgtn]+");
    private static final Pattern SYMBOL = Pattern.compile("<([A-Za-z0-9]+)(?::[A-Za-z0-9_.-]+)*>");
    private static final Pattern BREAKEND = Pattern.compile(
            "([ACGTNacgtn]*)([\\[\\]])([^\\[\\]:,]+):([0-9]+)\\2([ACGTNacgtn]*)");
    private static final Pattern NUMBER = Pattern.compile("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Pattern KEY = Pattern.compile("[A-Za-z_][A-Za-z0-9_.-]*");
    private static final Pattern GT = Pattern.compile("[01.][/|][01.]");
    private static final List<String> SCANNED = List.of("SVTYPE", "SVLEN", "CHR2", "INSLEN", "AVGLEN", "HOMLEN", "SUPP", "SUPP_VEC");
    private static final int LIMIT = 20_000;

    /** The caller must reject the entire P248 input set when outsideLimit is nonzero. Never edits or filters. */
    static Summary validate(Path stagedVcf, boolean p248) throws IOException {
        require(Files.isRegularFile(stagedVcf, LinkOption.NOFOLLOW_LINKS), "Missing or invalid SURVIVOR input VCF");
        // The upstream getline/eof loop silently drops an unterminated last record.
        try (var file = new RandomAccessFile(stagedVcf.toFile(), "r")) {
            require(file.length() > 0, "Empty SURVIVOR input VCF");
            file.seek(file.length() - 1);
            require(file.read() == '\n', "Unterminated SURVIVOR input VCF. Check for truncation");
        }

        var contigs = new HashMap<String, Integer>();
        try (var reader = Files.newBufferedReader(stagedVcf)) {
            String line = reader.readLine();
            require(line != null && line.matches("##fileformat=VCFv4\\.[0-5]"), "Expected VCFv4 fileformat");
            boolean survivor = false;
            while ((line = reader.readLine()) != null && line.startsWith("##")) {
                require(line.indexOf('=') > 2 && !line.startsWith("##fileformat=")
                        && line.chars().noneMatch(Character::isISOControl), "Malformed VCF metadata");
                if (line.startsWith("##contig=")) {
                    // Both parse_name implementations scan until a comma, even past the end of a bare ID.
                    var match = CONTIG.matcher(line);
                    require(match.matches(), "SURVIVOR requires contig declarations with ID followed by length");
                    int size = positive(match.group(2), "contig length");
                    require(contigs.putIfAbsent(match.group(1), size) == null, "Duplicate VCF contig");
                }
                survivor |= line.startsWith("##source=SURVIVOR");
            }
            require(line != null && (line.equals(COLUMNS) || line.startsWith(COLUMNS + "\tFORMAT\t")),
                    "Expected the standard VCF #CHROM columns and optional FORMAT with samples");
            String[] header = line.split("\t", -1);
            require(!p248 || header.length <= 10, "P248 requires one sample or a sites-only VCF per caller");
            var names = new StringJoiner(",");
            var seen = new HashSet<String>();
            for (int i = 9; i < header.length; i++) {
                String name = header[i];
                require(token(name) && !name.contains(",") && !name.equals("."), "Invalid VCF sample name");
                // 1.0.3 labels each source file with its first sample. Different callers may share that label.
                require(seen.add(name) || survivor, "Duplicate VCF sample name");
                names.add(name);
            }
            long records = 0, outside = 0;
            while ((line = reader.readLine()) != null) {
                try {
                    String[] fields = line.split("\t", -1);
                    require(fields.length == header.length && !line.startsWith("#"), "Wrong VCF record width or extra header");
                    for (String field : fields) require(token(field), "Empty field or whitespace in VCF record");
                    if (fields.length > 8) samples(fields);
                    if (outsideLimit(fields, contigs) && p248) outside++;
                    records++;
                } catch (IOException e) {
                    throw new IOException("SURVIVOR VCF record " + (records + 1) + ". " + e.getMessage(), e);
                }
            }
            return new Summary(header.length == 8 ? "." : names.toString(), records, outside);
        }
    }

    private static boolean token(String value) {
        return !value.isEmpty() && value.chars().noneMatch(c -> Character.isISOControl(c) || Character.isWhitespace(c));
    }

    private static void samples(String[] fields) throws IOException {
        String[] format = fields[8].split(":", -1);
        require(format[0].equals("GT"), "SURVIVOR requires GT first in FORMAT");
        // 1.0.3 reads until the first colon, concatenating samples if GT is the only field.
        require(fields.length == 10 || format.length > 1, "Multi-sample SURVIVOR input needs a field after GT");
        var seen = new HashSet<String>();
        for (String key : format) require(KEY.matcher(key).matches() && seen.add(key), "Invalid FORMAT key");
        for (int i = 9; i < fields.length; i++) {
            String[] parts = fields[i].split(":", -1);
            // Sniffles can omit the final phase set on unphased calls.
            boolean omittedPs = parts.length + 1 == format.length && format[format.length - 1].equals("PS")
                    && parts[0].contains("/") && (fields.length == 10 || parts.length > 1);
            require((parts.length == format.length || omittedPs) && GT.matcher(parts[0]).matches(),
                    "Expected complete FORMAT values with a three-character biallelic GT");
            for (String part : parts) require(!part.isEmpty(), "Empty FORMAT value");
        }
    }

    private static Map<String, String> info(String text, boolean sites) throws IOException {
        var info = new HashMap<String, String>();
        for (String entry : text.split(";", -1)) {
            int split = entry.indexOf('=');
            String key = split < 0 ? entry : entry.substring(0, split);
            String value = split < 0 ? "" : entry.substring(split + 1);
            require(KEY.matcher(key).matches() && split != entry.length() - 1 && !value.contains("=")
                    && info.putIfAbsent(key, value) == null, "Malformed or duplicate INFO field");
            // The readers also match these strings inside longer INFO names.
            for (String tag : SCANNED) {
                require(key.equals(tag) || !key.endsWith(tag), "Ambiguous INFO key " + key);
            }
            switch (key) {
                case "CT" -> require(value.matches("[35N]to[35N]"), "Invalid CT orientation");
                case "STRANDS" -> require(value.matches("[+-]{2}(:[0-9]+)?(,[+-]{2}(:[0-9]+)?)*"), "Invalid STRANDS");
                case "SUPP_VEC" -> {
                    // parse_supp_vec stops only at a semicolon or tab, never at end of line.
                    require(value.matches("[01]+") && !(sites && text.endsWith(entry)), "Unsafe or invalid SUPP_VEC");
                }
                case "SUPP", "HOMLEN", "SU", "RE" -> unsigned(value, key);
                default -> {}
            }
        }
        return info;
    }

    private static boolean outsideLimit(String[] f, Map<String, Integer> contigs) throws IOException {
        String chrom = f[0], ref = f[3], alt = f[4];
        int pos = coordinate(chrom, f[1], "POS", contigs);
        require(BASES.matcher(ref).matches() && !alt.contains(","), "Expected DNA REF and a single ALT allele");
        require(f[5].equals(".") || NUMBER.matcher(f[5]).matches() && Double.parseDouble(f[5]) <= Integer.MAX_VALUE,
                "Invalid or out-of-range QUAL");
        var info = info(f[7], f.length == 8);
        String type = type(info.getOrDefault("SVTYPE", ""));
        boolean remote = type.equals("BND") || type.equals("TRA");
        String mate = info.getOrDefault("CHR2", chrom);
        require(!mate.isEmpty(), "Invalid CHR2");
        int end = info.containsKey("END") ? coordinate(mate, info.get("END"), "END", contigs) : 0;
        int literal = 0;
        var symbol = SYMBOL.matcher(alt);
        var bnd = BREAKEND.matcher(alt);
        if (symbol.matches()) {
            require(type.equals(type(symbol.group(1))), "Symbolic ALT conflicts with SVTYPE");
        } else if (bnd.matches()) {
            require(remote && (bnd.group(1).isEmpty() != bnd.group(5).isEmpty()), "Invalid breakend ALT or SVTYPE");
            String target = bnd.group(3);
            int point = coordinate(target, bnd.group(4), "breakend", contigs);
            require(!info.containsKey("CHR2") || target.equals(mate), "Breakend ALT conflicts with CHR2");
            mate = target;
            end = point; // The parser gives the ALT mate precedence over local END annotations.
        } else {
            require(BASES.matcher(alt).matches() && !ref.equalsIgnoreCase(alt), "Invalid structural ALT");
            int delta = alt.length() - ref.length();
            require(!type.equals("INS") || delta > 0, "Expected a longer insertion ALT");
            require(!type.equals("DEL") || delta < 0, "Expected a shorter deletion ALT");
            literal = Math.abs(delta);
        }
        require(remote || chrom.equals(mate), "Expected same-contig CHR2 for this SVTYPE");
        require(!remote || end > 0 && (bnd.matches() || info.containsKey("CHR2")), "Missing breakend mate");
        require(remote || end == 0 || end > pos || end == pos && type.equals("INS"), "Invalid END for SVTYPE");

        int svlen = 0;
        if (info.containsKey("SVLEN") && !info.get("SVLEN").equals(".")) {
            String value = info.get("SVLEN");
            svlen = unsigned(value.startsWith("-") || value.startsWith("+") ? value.substring(1) : value, "SVLEN");
        }
        int inslen = info.containsKey("INSLEN") ? unsigned(info.get("INSLEN"), "INSLEN") : 0;
        double avg = 0;
        if (info.containsKey("AVGLEN")) {
            String value = info.get("AVGLEN");
            require(NUMBER.matcher(value).matches(), "Invalid AVGLEN");
            avg = Double.parseDouble(value);
            require(avg <= Integer.MAX_VALUE, "Out-of-range AVGLEN");
        }
        int length = Math.max(svlen, inslen);
        if (end == 0) {
            boolean infer = literal > 0 && (type.equals("DEL") || type.equals("INS"))
                    && !info.containsKey("SVLEN") && !info.containsKey("HOMLEN");
            require(length > 0 || avg >= 1 || infer || type.equals("INS") && info.containsKey("SVLEN"), "Missing END or usable structural length");
            // In 1.0.6 an earlier HOMLEN can take precedence over SVLEN during endpoint inference.
            int homlen = info.containsKey("HOMLEN") ? unsigned(info.get("HOMLEN"), "HOMLEN") : 0;
            int inferred = Math.max(Math.max(length, (int) avg), infer ? literal : homlen);
            require((long) pos + inferred <= Integer.MAX_VALUE,
                    "Inferred END exceeds SURVIVOR coordinate range");
        }
        // P248 needs a measurable event size. A translocation, breakpoint, homology tract or
        // legacy average alone cannot establish that the original call was shorter than 20 kb.
        int span = end == 0 ? 0 : Math.abs(end - pos);
        int size = Math.max(length, literal);
        if (!type.equals("INS")) size = Math.max(size, span);
        return remote || size == 0 || size >= LIMIT || avg >= LIMIT || span >= LIMIT;
    }

    private static String type(String value) throws IOException {
        // get_type accepts CNV but the 1.0.3 merge writer renders that code as NA.
        return switch (value) {
            case "DEL", "DUP", "INV", "INS", "TRA", "BND" -> value;
            case "ALU", "LINE1", "SVA" -> "INS";
            default -> throw new IOException("Missing or unsupported SVTYPE or symbolic ALT");
        };
    }

    private static int coordinate(String chrom, String value, String label, Map<String, Integer> contigs) throws IOException {
        require(!chrom.equals(".") && !chrom.matches(".*[:,;<>\\[\\]].*"), "Invalid chromosome");
        int n = positive(value, label);
        require(n <= contigs.getOrDefault(chrom, Integer.MAX_VALUE), label + " exceeds declared contig length");
        return n;
    }

    private static int positive(String value, String label) throws IOException {
        int n = unsigned(value, label);
        require(n > 0, "Expected positive " + label);
        return n;
    }

    private static int unsigned(String value, String label) throws IOException {
        try {
            if (value.isEmpty() || !value.chars().allMatch(c -> c >= '0' && c <= '9')) throw new NumberFormatException();
            return Integer.parseInt(value);
        } catch (NumberFormatException e) {
            throw new IOException("Invalid or out-of-range " + label, e);
        }
    }

    private static void require(boolean valid, String message) throws IOException {
        if (!valid) throw new IOException(message);
    }
}

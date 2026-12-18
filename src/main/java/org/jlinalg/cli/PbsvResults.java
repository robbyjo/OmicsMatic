/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Validate single-sample pbsv call output and preserve all ten original fields. */
final class PbsvResults {
    private PbsvResults() {}

    private static final String COLUMNS = "CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final Set<String> TYPES = Set.of("DEL", "INS", "DUP", "INV", "BND");
    private static final Pattern SOURCE = Pattern.compile("##source=pbsv 2\\.(?:8|9|11)\\.0(?: \\(commit [^()]+\\))?");
    private static final Pattern CONTIG = Pattern.compile("##contig=<ID=([^,<>\\s]+),length=([0-9]+)(?:,[^<>]+)?>");
    private static final Pattern BASES = Pattern.compile("[ACGTNacgtn]+");
    private static final Pattern SYMBOL = Pattern.compile("<([A-Z]+)(?::[A-Za-z0-9_.-]+)*>");
    private static final Pattern BREAKEND = Pattern.compile("([ACGTNacgtn]*)([\\[\\]])([^\\[\\]\\s]+):([0-9]+)\\2([ACGTNacgtn]*)");
    private static final Pattern KEY = Pattern.compile("[A-Za-z_][A-Za-z0-9_.]*");
    private static final Pattern QUALITY = Pattern.compile("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static long audit(Path vcf, Path fai, String sample, Path table) throws IOException {
        require(sample != null && !sample.isBlank() && sample.equals(sample.strip())
                && sample.chars().noneMatch(Character::isISOControl), "Invalid expected sample");
        require(Files.isRegularFile(vcf, LinkOption.NOFOLLOW_LINKS), "Missing or invalid pbsv VCF");
        // readLine alone accepts an interrupted final record, even partway through a numeric field.
        try (var file = new RandomAccessFile(vcf.toFile(), "r")) {
            require(file.length() > 0, "Empty pbsv VCF");
            file.seek(file.length() - 1);
            require(file.read() == '\n', "Unterminated pbsv VCF. Inspect the original call log");
        }
        var lengths = new HashMap<String, Integer>();
        try (var reader = Files.newBufferedReader(fai)) {
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                require(fields.length == 5 && !fields[0].isBlank(), "Expected a five-column FASTA index");
                int size = number(fields[1], "FAI length");
                require(size > 0 && lengths.putIfAbsent(fields[0], size) == null, "Invalid or duplicate FASTA contig");
            }
        }

        Path pending = Files.createTempFile(table.toAbsolutePath().getParent(), ".pbsv-", ".tsv");
        try {
            long records = 0;
            try (var in = Files.newBufferedReader(vcf); var out = Files.newBufferedWriter(pending)) {
                var declared = header(in, sample, lengths);
                out.write(COLUMNS + sample + "\tSVTYPE\tEND\tSVLEN\tGT\tDP\tAD\n");
                for (String row; (row = in.readLine()) != null;) {
                    try {
                        writeCall(row, declared, out);
                    } catch (IOException e) {
                        throw new IOException("pbsv VCF record " + (records + 1) + ". " + e.getMessage(), e);
                    }
                    records++;
                }
            }
            Files.move(pending, table);
            return records;
        } finally {
            Files.deleteIfExists(pending);
        }
    }

    private static Map<String, Integer> header(BufferedReader in, String sample, Map<String, Integer> lengths)
            throws IOException {
        require("##fileformat=VCFv4.2".equals(in.readLine()), "Expected pbsv VCFv4.2 header");
        var declared = new HashMap<String, Integer>();
        boolean source = false;
        String line;
        while ((line = in.readLine()) != null && line.startsWith("##")) {
            require(line.indexOf('=') > 2 && !line.startsWith("##fileformat=")
                    && line.chars().noneMatch(Character::isISOControl), "Malformed VCF metadata");
            if (line.startsWith("##source=")) {
                require(!source && SOURCE.matcher(line).matches(), "Expected one supported pbsv source header");
                source = true;
            } else if (line.startsWith("##contig=")) {
                var m = CONTIG.matcher(line);
                require(m.matches(), "Malformed VCF contig declaration");
                String name = m.group(1);
                int n = number(m.group(2), "contig length");
                require(lengths.getOrDefault(name, -1) == n && declared.putIfAbsent(name, n) == null,
                        "Missing, duplicate or mismatched reference contig " + name);
            }
        }
        require(source && !declared.isEmpty(), "Missing pbsv source or contig header");
        require(("#" + COLUMNS + sample).equals(line), "Expected the original VCF columns and one matching BAM sample");
        return declared;
    }

    private static void writeCall(String line, Map<String, Integer> lengths, BufferedWriter out) throws IOException {
        String[] f = line.split("\t", -1);
        require(f.length == 10 && !line.startsWith("#"), "Expected exactly ten columns");
        for (String cell : f)
            require(!cell.isEmpty() && cell.chars().noneMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)),
                    "Empty field, whitespace or control character");
        int pos = position(lengths, f[0], f[1]);
        require(BASES.matcher(f[3]).matches() && (long) pos + f[3].length() - 1 <= lengths.get(f[0]),
                "Invalid REF allele or reference span");
        require(f[5].equals(".") || (QUALITY.matcher(f[5]).matches() && Double.isFinite(Double.parseDouble(f[5]))),
                "Invalid QUAL");
        if (!f[6].equals(".") && !f[6].equals("PASS"))
            for (String filter : f[6].split(";", -1))
                require(!filter.isEmpty() && !filter.equals("PASS") && !filter.equals(".") && !filter.contains(","),
                        "Invalid FILTER");
        var info = new HashMap<String, String>();
        for (String item : f[7].split(";", -1)) {
            int i = item.indexOf('=');
            String key = i < 0 ? item : item.substring(0, i);
            String value = i < 0 ? "" : item.substring(i + 1);
            require(KEY.matcher(key).matches() && (i < 0 || !value.isEmpty()) && info.putIfAbsent(key, value) == null,
                    "Malformed or repeated INFO field");
        }
        String type = info.getOrDefault("SVTYPE", ".");
        require(TYPES.contains(type), "Missing or unsupported pbsv SVTYPE");
        String[] alts = f[4].split(",", -1);
        for (String alt : alts) checkAllele(alt, type, lengths);
        String end = info.getOrDefault("END", "."), length = info.getOrDefault("SVLEN", ".");
        if (!end.equals(".")) require(position(lengths, f[0], end) >= pos, "END before POS");
        if (!length.equals(".")) {
            String[] sizes = length.split(",", -1);
            require(sizes.length == alts.length, "SVLEN count differs from ALT count");
            for (String size : sizes) {
                if (size.equals(".")) continue;
                number(size.startsWith("-") ? size.substring(1) : size, "SVLEN");
            }
        }

        String[] keys = f[8].split(":", -1), values = f[9].split(":", -1);
        require(keys[0].equals("GT") && keys.length == values.length, "Missing GT or truncated sample fields");
        var fields = new HashMap<String, String>();
        for (int i = 0; i < keys.length; i++)
            require(KEY.matcher(keys[i]).matches() && !values[i].isEmpty()
                    && fields.putIfAbsent(keys[i], values[i]) == null, "Invalid or duplicate FORMAT field");
        String gt = values[0], dp = fields.getOrDefault("DP", "."), ad = fields.getOrDefault("AD", ".");
        String[] alleles = gt.split("[/|]", -1);
        require(alleles.length <= 2, "Expected haploid or diploid GT");
        for (String a : alleles)
            if (!a.equals(".")) require(number(a, "GT") <= alts.length, "GT exceeds ALT count");
        if (!dp.equals(".")) number(dp, "DP");
        depths(ad, alts.length + 1, "AD");
        depths(fields.getOrDefault("SAC", "."), 2 * (alts.length + 1), "SAC");
        out.write(line);
        out.write("\t" + type + "\t" + end + "\t" + length + "\t" + gt + "\t" + dp + "\t" + ad + "\n");
    }

    private static void checkAllele(String alt, String type, Map<String, Integer> lengths) throws IOException {
        if (type.equals("BND")) {
            var m = BREAKEND.matcher(alt);
            require(m.matches() && m.group(1).isEmpty() != m.group(5).isEmpty(), "Malformed breakend ALT");
            position(lengths, m.group(3), m.group(4));
        } else {
            var symbol = SYMBOL.matcher(alt);
            require(BASES.matcher(alt).matches() || (symbol.matches() && symbol.group(1).equals(type)),
                    "Invalid ALT or symbolic type mismatch");
        }
    }

    private static void depths(String value, int width, String field) throws IOException {
        if (value.equals(".")) return;
        String[] numbers = value.split(",", -1);
        require(numbers.length == width, field + " count differs from allele count");
        for (String n : numbers) if (!n.equals(".")) number(n, field);
    }

    private static int position(Map<String, Integer> lengths, String chrom, String text) throws IOException {
        int pos = number(text, "coordinate");
        require(pos > 0 && pos <= lengths.getOrDefault(chrom, 0), "Unknown contig or coordinate outside its bounds");
        return pos;
    }

    private static int number(String value, String field) throws IOException {
        require(!value.isEmpty() && value.chars().allMatch(c -> c >= '0' && c <= '9'), "Invalid " + field);
        try {
            return Integer.parseInt(value);
        } catch (NumberFormatException e) {
            throw new IOException("Out-of-range " + field, e);
        }
    }

    private static void require(boolean valid, String message) throws IOException {
        if (!valid) throw new IOException(message);
    }
}

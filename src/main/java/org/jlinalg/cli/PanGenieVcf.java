/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Read unmodified single-sample PanGenie genotyping VCFs. Keep the original likelihood text. */
final class PanGenieVcf {
    private PanGenieVcf() {}

    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String HEADER = "chrom\tpos\tid\tref\talt\tqual\tfilter\taf\tuk\tak\tma\tallele_ids\tgt\tgq\tgl\tkc\n";
    private static final Set<String> FIELDS = Set.of(
            "INFO=<ID=AF,Number=A,Type=Float", "INFO=<ID=UK,Number=1,Type=Integer",
            "INFO=<ID=AK,Number=R,Type=Integer", "INFO=<ID=MA,Number=1,Type=Integer",
            "INFO=<ID=ID,Number=A,Type=String", "FORMAT=<ID=GT,Number=1,Type=String",
            "FORMAT=<ID=GQ,Number=1,Type=Integer", "FORMAT=<ID=GL,Number=G,Type=Float",
            "FORMAT=<ID=KC,Number=1,Type=Float");
    private static final Set<String> INFO = Set.of("AF", "UK", "AK", "MA", "ID");
    private static final Pattern REF = Pattern.compile("[ACGTN]+");
    private static final Pattern ALT = Pattern.compile("[ACGT]+");
    private static final Pattern DECIMAL = Pattern.compile("-?[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?");

    static long summarize(Path vcf, Path tsv, String sample) throws IOException {
        return summarize(vcf, tsv, sample, null);
    }

    static long summarize(Path vcf, Path tsv, String sample, String release) throws IOException {
        require(sample != null && token(sample) && !sample.equals("."), "Supply an expected sample name");
        require(release == null || release.equals("2.1.0") || release.equals("3.0.2"), "Unknown PanGenie release");
        require(Files.isRegularFile(vcf, LinkOption.NOFOLLOW_LINKS), "Missing genotyping VCF");
        try (var file = new RandomAccessFile(vcf.toFile(), "r")) {
            require(file.length() > 0, "Empty genotyping VCF");
            file.seek(file.length() - 1);
            require(file.read() == '\n', "Truncated genotyping VCF");
        }
        long called = 0;
        boolean created = false, complete = false;
        try {
            try (var in = Files.newBufferedReader(vcf);
                 var out = Files.newBufferedWriter(tsv, StandardOpenOption.CREATE_NEW)) {
                created = true;
                header(in, sample);
                out.write(HEADER);
                var scan = new Scan(release);
                long records = 0;
                for (String line; (line = in.readLine()) != null;) {
                    records++;
                    try {
                        if (scan.write(line, out)) called++;
                    } catch (IOException e) {
                        throw new IOException("PanGenie VCF record " + records + ". " + e.getMessage(), e);
                    }
                }
            }
            complete = true;
            return called;
        } finally {
            if (created && !complete) Files.deleteIfExists(tsv);
        }
    }

    private static void header(BufferedReader in, String sample) throws IOException {
        require("##fileformat=VCFv4.2".equals(in.readLine()), "Expected VCFv4.2");
        var missing = new HashSet<>(FIELDS);
        String line;
        while ((line = in.readLine()) != null && line.startsWith("##")) {
            require(line.indexOf('=') > 2 && !line.endsWith("=") && !line.startsWith("##fileformat=")
                    && line.chars().noneMatch(Character::isISOControl), "Malformed VCF metadata");
            if (line.startsWith("##INFO=") || line.startsWith("##FORMAT=")) {
                int i = line.indexOf(",Description=\"");
                require(i > 2 && line.endsWith("\">") && missing.remove(line.substring(2, i)),
                        "Unexpected or repeated PanGenie field declaration");
            }
        }
        require(missing.isEmpty(), "Incomplete PanGenie genotyping header");
        require((COLUMNS + sample).equals(line), "Expected the requested sample alone");
    }

    private static final class Scan {
        private final Set<String> seen = new HashSet<>();
        private String chrom;
        private long end;
        private String release;

        Scan(String release) { this.release = release; }

        boolean write(String line, BufferedWriter out) throws IOException {
            String[] v = line.split("\t", -1);
            require(v.length == 10 && token(v[0]) && !v[0].startsWith("#") && !v[0].equals(".")
                    && token(v[2]), "Expected a single-sample VCF record");
            if (!v[0].equals(chrom)) {
                require(seen.add(v[0]), "Noncontiguous chromosome");
                chrom = v[0];
                end = 0;
            }
            long pos = unsigned(v[1], "POS");
            require(pos > end && pos <= Long.MAX_VALUE - v[3].length() + 1, "Check position, order and overlap");
            end = pos + (v[3].length() - 1L);
            require(REF.matcher(v[3]).matches(), "Invalid REF");
            String[] alt = v[4].split(",", -1);
            require(alt.length <= 254, "Too many ALT alleles");
            var alleles = new HashSet<String>();
            alleles.add(v[3]);
            for (String a : alt) require(ALT.matcher(a).matches() && alleles.add(a), "Invalid or repeated ALT");
            require(v[5].equals(".") && v[6].equals("PASS") && v[8].equals("GT:GQ:GL:KC"),
                    "Expected PanGenie QUAL, FILTER and genotyping FORMAT");

            Map<String,String> info = info(v[7], alt.length);
            // Both releases declare AK. Only 2.1.0 actually writes it on each record.
            String observed = info.containsKey("AK") ? "2.1.0" : "3.0.2";
            if (release == null) release = observed;
            require(release.equals(observed), "AK field inconsistent with the PanGenie release");

            String[] g = v[9].split(":", -1);
            boolean called = genotype(g, alt.length + 1);
            out.write(String.join("\t", v[0], v[1], v[2], v[3], v[4], v[5], v[6],
                    info.get("AF"), info.get("UK"), info.getOrDefault("AK", "."), info.get("MA"),
                    info.getOrDefault("ID", "."), g[0], g[1], g[2], g[3]));
            out.write('\n');
            return called;
        }
    }

    private static Map<String,String> info(String raw, int nAlt) throws IOException {
        var map = new HashMap<String,String>();
        for (String field : raw.split(";", -1)) {
            String[] pair = field.split("=", -1);
            require(pair.length == 2 && INFO.contains(pair[0]) && token(pair[1])
                    && map.putIfAbsent(pair[0], pair[1]) == null, "Invalid or repeated INFO field");
        }
        require(map.containsKey("AF") && map.containsKey("UK") && map.containsKey("MA"), "Missing AF, UK or MA");
        unsigned(map.get("UK"), "UK");
        require(unsigned(map.get("MA"), "MA") <= 255, "Invalid missing allele count");
        double sum = 0;
        for (String s : vector(map.get("AF"), nAlt, "AF")) {
            double frequency = decimal(s, "AF");
            require(frequency >= 0 && frequency <= 1, "Invalid AF");
            sum += frequency;
        }
        // The writer rounds each panel frequency to six significant digits.
        require(sum <= 1.00001, "ALT frequencies exceed one");
        if (map.containsKey("AK")) {
            for (String count : vector(map.get("AK"), nAlt + 1, "AK"))
                if (!count.equals("-1")) unsigned(count, "AK");
        }
        if (map.containsKey("ID")) {
            for (String id : vector(map.get("ID"), nAlt, "ID")) require(token(id), "Empty INFO/ID");
        }
        return map;
    }

    private static boolean genotype(String[] g, int alleles) throws IOException {
        require(g.length == 4, "Expected GT:GQ:GL:KC values");
        // The original writer uses .:. for an uncalled GT and GQ, also with -u and UK=0.
        boolean called = !g[0].equals(".");
        int selected = -1;
        if (called) {
            String[] pair = g[0].split("/", -1);
            require(pair.length == 2, "Expected an unphased diploid call");
            long a = unsigned(pair[0], "GT"), b = unsigned(pair[1], "GT");
            require(a <= b && b < alleles, "Invalid genotype allele indices");
            selected = (int) (b * (b + 1) / 2 + a);
            require(unsigned(g[1], "GQ") <= 10000, "Invalid GQ");
        } else {
            require(g[1].equals("."), "Unexpected GQ for a missing genotype");
        }
        String[] gl = vector(g[2], alleles * (alleles + 1) / 2, "GL");
        for (int i = 0; i < gl.length; i++) {
            if (gl[i].equals("-inf")) {
                require(i != selected, "Called genotype has zero likelihood");
            } else {
                require(decimal(gl[i], "GL") <= 1e-10, "Invalid log10 likelihood");
            }
        }
        require(unsigned(g[3], "KC") <= 65535, "Invalid k-mer coverage");
        return called;
    }

    private static String[] vector(String value, int n, String field) throws IOException {
        String[] parts = value.split(",", -1);
        require(parts.length == n, "Incorrect number of values for " + field);
        return parts;
    }

    private static long unsigned(String s, String key) throws IOException {
        try {
            if (!s.isEmpty() && s.chars().allMatch(c -> c >= '0' && c <= '9')) return Long.parseLong(s);
        } catch (NumberFormatException e) {
            throw new IOException("Out of range " + key, e);
        }
        throw new IOException("Expected a nonnegative integer for " + key);
    }

    private static double decimal(String s, String key) throws IOException {
        if (DECIMAL.matcher(s).matches()) {
            double value = Double.parseDouble(s);
            if (Double.isFinite(value)) return value;
        }
        throw new IOException("Invalid numeric value for " + key);
    }

    private static boolean token(String s) {
        return !s.isEmpty() && s.chars().noneMatch(c -> Character.isISOControl(c) || Character.isWhitespace(c));
    }

    private static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }
}

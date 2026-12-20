/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Reads completed paired calls for a literal-allele audit. No filtering or VAF estimation. */
final class P042Vcf {
    enum Kind { MUTECT2, SNV, INDEL, STRELKA }
    record Key(String chrom, int pos, String ref, String alt) {}
    record Call(Key key, String filter, Long tumorAlt, Long normalAlt, BigDecimal af) {}
    @FunctionalInterface
    interface Sink { void accept(Call call) throws IOException; }

    private static final String[] COLUMNS = {
            "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"
    };
    private static final Pattern DNA = Pattern.compile("[ACGTN]+");
    private static final Pattern INTEGER = Pattern.compile("[0-9]+");
    private static final Pattern DECIMAL = Pattern.compile(
            "(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    // Combined Strelka files have independently sorted SNV and indel streams.
    private static final class Order {
        final Set<String> visited = new HashSet<>();
        final Set<Key> locus = new HashSet<>();
        String chrom;
        int pos;
    }

    private final Map<Kind, Order> orders = new EnumMap<>(Kind.class);
    private final Kind kind;
    private final String tumor;
    private final String normal;
    private final Sink sink;
    private boolean tumorDeclared;
    private boolean normalDeclared;
    private int tc;
    private int nc;
    private long line = 1;
    private long emitted;

    private P042Vcf(Kind kind, String tumor, String normal, Sink sink) {
        this.kind = kind;
        this.tumor = tumor;
        this.normal = normal;
        this.sink = sink;
    }

    static long read(Path file, Kind kind, String tumor, String normal, Sink sink) throws IOException {
        return new P042Vcf(kind, tumor, normal, sink).parse(file);
    }

    private static BufferedReader reader(BufferedInputStream input) throws IOException {
        input.mark(2);
        boolean gzip = input.read() == 0x1f && input.read() == 0x8b;
        input.reset();
        InputStream data = gzip ? new GZIPInputStream(input) : input;
        return new BufferedReader(new InputStreamReader(data, StandardCharsets.UTF_8.newDecoder()));
    }

    private long parse(Path file) throws IOException {
        require(file != null && kind != null && sink != null, "Missing file, source or output handler");
        require(safe(tumor) && safe(normal) && !tumor.equals(normal)
                && !tumor.equals(".") && !normal.equals("."), "Supply two distinct sample names");
        boolean processing = false;
        try (var input = new BufferedInputStream(Files.newInputStream(file));
             var rows = reader(input)) {
            String row;
            while ((row = rows.readLine()) != null) {
                processing = true;
                if (tc == 0) header(row);
                else record(row);
                processing = false;
                line++;
            }
        } catch (IOException | SecurityException e) {
            if (processing && e instanceof IOException failure) throw failure;
            throw new IOException(kind + " VCF near line " + line
                    + ". Check file access, UTF-8 encoding and gzip integrity.");
        }
        require(tc != 0, "Missing #CHROM header");
        return emitted;
    }

    private void header(String row) throws IOException {
        if (row.startsWith("##")) {
            if (row.equalsIgnoreCase("##source=strelka") || row.equalsIgnoreCase("##source=strelka2"))
                require(kind != Kind.MUTECT2, "Strelka source supplied as Mutect2");
            if (row.equalsIgnoreCase("##source=Mutect2") || row.startsWith("##GATKCommandLine.MuTect2=")
                    || row.startsWith("##GATKCommandLine=<ID=Mutect2,"))
                require(kind == Kind.MUTECT2, "Mutect2 source supplied as Strelka");
            if (row.startsWith("##tumor_sample=")) {
                require(!tumorDeclared && row.equals("##tumor_sample=" + tumor),
                        "Duplicate or mismatched tumor_sample");
                tumorDeclared = true;
            } else if (row.startsWith("##normal_sample=")) {
                require(!normalDeclared && row.equals("##normal_sample=" + normal),
                        "Duplicate or mismatched normal_sample");
                normalDeclared = true;
            }
            return;
        }
        String[] fields = row.split("\t", -1);
        require(fields.length == 11, "Expected #CHROM header with exactly two samples");
        for (int i = 0; i < COLUMNS.length; i++) {
            require(fields[i].equals(COLUMNS[i]), "Invalid #CHROM header");
        }
        tc = fields[9].equals(tumor) ? 9 : 10;
        nc = 19 - tc;
        require(fields[tc].equals(tumor) && fields[nc].equals(normal), "Mismatched sample names");
    }

    private void record(String row) throws IOException {
        String[] f = row.split("\t", -1);
        require(f.length == 11 && !row.startsWith("#"), "Expected an eleven-column data record");
        for (String field : f) require(safe(field), "Empty field, whitespace or control character");
        require(!f[0].equals("."), "Missing chromosome");
        long pos = unsigned(f[1]);
        require(pos > 0 && pos <= Integer.MAX_VALUE, "Expected a positive 32-bit position");
        String[] alts = f[4].split(",", -1);
        require(DNA.matcher(f[3]).matches(), "Expected an explicit uppercase DNA reference");
        Map<String, Integer> format = new HashMap<>();
        if (!f[8].equals(".")) {
            String[] keys = f[8].split(":", -1);
            for (int i = 0; i < keys.length; i++) {
                require(!keys[i].isEmpty() && !keys[i].equals(".") && format.put(keys[i], i) == null,
                        "Missing or duplicate FORMAT key");
            }
        }
        require(!f[6].equals("-"), "Use dot for unknown FILTER");
        boolean tiered = format.containsKey("TIR") || format.containsKey("TAR")
                || format.containsKey("AU") || format.containsKey("CU")
                || format.containsKey("GU") || format.containsKey("TU");
        if (kind == Kind.MUTECT2)
            require(!tiered || format.containsKey("AD"), "Check caller assignment for tiered FORMAT counts");
        else
            require(tiered || !format.containsKey("AD"), "Check caller assignment for FORMAT AD");
        String[] t = sample(f[tc], format.size());
        String[] n = sample(f[nc], format.size());
        Kind source = kind == Kind.STRELKA ? (format.containsKey("TIR") ? Kind.INDEL : Kind.SNV) : kind;
        require(source == Kind.MUTECT2 || alts.length == 1, "Expected a biallelic Strelka record");
        Order order = orders.computeIfAbsent(source, ignored -> new Order());
        if (!f[0].equals(order.chrom)) {
            require(order.visited.add(f[0]), "Repeated chromosome block");
            order.chrom = f[0];
            order.pos = 0;
        }
        require(pos >= order.pos, "Positions out of order");
        if (pos != order.pos) order.locus.clear();
        order.pos = (int) pos;
        Key[] keys = new Key[alts.length];
        for (int i = 0; i < alts.length; i++) {
            String alt = alts[i];
            require(DNA.matcher(alt).matches() && !alt.equals(f[3]),
                    "Expected an explicit uppercase DNA alternate distinct from reference");
            if (source == Kind.SNV) {
                require(f[3].length() == 1 && alt.length() == 1, "Expected one-base substitution");
            } else if (source == Kind.INDEL) {
                require(f[3].length() != alt.length(), "Expected length-changing indel");
            }
            keys[i] = new Key(f[0], order.pos, f[3], alt);
            require(order.locus.add(keys[i]), "Duplicate literal allele");
        }

        boolean mutect = source == Kind.MUTECT2;
        String depth = mutect ? "AD" : (source == Kind.SNV ? alts[0] + "U" : "TIR");
        // AD starts with REF. Strelka stores tier 1 then tier 2, regardless of the base.
        Long[] tumorAlt = counts(t, format.get(depth), alts.length + 1);
        Long[] normalAlt = counts(n, format.get(depth), alts.length + 1);
        BigDecimal[] af = mutect ? frequencies(t, format.get("AF"), alts.length) : null;
        for (int i = 0; i < alts.length; i++) {
            int j = mutect ? i + 1 : 0;
            sink.accept(new Call(keys[i], f[6], tumorAlt[j], normalAlt[j], mutect ? af[i] : null));
            emitted++;
        }
    }

    private String[] sample(String field, int size) throws IOException {
        if (field.equals(".")) return new String[0];
        String[] values = field.split(":", -1);
        require(values.length <= size, "Too many sample fields for FORMAT");
        for (String value : values) require(!value.isEmpty(), "Empty sample field. Use dot for missing");
        return values;
    }

    // Omitted trailing fields and whole-field dots represent a missing vector.
    private String[] vector(String[] sample, Integer index, int size) throws IOException {
        if (index == null || index >= sample.length || sample[index].equals(".")) return null;
        String[] values = sample[index].split(",", -1);
        require(values.length == size, "Unexpected number of FORMAT values");
        return values;
    }

    private Long[] counts(String[] sample, Integer index, int size) throws IOException {
        Long[] result = new Long[size];
        String[] values = vector(sample, index, size);
        if (values != null) {
            for (int i = 0; i < size; i++) {
                if (!values[i].equals(".")) result[i] = unsigned(values[i]);
            }
        }
        return result;
    }

    private BigDecimal[] frequencies(String[] sample, Integer index, int size) throws IOException {
        BigDecimal[] result = new BigDecimal[size];
        String[] values = vector(sample, index, size);
        if (values == null) return result;
        for (int i = 0; i < size; i++) {
            if (values[i].equals(".")) continue;
            require(DECIMAL.matcher(values[i]).matches(), "Invalid tumor AF");
            try {
                result[i] = new BigDecimal(values[i]);
            } catch (NumberFormatException e) {
                throw error("Unrepresentable tumor AF");
            }
            require(result[i].compareTo(BigDecimal.ONE) <= 0, "Tumor AF outside [0,1]");
        }
        return result;
    }

    private long unsigned(String value) throws IOException {
        require(INTEGER.matcher(value).matches(), "Expected a nonnegative integer");
        try {
            return Long.parseLong(value);
        } catch (NumberFormatException e) {
            throw error("Integer out of range");
        }
    }

    private static boolean safe(String field) {
        if (field == null || field.isEmpty()) return false;
        for (int i = 0; i < field.length(); i++) {
            char c = field.charAt(i);
            if (Character.isISOControl(c) || Character.isWhitespace(c) || Character.isSpaceChar(c)) return false;
        }
        return true;
    }

    private void require(boolean condition, String message) throws IOException {
        if (!condition) throw error(message);
    }

    private IOException error(String message) {
        return new IOException(kind + " VCF line " + line + ". " + message + ".");
    }
}

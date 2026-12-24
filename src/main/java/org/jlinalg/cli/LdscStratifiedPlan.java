/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.xwas.LdscHeritability.MAXIMUM_BLOCKS;

/** Ordered LD filesets and a single definition of the annotation universe. */
record LdscStratifiedPlan(List<String> prefixes, boolean split, String weights, boolean splitWeights,
                          boolean overlap, boolean all, String freq, boolean splitFreq, String explicitM,
                          Double intercept, Double max, int blocks, boolean audit) {
    static LdscStratifiedPlan parse(Map<String,String> opts) throws IOException {
        boolean split = opts.containsKey("ref-ld-chr");
        boolean ws = opts.containsKey("w-ld-chr");
        var prefixes = List.of(prefix(opts, "ref-ld", split).split(",", -1));
        String weights = prefix(opts, "w-ld", ws);
        if (new HashSet<>(prefixes).size() != prefixes.size() || prefixes.stream().anyMatch(String::isBlank)
                || prefixes.size() > 256 || weights.contains(","))
            throw new IOException("Use distinct nonempty ordered LD prefixes and one weight prefix");
        boolean overlap = bool(opts, "overlap-annot", false);
        boolean all = bool(opts, "not-m-5-50", false);
        String freq = null;
        if (overlap && !all) {
            freq = prefix(opts, "frqfile", opts.containsKey("frqfile-chr"));
            if (freq.contains(",")) throw new IOException("Use one frequency prefix for all panels");
        } else if (opts.containsKey("frqfile") || opts.containsKey("frqfile-chr"))
            throw new IOException("Supply frequencies only for common-variant overlap");
        String audit = opts.getOrDefault("audit-variants", "no");
        if (!Set.of("yes","no").contains(audit)) throw new IOException("Specify --audit-variants yes or no");
        return new LdscStratifiedPlan(prefixes, split, weights, ws, overlap, all, freq, opts.containsKey("frqfile-chr"), opts.get("m"),
                LdscBatchPlan.intercept(opts.getOrDefault("intercept-h2", "free")),
                opts.containsKey("chisq-max") ? LdscBatchPlan.positive(opts.get("chisq-max"), "chisq-max") : null,
                integer(opts, "n-blocks", 200, 2, MAXIMUM_BLOCKS), audit.equals("yes"));
    }

    private static String prefix(Map<String,String> opts, String key, boolean split) throws IOException {
        if (opts.containsKey(split ? key : key + "-chr"))
            throw new IOException("Use --" + key + (split ? "-chr" : "") + " consistently with the reference");
        return required(opts, split ? key + "-chr" : key);
    }

    int parts() { return split ? 22 : 1; }
    static String part(String prefix, int chr) {
        if (chr == 0) return prefix;
        String template = prefix.contains("@") ? prefix : prefix + "@";
        return template.replace("@", Integer.toString(chr));
    }

    static final class Inputs {
        private final Map<Path,AnalysisFileSupport.Pin> pins = new LinkedHashMap<>();

        Path file(String name, boolean compressed) throws IOException {
            Path gz = Path.of(name + ".gz");
            Path f = (compressed && Files.isRegularFile(gz) ? gz : Path.of(name)).toAbsolutePath().normalize();
            if (!pins.containsKey(f)) pins.put(f, AnalysisFileSupport.Pin.read(f));
            return f;
        }

        void verify(Map<String,Object> manifest) throws IOException {
            var hashes = new LinkedHashMap<String,String>();
            for (var p : pins.values()) {
                p.check();
                hashes.put(p.path().toString(), p.sha256());
            }
            manifest.put("reference_sha256", hashes);
        }
    }

    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    static double number(String s, String field) throws IOException {
        if (s.equals("0") || s.equals("0.0")) return 0;
        if (s.equals("1") || s.equals("1.0")) return 1;
        if (s.length() <= 256 && DECIMAL.matcher(s).matches()) {
            double x = Double.parseDouble(s);
            if (Double.isFinite(x) && (x != 0 || new java.math.BigDecimal(s).signum() == 0)) return x;
        }
        throw new IOException("Expected finite decimal for " + field);
    }

    /** A set of files read in lockstep. Never match annotation or frequency rows by position alone. */
    static final class Readers implements AutoCloseable {
        private final List<BufferedReader> streams = new ArrayList<>();

        Table open(Inputs inputs, String file, int chr, boolean frequency) throws IOException {
            var reader = textReader(inputs.file(file, true));
            streams.add(reader);
            return new Table(file, reader, chr, frequency);
        }

        public void close() throws IOException {
            IOException error = null;
            for (var stream : streams) try { stream.close(); }
            catch (IOException e) { if (error == null) error = e; else error.addSuppressed(e); }
            if (error != null) throw error;
        }
    }

    static final class Table {
        final String name;
        final BufferedReader reader;
        final List<String> fields, labels;
        final int[] data;
        final int snp, chr, bp, expected;
        int line = 1;
        String id;
        long locus;
        private String[] row;

        Table(String name, BufferedReader reader, int expected, boolean frequency) throws IOException {
            this.name = name;
            this.reader = reader;
            this.expected = expected;
            String h = reader.readLine();
            if (h == null || h.indexOf('\ufffd') >= 0) throw bad("Missing or malformed header");
            fields = List.of(SPACE.split(h.replaceFirst("^\\uFEFF", "").strip()));
            snp = fields.indexOf("SNP");
            chr = fields.indexOf("CHR");
            bp = fields.indexOf("BP");
            if (snp < 0 || !frequency && (chr < 0 || bp < 0) || new HashSet<>(fields).size() != fields.size())
                throw bad("Require unique fields, SNP and coordinates for LD and annotation data");
            if (frequency) {
                if (fields.contains("FRQ") == fields.contains("MAF")) throw bad("Require exactly one FRQ or MAF");
                labels = List.of(fields.contains("FRQ") ? "FRQ" : "MAF");
            } else {
                var skip = new HashSet<>(List.of("CHR", "SNP", "BP", "CM"));
                if (name.endsWith(".l2.ldscore") && fields.contains("CM")) skip.add("MAF");
                labels = fields.stream().filter(s -> !skip.contains(s)).toList();
                if (labels.isEmpty()) throw bad("Missing data columns");
            }
            data = labels.stream().mapToInt(fields::indexOf).toArray();
        }

        IOException bad(String message) { return new IOException(message + " at " + name + ":" + line); }

        boolean next() throws IOException {
            String s = reader.readLine();
            if (s == null) {
                if (line == 1) throw bad("No data rows");
                return false;
            }
            line++;
            row = SPACE.split(s.strip());
            if (row.length != fields.size() || s.indexOf('\ufffd') >= 0) throw bad("Malformed row");
            id = row[snp];
            if (id.isEmpty() || id.equals(".") || id.equals("NA")) throw bad("Missing SNP");
            int c = chr < 0 ? 0 : AnalysisFileSupport.positive(row[chr], "CHR");
            int pos = bp < 0 ? 0 : AnalysisFileSupport.positive(row[bp], "BP");
            if (c > 22 || chr >= 0 && expected != 0 && c != expected) throw bad("Unexpected chromosome");
            long key = ((long)c << 32) | pos;
            if (key < locus) throw bad("Sort by CHR and BP");
            locus = key;
            return true;
        }

        void align(Table first) throws IOException {
            if (!next() || !first.id.equals(id) || chr >= 0 && (locus >>> 32) != (first.locus >>> 32)
                    || bp >= 0 && (int)locus != (int)first.locus)
                throw bad("Expected matching SNP and coordinates for " + first.id);
        }

        void end() throws IOException {
            if (next()) throw bad("Unexpected extra SNP " + id);
        }

        double get(int i) throws IOException {
            try { return number(row[data[i]], labels.get(i)); }
            catch (IOException ex) { throw bad(ex.getMessage()); }
        }
    }
}

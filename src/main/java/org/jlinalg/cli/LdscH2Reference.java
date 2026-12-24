/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.xwas.LdscHeritability.MAXIMUM_ROWS;

/** Unpartitioned LDSC reference. M belongs to the full reference, before either SNP intersection. */
record LdscH2Reference(LdscBatchTables.Reference panel, double m, int referenceOnly, int weightsOnly,
                       List<AnalysisFileSupport.Pin> pins) {
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Pattern DECIMAL = Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static LdscH2Reference read(Map<String,String> opts) throws IOException {
        boolean all = FollowupSupport.bool(opts, "not-m-5-50", false);
        boolean explicit = opts.containsKey("m");
        double m = explicit ? decimal(opts.get("m"), "--m") : 0;
        if (explicit && m <= 0) throw new IOException("Supply a positive reference count for --m");
        if (opts.containsKey("reference")) {
            for (String key : List.of("ref-ld", "ref-ld-chr", "w-ld", "w-ld-chr"))
                if (opts.containsKey(key)) throw new IOException("Do not mix --reference with --" + key);
            if (!explicit) throw new IOException("Supply --m with the joined --reference table");
            var pin = pin(Path.of(FollowupSupport.required(opts, "reference")));
            var panel = LdscBatchTables.reference(pin.path());
            pin.check();
            return new LdscH2Reference(panel, m, 0, 0, List.of(pin));
        }
        var reference = prefixes(opts, "ref-ld");
        var weights = prefixes(opts, "w-ld");
        var join = new Join();
        join.scores(reference, false);
        join.scores(weights, true);
        if (!explicit) {
            for (String prefix : reference)
                m += join.count(Path.of(prefix + (all ? ".l2.M" : ".l2.M_5_50")));
            if (!Double.isFinite(m) || m <= 0)
                throw new IOException("Check the reference count files. Total M must be finite and positive");
        }
        return join.finish(m);
    }

    private static List<String> prefixes(Map<String,String> opts, String key) throws IOException {
        boolean split = opts.containsKey(key + "-chr");
        if (split == opts.containsKey(key))
            throw new IOException("Choose exactly one of --" + key + " and --" + key + "-chr");
        String prefix = FollowupSupport.required(opts, split ? key + "-chr" : key);
        if (prefix.contains(",")) throw new IOException("Supply a single unpartitioned prefix for --" + key);
        if (!split) return List.of(prefix);
        var result = new ArrayList<String>(22);
        String pattern = prefix.contains("@") ? prefix : prefix + "@";
        for (int chr = 1; chr <= 22; chr++) result.add(pattern.replace("@", Integer.toString(chr)));
        return result;
    }

    private static AnalysisFileSupport.Pin pin(Path path) throws IOException {
        Path p = path.toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString());
        return AnalysisFileSupport.Pin.read(p);
    }

    private static double decimal(String value, String field) throws IOException {
        if (value.length() <= 256 && DECIMAL.matcher(value).matches()) {
            double x = Double.parseDouble(value);
            if (Double.isFinite(x)) return x;
        }
        throw new IOException("Expected one finite decimal for " + field);
    }

    // Store coordinates only during the join. Index each reference ID once and compact in source order.
    private static final class Join {
        final Map<Path,AnalysisFileSupport.Pin> inputs = new LinkedHashMap<>();
        final Map<String,Integer> index = new HashMap<>();
        final Set<String> outside = new HashSet<>();
        String[] ids = new String[1024];
        long[] position = new long[1024];
        double[] ld = new double[1024], weight = new double[1024];
        int size;

        private Path capture(Path path) throws IOException {
            Path p = path.toAbsolutePath().normalize();
            if (!inputs.containsKey(p)) inputs.put(p, pin(p));
            return p;
        }

        double count(Path path) throws IOException {
            try (var in = FollowupSupport.textReader(capture(path))) {
                String line = in.readLine();
                if (line == null || in.readLine() != null)
                    throw new IOException("Require one unpartitioned reference count in " + path);
                double n = decimal(line.strip(), path.toString());
                if (n < 0) throw new IOException("Negative reference count in " + path);
                return n;
            }
        }

        void scores(List<String> prefixes, boolean weights) throws IOException {
            String column = null;
            long last = 0;
            for (int part = 0; part < prefixes.size(); part++) {
                String base = prefixes.get(part) + ".l2.ldscore";
                Path gz = Path.of(base + ".gz");
                Path file = capture(Files.isRegularFile(gz) ? gz : Path.of(base));
                try (var in = FollowupSupport.textReader(file)) {
                    String header = in.readLine();
                    if (header == null) throw new IOException("No header in " + file);
                    if (header.startsWith("\ufeff")) header = header.substring(1);
                    var names = Arrays.asList(SPACE.split(header.strip()));
                    if (header.indexOf('\ufffd') >= 0 || names.size() != 4 || new HashSet<>(names).size() != 4
                            || !names.containsAll(List.of("CHR", "SNP", "BP")))
                        throw new IOException("Require CHR, SNP, BP and one LD score column in " + file);
                    int chr = names.indexOf("CHR"), snp = names.indexOf("SNP"), bp = names.indexOf("BP");
                    int score = 0;
                    while (score == chr || score == snp || score == bp) score++;
                    if (column == null) column = names.get(score);
                    if (!column.equals(names.get(score)))
                        throw new IOException("Use the same score column " + column + " across chromosomes in " + file);
                    int row = 1;
                    for (String line; (line = in.readLine()) != null;) {
                        row++;
                        String[] fields = SPACE.split(line.strip());
                        if (fields.length != 4 || line.indexOf('\ufffd') >= 0)
                            throw new IOException("Malformed LD score row " + row + " in " + file);
                        int c = AnalysisFileSupport.positive(fields[chr], "CHR");
                        int b = AnalysisFileSupport.positive(fields[bp], "BP");
                        if (c > 22 || prefixes.size() > 1 && c != part + 1)
                            throw new IOException("Unexpected chromosome at " + file + ":" + row);
                        long locus = ((long)c << 32) | b;
                        if (locus < last) throw new IOException("Sort by CHR and BP at " + file + ":" + row);
                        last = locus;
                        String id = fields[snp];
                        if (id.equals("NA") || id.equals("."))
                            throw new IOException("Missing SNP at " + file + ":" + row);
                        double value = decimal(fields[score], column);
                        if (weights) addWeight(id, locus, value);
                        else addReference(id, locus, value);
                    }
                    if (row == 1) throw new IOException("No LD score rows in " + file);
                }
            }
        }

        private void addReference(String id, long locus, double value) throws IOException {
            if (size == MAXIMUM_ROWS) throw new IOException("Reference exceeds " + MAXIMUM_ROWS + " rows");
            if (index.putIfAbsent(id, size) != null) throw new IOException("Duplicate reference SNP " + id);
            if (size == ids.length) {
                int length = Math.min(2 * size, MAXIMUM_ROWS);
                ids = Arrays.copyOf(ids, length);
                position = Arrays.copyOf(position, length);
                ld = Arrays.copyOf(ld, length);
                weight = Arrays.copyOf(weight, length);
            }
            ids[size] = id;
            position[size] = locus;
            ld[size] = value;
            weight[size] = Double.NaN;
            size++;
        }

        private void addWeight(String id, long locus, double value) throws IOException {
            Integer i = index.get(id);
            if (i == null) {
                if (!outside.add(id)) throw new IOException("Duplicate off-panel weight SNP " + id);
                if (outside.size() > MAXIMUM_ROWS) throw new IOException("Too many unmatched weight SNPs");
                return;
            }
            if (!Double.isNaN(weight[i])) throw new IOException("Duplicate weight SNP " + id);
            if (position[i] != locus) throw new IOException("Reference and weight CHR or BP disagree for " + id);
            weight[i] = value;
        }

        LdscH2Reference finish(double m) throws IOException {
            for (var input : inputs.values()) input.check();
            int n = 0;
            for (int i = 0; i < size; i++) {
                if (Double.isNaN(weight[i])) {
                    index.remove(ids[i]);
                    continue;
                }
                if (i != n) {
                    ids[n] = ids[i];
                    ld[n] = ld[i];
                    weight[n] = weight[i];
                    index.put(ids[i], n);
                }
                n++;
            }
            if (n < 3) throw new IOException("Reference and weight files must share at least three SNPs");
            var panel = new LdscBatchTables.Reference(Arrays.copyOf(ids, n), Arrays.copyOf(ld, n),
                    Arrays.copyOf(weight, n), new byte[n], Collections.unmodifiableMap(index));
            return new LdscH2Reference(panel, m, size - n, outside.size(), List.copyOf(inputs.values()));
        }
    }
}

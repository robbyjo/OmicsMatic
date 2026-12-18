/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** R021 notebook H, cells 14–24. Input is an already scored, wide condition-by-cluster table. */
final class CellOracleSummary {
    private static final List<String> MODES = List.of("KO", "OE");
    private static final int LIMIT = 5;
    private static final Pattern DECIMAL = Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private record Row(String condition, String mode, double[] scores) {}
    private record Stats(int n, double mean, double sd, double max, double min) {
        double z(double value) {
            return sd > 0 ? (value - mean) / sd : Double.NaN;
        }

        // Cell 15 uses log(shifted score) in the weighted sum. Built-in sum propagates NaN.
        double entropy(double[] values) throws IOException {
            if (n < values.length) return Double.NaN;
            double total = 0, sum = 0;
            for (double v : values) total += v - min + 1e-12;
            for (double v : values) {
                double x = v - min + 1e-12;
                sum += (x / total) * Math.log(x);
            }
            if (!Double.isFinite(total) || !Double.isFinite(sum))
                throw new IOException("Score range overflowed the notebook entropy calculation. Check score units.");
            return -sum;
        }
    }

    private final String[] clusters;
    private final List<Row> rows = new ArrayList<>();
    private final Set<String> selected = new HashSet<>();
    private final Map<String, Stats[]> columns = new HashMap<>();
    private final Map<String, Long> totals = new LinkedHashMap<>();

    static Map<String, Long> summarize(Path input, Path out, List<String> warnings) throws IOException {
        CellOracleSummary table;
        try (var reader = Files.newBufferedReader(input)) {
            table = new CellOracleSummary(reader);
        }
        table.select(out);
        table.writeTables(out);
        table.explain(warnings);
        return table.totals;
    }

    private static boolean invalidName(String s) {
        return s.isBlank() || !s.equals(s.strip()) || s.codePoints().anyMatch(Character::isISOControl);
    }

    private CellOracleSummary(BufferedReader reader) throws IOException {
        String line = reader.readLine();
        if (line == null) throw new IOException("Empty score file. Supply a condition header and cluster columns.");
        if (line.startsWith("\ufeff")) line = line.substring(1);
        String[] header = line.split("\t", -1);
        if (header.length < 2 || !header[0].equals("condition"))
            throw new IOException("Expected a wide TSV starting with condition and one or more cluster names.");
        clusters = Arrays.copyOfRange(header, 1, header.length);
        var names = new HashSet<String>();
        names.add("condition");
        for (String cluster : clusters) {
            if (invalidName(cluster) || !names.add(cluster))
                throw new IOException("Supply distinct, nonblank cluster names without surrounding whitespace.");
        }
        names.clear();
        long observed = 0;
        for (int i = 2; (line = reader.readLine()) != null; i++) {
            String[] fields = line.split("\t", -1);
            if (fields.length != header.length)
                throw new IOException("Score row " + i + " has the wrong column count. Retain tabs for missing values.");
            String id = fields[0];
            if (id.length() <= 3 || invalidName(id) || !(id.endsWith("_KO") || id.endsWith("_OE")))
                throw new IOException("Supply a condition ending in _KO or _OE at row " + i + ".");
            if (!names.add(id)) throw new IOException("Duplicate condition at row " + i + ". Use unique IDs.");
            double[] scores = new double[clusters.length];
            for (int j = 0; j < clusters.length; j++) {
                String field = fields[j + 1];
                if (field.isEmpty() || field.equals("NA")) {
                    scores[j] = Double.NaN;
                } else {
                    if (!DECIMAL.matcher(field).matches() || !Double.isFinite(scores[j] = Double.parseDouble(field)))
                        throw new IOException("Expected a finite score, NA or blank at row " + i + ", column " + (j + 2) + ".");
                    observed++;
                }
            }
            rows.add(new Row(id, id.substring(id.length() - 2), scores));
        }
        if (rows.isEmpty()) throw new IOException("No condition rows. Supply a scored table with at least one row.");
        totals.put("conditions", (long) rows.size());
        totals.put("clusters", (long) clusters.length);
        totals.put("observed", observed);
        totals.put("missing", (long) rows.size() * clusters.length - observed);
    }

    private static Stats stats(double[] values) throws IOException {
        int n = 0;
        double sum = 0, min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        for (double value : values) {
            if (Double.isNaN(value)) continue;
            sum += value;
            min = Math.min(min, value);
            max = Math.max(max, value);
            n++;
        }
        if (n == 0) return new Stats(0, Double.NaN, Double.NaN, Double.NaN, Double.NaN);
        double mean = min == max ? min : sum / n;
        double squares = 0;
        for (double value : values) {
            if (Double.isNaN(value)) continue;
            double diff = value - mean;
            squares += diff * diff;
        }
        if (!Double.isFinite(mean) || !Double.isFinite(squares))
            throw new IOException("Score range overflowed the mean or sample variance. Check score units.");
        return new Stats(n, mean, n < 2 ? Double.NaN : Math.sqrt(squares / (n - 1)), max, min);
    }

    private static BufferedWriter writer(Path out, String name) throws IOException {
        return Files.newBufferedWriter(out.resolve(name), StandardOpenOption.CREATE_NEW);
    }

    private void select(Path out) throws IOException {
        long tied = 0, cutoffTies = 0, insufficient = 0, ranked = 0, undefined = 0;
        try (var top = writer(out, "top.tsv"); var selection = writer(out, "selection.tsv")) {
            top.write("mode\tcluster\trank\tcondition\tscore\n");
            selection.write("mode\tcluster\tobserved\tmissing\tranked\tcutoff_tie\n");
            for (String mode : MODES) {
                List<Row> group = rows.stream().filter(r -> r.mode.equals(mode)).toList();
                for (int j = 0; j < clusters.length; j++) {
                    int col = j;
                    var eligible = new ArrayList<Row>();
                    for (Row r : group) if (!Double.isNaN(r.scores[col])) eligible.add(r);
                    // Stable order gives ties, including +0 and -0, a deterministic input-order break.
                    eligible.sort((a, b) -> a.scores[col] == b.scores[col] ? 0 :
                            Double.compare(b.scores[col], a.scores[col]));
                    int count = Math.min(LIMIT, eligible.size());
                    boolean cutoff = eligible.size() > LIMIT &&
                            eligible.get(LIMIT - 1).scores[col] == eligible.get(LIMIT).scores[col];
                    boolean tie = cutoff;
                    for (int k = 0; k < count; k++) {
                        Row r = eligible.get(k);
                        if (k > 0 && r.scores[col] == eligible.get(k - 1).scores[col]) tie = true;
                        selected.add(r.condition);
                        top.write(mode + "\t" + clusters[j] + "\t" + (k + 1) + "\t" + r.condition + "\t" + r.scores[j] + "\n");
                    }
                    selection.write(mode + "\t" + clusters[j] + "\t" + eligible.size() + "\t" +
                            (group.size() - eligible.size()) + "\t" + count + "\t" + cutoff + "\n");
                    if (tie) tied++;
                    if (cutoff) cutoffTies++;
                    if (count < LIMIT) insufficient++;
                    ranked += count;
                }

                List<Row> union = group.stream().filter(r -> selected.contains(r.condition)).toList();
                String prefix = mode.toLowerCase(Locale.ROOT);
                totals.put(prefix + "_conditions", (long) group.size());
                totals.put(prefix + "_selected", (long) union.size());
                var byCluster = new Stats[clusters.length];
                double[] column = new double[union.size()];
                for (int j = 0; j < clusters.length; j++) {
                    for (int i = 0; i < column.length; i++) column[i] = union.get(i).scores[j];
                    byCluster[j] = stats(column);
                    if (!(byCluster[j].sd > 0)) undefined++;
                }
                columns.put(mode, byCluster);
            }
        }
        totals.put("ranked", ranked);
        totals.put("tied_groups", tied);
        totals.put("cutoff_ties", cutoffTies);
        totals.put("insufficient_groups", insufficient);
        totals.put("undefined_column_z", undefined);
    }

    private static String number(double value) {
        return Double.isNaN(value) ? "NA" : Double.toString(value);
    }

    private void writeTables(Path out) throws IOException {
        long missingEntropy = 0, undefined = 0;
        try (var summary = writer(out, "row-stats.tsv"); var rowZ = writer(out, "row-z.tsv");
                var selectedZ = writer(out, "selected-z.tsv")) {
            summary.write("condition\tmode\tobserved\tmissing\tmean\tsd\tmax\tentropy\tselected\n");
            String header = "condition\t" + String.join("\t", clusters) + "\n";
            rowZ.write(header);
            selectedZ.write(header);
            for (Row row : rows) {
                Stats st = stats(row.scores);
                double entropy = st.entropy(row.scores);
                if (Double.isNaN(entropy)) missingEntropy++;
                if (!(st.sd > 0)) undefined++;
                boolean keep = selected.contains(row.condition);
                summary.write(row.condition + "\t" + row.mode + "\t" + st.n + "\t" + (clusters.length - st.n)
                        + "\t" + number(st.mean) + "\t" + number(st.sd) + "\t" + number(st.max)
                        + "\t" + number(entropy) + "\t" + keep + "\n");
                rowZ.write(row.condition);
                for (double value : row.scores) rowZ.write("\t" + number(st.z(value)));
                rowZ.write('\n');
                if (keep) {
                    selectedZ.write(row.condition);
                    Stats[] column = columns.get(row.mode);
                    for (int j = 0; j < clusters.length; j++)
                        selectedZ.write("\t" + number(column[j].z(row.scores[j])));
                    selectedZ.write('\n');
                }
            }
        }
        totals.put("undefined_entropy", missingEntropy);
        totals.put("undefined_row_z", undefined);
    }

    private void explain(List<String> warnings) {
        if (totals.get("missing") > 0) warnings.add(totals.get("missing") + " missing scores retained as NA. "
                + "Means, sample deviations and maxima use observed values. Notebook entropy is NA for "
                + totals.get("undefined_entropy") + " incomplete rows.");
        if (totals.get("undefined_row_z") + totals.get("undefined_column_z") > 0)
            warnings.add("Undefined z scores are NA in " + totals.get("undefined_row_z") + " rows and "
                    + totals.get("undefined_column_z") + " selected mode/cluster columns. Check for fewer than "
                    + "two observed values or zero sample deviation before plotting.");
        if (totals.get("insufficient_groups") > 0) warnings.add(totals.get("insufficient_groups")
                + " mode/cluster groups have fewer than five observed scores. Only eligible conditions were ranked. "
                + "See selection.tsv for group sizes. Missing scores never pad a top five.");
        if (totals.get("tied_groups") > 0) warnings.add("Ties affect " + totals.get("tied_groups")
                + " ranked groups, including " + totals.get("cutoff_ties") + " ties across fifth place. "
                + "Review selection.tsv and top.tsv. Input order breaks ties and orders the selected union. "
                + "The notebook does not specify stable tie order.");
    }
}

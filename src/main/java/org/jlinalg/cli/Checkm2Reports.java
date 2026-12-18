/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;

/** Default CheckM2 1.0.2 nucleotide report (predictQuality.py, lines 255–321). */
final class Checkm2Reports {
    private Checkm2Reports() { }

    private static final String[] COLUMNS = {
            "Name", "Completeness", "Contamination", "Completeness_Model_Used", "Translation_Table_Used",
            "Coding_Density", "Contig_N50", "Average_Gene_Length", "Genome_Size", "GC_Content",
            "Total_Coding_Sequences", "Total_Contigs", "Max_Contig_Length", "Additional_Notes"
    };
    private static final String HEADER = String.join("\t", COLUMNS);
    private static final String GENERAL = "Gradient Boost (General Model)";
    private static final String SPECIFIC = "Neural Network (Specific Model)";
    private static final BigDecimal NINETY = BigDecimal.valueOf(90);
    private static final BigDecimal FIVE = BigDecimal.valueOf(5);
    private static final BigDecimal HUNDRED = BigDecimal.valueOf(100);
    private static final Pattern DECIMAL = Pattern.compile("-?[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?");
    private static final Pattern INTEGER = Pattern.compile("[0-9]+");
    private static final Pattern LOW_CONFIDENCE = Pattern.compile(
            "Low confidence prediction - substantial \\((?:2[5-9]|[3-9][0-9]|100)%\\) disagreement between completeness prediction models");
    // 4 and 11 are the automatic options. The same schema permits a supplied table.
    private static final Set<Integer> TABLES = Set.of(1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 16,
            21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 33);

    record Row(String name, BigDecimal completeness, BigDecimal contamination, String model,
               int translationTable, BigDecimal codingDensity, long n50, BigDecimal averageGeneLength,
               long genomeSize, BigDecimal gc, long codingSequences, long contigs, long maxContig, String notes) {
        /** P054 numerical comparison on the reported values. Additional evidence is required for MIMAG. */
        boolean strictPair() {
            return completeness.compareTo(NINETY) > 0 && contamination.compareTo(FIVE) < 0;
        }

        private String tsv() {
            // Match pandas quoting of embedded double quotes in a TSV identifier.
            String id = name.contains("\"") ? "\"" + name.replace("\"", "\"\"") + "\"" : name;
            return String.join("\t", id, completeness.toString(), contamination.toString(), model,
                    Integer.toString(translationTable), codingDensity.toString(), Long.toString(n50),
                    averageGeneLength.toString(), Long.toString(genomeSize), gc.toString(),
                    Long.toString(codingSequences), Long.toString(contigs), Long.toString(maxContig),
                    notes, Boolean.toString(strictPair()));
        }
    }

    static List<Row> parse(Path file, List<String> warnings) throws IOException {
        var rows = new ArrayList<Row>();
        var names = new HashSet<String>();
        int low = 0;
        int boundary = 0;
        try (var in = FollowupSupport.textReader(file)) {
            if (!HEADER.equals(in.readLine()))
                throw new IOException("Expected the 14-column CheckM2 1.0.2 quality_report.tsv header. "
                        + "Use the original default nucleotide report without forced models, resume or debug columns.");
            long line = 1;
            for (String text; (text = in.readLine()) != null;) {
                line++;
                try {
                    Row row = parseRow(text);
                    if (!names.add(row.name())) throw new IOException("Duplicate bin name " + row.name());
                    if (!row.notes().equals("None")) low++;
                    if (row.completeness().compareTo(NINETY) == 0 || row.contamination().compareTo(FIVE) == 0)
                        boundary++;
                    rows.add(row);
                } catch (IOException ex) {
                    throw new IOException("CheckM2 quality_report.tsv line " + line + ". " + ex.getMessage(), ex);
                }
            }
        }
        if (rows.isEmpty()) throw new IOException("No CheckM2 rows. Inspect the log for skipped or empty bins.");
        if (low != 0)
            warnings.add("WARNING. CheckM2 flagged " + low + " low-confidence predictions. Inspect Additional_Notes "
                    + "in quality.tsv before interpreting model disagreement.");
        if (boundary != 0)
            warnings.add("WARNING. " + boundary + " bins have a reported value exactly at 90% completeness or "
                    + "5% contamination. The strict pair excludes equality. CheckM2 rounds both scores.");
        return List.copyOf(rows);
    }

    private static Row parseRow(String text) throws IOException {
        String[] f = text.split("\t", -1);
        if (f.length != COLUMNS.length) throw new IOException("Expected 14 tab-separated fields");
        for (int i = 0; i < f.length; i++) {
            if (f[i].isBlank() || f[i].chars().anyMatch(c -> Character.isISOControl(c) || c == '\ufffd'))
                throw new IOException("Empty, control or invalid UTF-8 character in " + COLUMNS[i]);
        }
        String id = f[0];
        if (id.contains("\"")) {
            if (id.length() < 2 || !id.startsWith("\"") || !id.endsWith("\""))
                throw new IOException("Invalid quoting in Name");
            String inner = id.substring(1, id.length() - 1);
            if (inner.replace("\"\"", "").contains("\"")) throw new IOException("Unescaped quote in Name");
            id = inner.replace("\"\"", "\"");
            if (id.isBlank()) throw new IOException("Empty Name");
        }
        if (!GENERAL.equals(f[3]) && !SPECIFIC.equals(f[3]))
            throw new IOException("Unrecognized Completeness_Model_Used");
        long table = positive(f, 4);
        if (table > Integer.MAX_VALUE || !TABLES.contains((int) table))
            throw new IOException("Invalid Translation_Table_Used for CheckM2 1.0.2");
        if (!f[13].equals("None") && !LOW_CONFIDENCE.matcher(f[13]).matches())
            throw new IOException("Unexpected Additional_Notes. Inspect the original prediction warning and version.");
        // Contamination is lower-clipped only. It can exceed 100.
        Row row = new Row(id, decimal(f, 1, HUNDRED), decimal(f, 2, null), f[3], (int) table,
                decimal(f, 5, BigDecimal.ONE), positive(f, 6), decimal(f, 7, null), positive(f, 8),
                decimal(f, 9, BigDecimal.ONE), positive(f, 10), positive(f, 11), positive(f, 12), f[13]);
        if (row.averageGeneLength().signum() == 0) throw new IOException("Expected positive Average_Gene_Length");
        if (row.n50() > row.maxContig() || row.maxContig() > row.genomeSize() || row.contigs() > row.genomeSize())
            throw new IOException("Inconsistent Contig_N50, Max_Contig_Length, Genome_Size or Total_Contigs");
        return row;
    }

    private static long positive(String[] row, int i) throws IOException {
        if (INTEGER.matcher(row[i]).matches()) {
            try {
                long n = Long.parseLong(row[i]);
                if (n > 0) return n;
            } catch (NumberFormatException ignored) {
                // Report the source column below.
            }
        }
        throw new IOException("Expected a positive integer for " + COLUMNS[i]);
    }

    private static BigDecimal decimal(String[] row, int i, BigDecimal max) throws IOException {
        if (DECIMAL.matcher(row[i]).matches()) {
            try {
                BigDecimal n = new BigDecimal(row[i]);
                if (n.signum() >= 0 && (max == null || n.compareTo(max) <= 0) && Double.isFinite(n.doubleValue()))
                    return n;
            } catch (NumberFormatException ignored) {
                // Report the source column below.
            }
        }
        throw new IOException("Invalid " + COLUMNS[i] + ". Expected a finite nonnegative number"
                + (max == null ? "" : " up to " + max));
    }

    static void write(Path stage, List<Row> rows) throws IOException {
        int strict = 0, low = 0, general = 0;
        try (var out = Files.newBufferedWriter(stage.resolve("quality.tsv"), StandardOpenOption.CREATE_NEW)) {
            out.write(HEADER + "\tstrict_pair\n");
            for (Row row : rows) {
                out.write(row.tsv());
                out.write('\n');
                if (row.strictPair()) strict++;
                if (!row.notes().equals("None")) low++;
                if (row.model().equals(GENERAL)) general++;
            }
        }
        Files.writeString(stage.resolve("summary.tsv"), "metric\tvalue\nbins\t" + rows.size()
                + "\nstrict_pair\t" + strict + "\nlow_confidence\t" + low + "\ngeneral_model\t" + general
                + "\nspecific_model\t" + (rows.size() - general) + "\n", StandardOpenOption.CREATE_NEW);
    }
}

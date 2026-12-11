/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.SQLException;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;

/** Projections of Mondrian WDL inputs and cell support for its breakpoint workflow. */
final class MondrianNative {
    private MondrianNative() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !Set.of("--no-config", "--no-log").contains(s)).toArray(String[]::new);
        if (args.length == 0 || Arrays.stream(args).anyMatch(s -> Set.of("help", "--help", "-h").contains(s))) {
            out.println("mondrian manifest --inputs WDL.json [--check-files true|false] --out NEW");
            out.println("mondrian vcf-records --breakpoints CALLS.tsv[.gz] [--delimiter tsv|csv] [--sample-id LABEL] [--missing-rearrangement true] --out NEW");
            out.println("mondrian cell-counts --reads DESTRUCT_READS.tsv[.gz] --out NEW");
            out.println("Use an eight-column headerless read table from the breakpoint task. "
                    + "Cell barcodes must occur in the read comment after :CB_.");
            return 0;
        }
        boolean inventory = args[0].equals("manifest");
        boolean vcf = args[0].equals("vcf-records");
        if (!inventory && !vcf && !args[0].equals("cell-counts")) {
            err.println("FAIL2. Unknown native Mondrian operation. See mondrian --help.");
            return 2;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    inventory ? Set.of("out", "inputs", "check-files") : vcf ? Set.of("out", "breakpoints", "delimiter", "sample-id", "missing-rearrangement") : Set.of("out", "reads"));
            Path input = Path.of(FollowupSupport.required(options, inventory ? "inputs" : vcf ? "breakpoints" : "reads"));
            return VariantScoreAnalysis.execute("Mondrian", args[0], options, out, err, (work, manifest, warnings) -> {
                var before = Files.readAttributes(input, BasicFileAttributes.class);
                if (inventory) {
                    boolean check = FollowupSupport.bool(options, "check-files", false);
                    MondrianNativeManifest.report(input, check, work, manifest, warnings);
                } else if (vcf) {
                    MondrianNativeRecords.write(input, options, work, manifest, warnings);
                } else {
                    count(input, work, manifest, warnings);
                }
                manifest.put("source_input_sha256", FollowupSupport.hash(input));
                var after = Files.readAttributes(input, BasicFileAttributes.class);
                if (before.size() != after.size() || !before.lastModifiedTime().equals(after.lastModifiedTime())) {
                    throw new IOException("Input changed during analysis. Supply a stable copy");
                }
            });
        } catch (RuntimeException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mondrian " + args[0] + " --help.");
            return 2;
        }
    }

    private static final String DELIMITER = ":CB_";
    private static final Set<String> MISSING = Set.of("", "#N/A", "#N/A N/A", "#NA", "-1.#IND",
            "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "n/a", "nan", "null");

    private static void count(Path reads, Path work, Map<String,Object> manifest, List<String> warnings)
            throws SQLException, IOException {
        try {
            Class.forName("org.sqlite.JDBC");
        } catch (ClassNotFoundException e) {
            throw new VariantScoreAnalysis.Unavailable("Use the self-contained OmicsMatic CLI with its SQLite JDBC dependency");
        }
        Path db = work.resolve("dedup.sqlite");
        long rows = 0, filtered = 0, absentFlag = 0, absentPrediction = 0, absentCell = 0, eligible = 0;
        boolean words = false, numeric = false;
        var format = CSVFormat.DEFAULT.builder().setDelimiter('\t').setIgnoreEmptyLines(true).get();
        try (Connection con = DriverManager.getConnection("jdbc:sqlite:" + db); var sql = con.createStatement()) {
            sql.execute("CREATE TABLE reads(prediction INTEGER,cell TEXT,read_id TEXT,PRIMARY KEY(prediction,cell,read_id)) WITHOUT ROWID");
            con.setAutoCommit(false);
            try (var insert = con.prepareStatement("INSERT OR IGNORE INTO reads VALUES(?,?,?)");
                 var source = FollowupSupport.textReader(reads); var parser = format.parse(source)) {
                for (var record : parser) {
                    rows++;
                    if (record.size() != 8) throw new IOException("Read record " + rows + " has " + record.size()
                            + " columns. Supply the original eight-column headerless Mondrian/DeStruct read table");
                    String flag = record.get(7).strip().toLowerCase(Locale.ROOT);
                    if (MISSING.contains(record.get(7))) { absentFlag++; continue; }
                    if (flag.equals("true") || flag.equals("false")) words = true;
                    else if (flag.equals("0") || flag.equals("1")) numeric = true;
                    else throw new IOException("Unknown filtered flag in record " + rows + ". Supply a Boolean or a 0/1 column");
                    if (words && numeric) throw new IOException("Mixed Boolean and numeric filtered flags. Supply one consistent column type");
                    if (flag.equals("true") || flag.equals("1")) { filtered++; continue; }
                    if (MISSING.contains(record.get(0))) { absentPrediction++; continue; }
                    long prediction;
                    try { prediction = Long.parseLong(record.get(0).strip()); }
                    catch (NumberFormatException e) { throw new IOException("Use an integer prediction_id in record " + rows, e); }
                    String comment = record.get(6);
                    int start = comment.indexOf(DELIMITER);
                    if (start < 0) { absentCell++; continue; }
                    int readStart = 0;
                    while (readStart < start && comment.charAt(readStart) == '+') readStart++;
                    int cellStart = start + DELIMITER.length(), end = comment.indexOf(DELIMITER, cellStart);
                    String cell = comment.substring(cellStart, end < 0 ? comment.length() : end);
                    insert.setLong(1, prediction);
                    insert.setString(2, cell);
                    insert.setString(3, comment.substring(readStart, start));
                    insert.addBatch();
                    if (++eligible % 10_000 == 0) insert.executeBatch();
                }
                insert.executeBatch();
            }
            con.commit();
            long groups = 0, unique = 0;
            try (var records = sql.executeQuery("SELECT prediction,cell,COUNT(*) FROM reads GROUP BY prediction,cell ORDER BY prediction,cell");
                 var table = VariantScoreAnalysis.output(work, "cell-counts.tsv", "prediction_id", "cell_id", "read_count")) {
                while (records.next()) {
                    long count = records.getLong(3);
                    table.printRecord(records.getLong(1), records.getString(2), count);
                    unique += count;
                    groups++;
                }
            }
            manifest.put("source_record_count", rows);
            manifest.put("filtered_records", filtered);
            manifest.put("missing_filtered_flag", absentFlag);
            manifest.put("unfiltered_missing_prediction", absentPrediction);
            manifest.put("unfiltered_missing_cell_delimiter", absentCell);
            manifest.put("eligible_records", eligible);
            manifest.put("distinct_supporting_reads", unique);
            manifest.put("duplicate_eligible_records", eligible - unique);
            manifest.put("prediction_cell_groups", groups);
            if (absentCell > 0) warnings.add(absentCell + " unfiltered records had no :CB_ cell delimiter. "
                    + "They do not contribute cell counts. Check the read comments and the original alignment metadata.");
            if (absentFlag + absentPrediction > 0) warnings.add((absentFlag + absentPrediction)
                    + " records had an unavailable filter flag or prediction ID. Review the original read table.");
            if (groups == 0) warnings.add("No prediction-cell groups were found. Verify the source filter flags and cell-tagged read comments.");
        } finally {
            Files.deleteIfExists(db);
        }
    }
}

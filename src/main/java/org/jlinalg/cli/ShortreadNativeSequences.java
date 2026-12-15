/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.sql.Statement;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/** Exact whole-read sequence counts, with a disk-backed merge for complex libraries. */
final class ShortreadNativeSequences implements AutoCloseable {
    // srsort on DNAStringSet compares encoded DNA letters, not printed IUPAC letters.
    static final String SORT_ALPHABET = "ACMGRSVTWYHKDBN-+";
    record Hit(String sequence, long count) { }
    record Summary(List<Hit> top, Map<Long,Long> distribution) { }

    private final Path directory;
    private final int chunkSize;
    private final Map<String, Long> counts = new HashMap<>();
    private Connection db;
    private Path file;

    ShortreadNativeSequences(Path directory, int chunkSize) {
        this.directory = directory;
        this.chunkSize = chunkSize;
    }

    void add(String encoded) throws IOException, SQLException {
        counts.merge(encoded, 1L, Long::sum);
        if (counts.size() >= chunkSize) flush();
    }

    private void flush() throws SQLException, IOException {
        if (counts.isEmpty()) return;
        if (db == null) {
            try {
                Class.forName("org.sqlite.JDBC");
            } catch (ClassNotFoundException missing) {
                throw new SQLException("The SQLite JDBC driver is required for complex FASTQ libraries. Use the packaged OmicsMatic CLI.", missing);
            }
            file = Files.createTempFile(directory, ".shortread-sequences-", ".sqlite");
            db = DriverManager.getConnection("jdbc:sqlite:" + file.toAbsolutePath());
            try (var statement = db.createStatement()) {
                statement.execute("CREATE TABLE sequences (seq TEXT PRIMARY KEY, n INTEGER NOT NULL) WITHOUT ROWID");
            }
            db.setAutoCommit(false);
        }
        try (PreparedStatement merge = db.prepareStatement(
                "INSERT INTO sequences VALUES (?,?) ON CONFLICT(seq) DO UPDATE SET n=n+excluded.n")) {
            for (var entry : counts.entrySet()) {
                merge.setString(1, entry.getKey());
                merge.setLong(2, entry.getValue());
                merge.addBatch();
            }
            merge.executeBatch();
        }
        db.commit();
        counts.clear();
    }

    private static String decode(String encoded) {
        char[] bases = encoded.toCharArray();
        for (int i = 0; i < bases.length; i++) bases[i] = SORT_ALPHABET.charAt(bases[i] - 'A');
        return new String(bases);
    }

    Summary summarize() throws IOException, SQLException {
        List<Hit> top = new ArrayList<>();
        Map<Long,Long> distribution = new TreeMap<>();
        if (db == null) {
            counts.entrySet().stream()
                    .sorted(Map.Entry.<String,Long>comparingByValue(Comparator.reverseOrder())
                            .thenComparing(Map.Entry.comparingByKey()))
                    .limit(50).forEach(e -> top.add(new Hit(decode(e.getKey()), e.getValue())));
            for (long count : counts.values()) distribution.merge(count, 1L, Long::sum);
        } else {
            flush();
            try (Statement statement = db.createStatement();
                 ResultSet rows = statement.executeQuery("SELECT seq,n FROM sequences ORDER BY n DESC,seq LIMIT 50")) {
                while (rows.next()) top.add(new Hit(decode(rows.getString(1)), rows.getLong(2)));
            }
            try (Statement statement = db.createStatement();
                 ResultSet rows = statement.executeQuery("SELECT n,count(*) FROM sequences GROUP BY n")) {
                while (rows.next()) distribution.put(rows.getLong(1), rows.getLong(2));
            }
        }
        return new Summary(top, distribution);
    }

    @Override public void close() throws SQLException, IOException {
        try {
            if (db != null) db.close();
        } finally {
            if (file != null) Files.deleteIfExists(file);
        }
    }
}

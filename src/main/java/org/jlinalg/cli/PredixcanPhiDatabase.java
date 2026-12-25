/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.sql.*;
import java.util.*;
import org.jlinalg.genetics.PredictDb;

/** Project the two tables used by est_phi.R into a fresh, standalone PredictDB. */
final class PredixcanPhiDatabase {
    private PredixcanPhiDatabase() {}

    static void write(Path source, Path dir, Map<String,Double> estimates,
                      Map<String,Object> meta, List<String> warnings) throws IOException {
        PredictDb.requireStandalone(source);
        Path target = dir.resolve("model.db");
        try {
            Class.forName("org.sqlite.JDBC");
            try (Connection con = DriverManager.getConnection("jdbc:sqlite:" + target.toUri().toASCIIString());
                 Statement s = con.createStatement()) {
                s.execute("PRAGMA trusted_schema=OFF");
                try (var attach = con.prepareStatement("ATTACH DATABASE ? AS src")) {
                    attach.setString(1, source.toUri().toASCIIString() + "?mode=ro&immutable=1");
                    attach.execute();
                }
                check(s, "weights", "gene", "varID");
                check(s, "extra", "gene");
                con.setAutoCommit(false);
                populate(con, s, dir, estimates, meta, warnings);
                con.commit();
            }
        } catch (ClassNotFoundException | LinkageError ex) {
            throw missing();
        } catch (SQLException ex) {
            for (Throwable cause = ex; cause != null; cause = cause.getCause()) {
                String text = String.valueOf(cause.getMessage()).toLowerCase(Locale.ROOT);
                if (text.contains("native library") || text.contains("failed to load") || text.contains("unsatisfiedlink"))
                    throw missing();
            }
            throw new IOException("Cannot create the calibrated model. Check the closed SQLite input and free space. "
                    + ex.getMessage(), ex);
        }
        PredictDb.requireStandalone(source);
        PredictDb.requireStandalone(target);
    }

    private static VariantScoreAnalysis.Unavailable missing() {
        return new VariantScoreAnalysis.Unavailable("SQLite unavailable. Use the complete JAR with a supported platform and writable executable temp directory");
    }

    private static void check(Statement s, String table, String... required) throws SQLException, IOException {
        try (ResultSet r = s.executeQuery("PRAGMA src.table_list('" + table + "')")) {
            if (!r.next() || !"table".equals(r.getString("type")))
                throw new IOException("Expected an ordinary PredictDB " + table + " table");
        }
        Set<String> names = new HashSet<>();
        try (ResultSet r = s.executeQuery("PRAGMA src.table_xinfo('" + table + "')")) {
            while (r.next()) {
                if (r.getInt("hidden") != 0) throw new IOException("Supply ordinary stored columns for " + table);
                String col = r.getString("name");
                if (table.equals("extra") && col.equalsIgnoreCase("phi"))
                    throw new IOException("Model already contains extra.phi. Supply the original uncalibrated model");
                names.add(col);
            }
        }
        for (String field : required)
            if (!names.contains(field)) throw new IOException("Missing PredictDB field " + table + "." + field);
    }

    private static void populate(Connection con, Statement s, Path dir, Map<String,Double> estimates,
                                 Map<String,Object> meta, List<String> warnings) throws SQLException, IOException {
        Set<String> unmatched = new LinkedHashSet<>(estimates.keySet());
        int dropped = 0;
        try (var audit = VariantScoreAnalysis.output(dir, "matches.tsv", "gene", "status");
             ResultSet r = s.executeQuery("SELECT gene,typeof(gene) FROM src.extra")) {
            Set<String> seen = new HashSet<>();
            while (r.next()) {
                String id = r.getString(1);
                if (!"text".equals(r.getString(2)) || id.isBlank() || !id.equals(id.strip())
                        || id.chars().anyMatch(Character::isISOControl) || !seen.add(id))
                    throw new IOException("Require unique literal nonempty text IDs in extra.gene");
                boolean match = unmatched.remove(id);
                audit.printRecord(id, match ? "matched" : "model_only");
                if (!match) dropped++;
            }
            for (String id : unmatched) audit.printRecord(id, "estimate_only");
        }
        int matches = estimates.size() - unmatched.size();
        if (matches == 0)
            throw new VariantScoreAnalysis.Unavailable("No matching extra.gene IDs. Check model, tissue and ID versions");
        if (dropped > 0 || !unmatched.isEmpty())
            warnings.add("Partial model match. The inner join drops " + dropped + " annotations and omits "
                    + unmatched.size() + " estimates from model.db. All weights remain. Review matches.tsv before calibration.");
        s.execute("CREATE TEMP TABLE factors (gene TEXT PRIMARY KEY, phi REAL NOT NULL)");
        try (var insert = con.prepareStatement("INSERT INTO temp.factors VALUES (?, ?)")) {
            for (var entry : estimates.entrySet()) {
                insert.setString(1, entry.getKey());
                insert.setDouble(2, entry.getValue());
                insert.addBatch();
            }
            insert.executeBatch();
        }
        s.execute("CREATE TABLE main.extra AS SELECT a.*, f.phi FROM src.extra a "
                + "JOIN temp.factors f ON a.gene COLLATE BINARY = f.gene");
        s.execute("CREATE TABLE main.weights AS SELECT * FROM src.weights");
        s.execute("CREATE INDEX main.metab_model_summary ON extra(gene)");
        s.execute("CREATE INDEX main.weights_snpid ON weights(varID)");
        s.execute("CREATE INDEX main.weights_metabolite ON weights(gene)");
        s.execute("CREATE INDEX main.weights_snpid_metab ON weights(varID,gene)");
        try (var counts = s.executeQuery("SELECT (SELECT count(*) FROM main.extra), (SELECT count(*) FROM main.weights)")) {
            if (!counts.next() || counts.getInt(1) != matches || counts.getLong(2) == 0)
                throw new IOException("Check annotation join and nonempty weights in source model");
            meta.put("retained_weights", counts.getLong(2));
        }
        meta.put("matched_genes", matches);
        meta.put("dropped_annotations", dropped);
        meta.put("unmatched_estimates", unmatched.size());
    }
}

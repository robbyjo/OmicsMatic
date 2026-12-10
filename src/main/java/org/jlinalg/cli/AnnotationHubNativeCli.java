/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.sql.*;
import java.util.*;

public final class AnnotationHubNativeCli {
    private AnnotationHubNativeCli() {}

    public static final String HELP = """
        annotationhub query --catalog annotationhub.sqlite3 [--bioc-version 3.10]
          [--release-date YYYY-MM-DD] [--snapshot YYYY-MM-DD] [--patterns regex-lines.txt]
          [--match all|any] [--ignore-case true|false] [--species NAME --genome BUILD --rdataclass CLASS] --out NEW
        Reads a complete SQLite catalog under the released AnnotationHub 2.18.0 visibility rules.
        For releases other than Bioconductor 3.10, supply their official --release-date.
        annotationhub tx2gene --ensdb human-EnsDb.sqlite [--id-column tx_id_version|tx_id]
          [--ids one-transcript-per-line.txt] --out NEW
        P227 selected versioned Ensembl transcript IDs. tx2gene.tsv is ready for transcript-import.
        """;

    public static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var keys = switch (op) {
                case "query" -> Set.of("catalog","bioc-version","release-date","snapshot","patterns","terms",
                        "match","ignore-case","species","genome","rdataclass","out");
                case "tx2gene" -> Set.of("ensdb","id-column","ids","out");
                default -> throw new IOException("Unknown AnnotationHub native operation " + op);
            };
            var opts = FollowupSupport.options(args, keys);
            return VariantScoreAnalysis.execute("annotationhub", op, opts, out, err, (dir, manifest, warnings) -> {
                String key = op.equals("query") ? "catalog" : "ensdb";
                Path file = input(opts, key);
                // An immutable SQLite reader ignores pending transaction sidecars.
                for (String suffix : List.of("-wal","-journal")) {
                    Path sidecar = Path.of(file.toString() + suffix);
                    if (Files.exists(sidecar) && Files.size(sidecar) != 0)
                        throw new IOException("Active or uncheckpointed SQLite sidecar " + sidecar.getFileName()
                                + ". Supply a stable database snapshot made with SQLite backup");
                }
                manifest.put(key + "_sha256", FollowupSupport.hash(file));
                // The executable JAR combines service descriptors from multiple JDBC providers.
                Class.forName("org.sqlite.JDBC");
                try (var db = DriverManager.getConnection("jdbc:sqlite:" + file.toUri().toASCIIString() + "?mode=ro&immutable=1");
                     var settings = db.createStatement()) {
                    settings.execute("PRAGMA query_only=ON");
                    settings.execute("PRAGMA trusted_schema=OFF");
                    if (op.equals("query")) AnnotationHubNativeQuery.run(db, dir, opts, manifest, warnings);
                    else tx2gene(db, dir, opts, manifest, warnings);
                }
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See annotationhub " + op + " --help.");
            return 2;
        }
    }

    static Path input(Map<String,String> opts, String key) throws IOException {
        String value = opts.get(key);
        if (value == null || value.isBlank()) throw new IOException("Supply --" + key + " FILE");
        Path path = Path.of(value).toRealPath();
        if (!Files.isRegularFile(path)) throw new IOException("Expected a regular file for --" + key);
        return path;
    }

    static List<String> lines(Path path) throws IOException {
        List<String> rows = Files.readAllLines(path);
        if (rows.isEmpty()) throw new IOException("No entries in " + path.getFileName());
        for (String row : rows) {
            if (row.isBlank() || row.indexOf('\t') >= 0 || row.indexOf('\0') >= 0)
                throw new IOException("Expected one nonempty entry per line in " + path.getFileName());
        }
        return rows;
    }

    private static void tx2gene(Connection db, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Map<String,String> metadata = new TreeMap<>();
        Set<String> columns = new HashSet<>();
        try (Statement st = db.createStatement()) {
            try (ResultSet rs = st.executeQuery("SELECT name,value FROM metadata")) {
                while (rs.next()) {
                    if (metadata.putIfAbsent(rs.getString(1),rs.getString(2)) != null)
                        throw new IOException("Duplicate EnsDb metadata field " + rs.getString(1));
                }
            }
            try (ResultSet rs = st.executeQuery("PRAGMA table_info(tx)")) {
                while (rs.next()) columns.add(rs.getString("name"));
            }
        }
        if (!"EnsDb".equals(metadata.get("Db type")) ||
                !("9606".equals(metadata.get("taxonomy_id")) || "Homo sapiens".equals(metadata.get("Organism"))))
            throw new IOException("Expected a human EnsDb with SQLite metadata identifying taxonomy 9606 or Homo sapiens");
        if (metadata.containsKey("taxonomy_id") && !"9606".equals(metadata.get("taxonomy_id")))
            throw new IOException("Conflicting human taxonomy in EnsDb metadata");
        String idColumn = opts.getOrDefault("id-column", "tx_id_version");
        if (!Set.of("tx_id_version","tx_id").contains(idColumn))
            throw new IOException("--id-column must be tx_id_version or tx_id");
        if (!columns.containsAll(Set.of(idColumn,"gene_id","tx_seq_start")))
            throw new IOException("EnsDb tx lacks required " + idColumn + ", gene_id or tx_seq_start. "
                    + "For a database carrying only unversioned IDs use --id-column tx_id");
        manifest.put("ensdb_metadata",metadata);
        manifest.put("transcript_column",idColumn);
        List<String> requested = List.of();
        Set<String> wanted = null;
        if (opts.containsKey("ids")) {
            Path idsFile = input(opts,"ids");
            requested = lines(idsFile);
            wanted = new HashSet<>(requested);
            manifest.put("requested_ids_sha256", FollowupSupport.hash(idsFile));
        }
        Map<String,String> found = new HashMap<>();
        String sort = (columns.contains("seq_name") ? "seq_name," : "") + "tx_seq_start,rowid";
        long scanned = 0;
        try (Statement st = db.createStatement();
             ResultSet rs = st.executeQuery("SELECT " + idColumn + ",gene_id FROM tx ORDER BY " + sort);
             var map = VariantScoreAnalysis.output(dir,"tx2gene.tsv","transcript","gene");
             var author = VariantScoreAnalysis.output(dir,"author-tx2gene.tsv",idColumn,"gene_id")) {
            while (rs.next()) {
                scanned++;
                String tx = rs.getString(1);
                String gene = rs.getString(2);
                if (tx == null || tx.isBlank() || gene == null || gene.isBlank())
                    throw new IOException("Missing transcript or gene ID in ordered EnsDb row " + scanned);
                if (wanted != null && !wanted.contains(tx)) continue;
                String old = found.putIfAbsent(tx,gene);
                if (old != null)
                    throw new IOException("Repeated transcript ID " + tx + " in EnsDb with genes " + old + " and " + gene);
                map.printRecord(tx,gene);
                author.printRecord(tx,gene);
            }
        }
        if (wanted != null) {
            try (var log = VariantScoreAnalysis.output(dir,"matches.tsv","row","transcript","gene","status")) {
                int missing = 0;
                for (int i = 0; i < requested.size(); i++) {
                    String id = requested.get(i);
                    String gene = found.get(id);
                    if (gene == null) missing++;
                    log.printRecord(i+1,id,gene == null ? "" : gene,gene == null ? "unmatched" : "matched");
                }
                manifest.put("unmatched_input_rows",missing);
                if (missing != 0) warnings.add(missing + " input rows had no exact transcript ID. See matches.tsv.");
            }
        }
        manifest.put("ensdb_transcript_rows",scanned);
        manifest.put("mapped_transcripts",found.size());
        if (scanned == 0) warnings.add("The EnsDb tx table contained zero transcripts.");
    }
}

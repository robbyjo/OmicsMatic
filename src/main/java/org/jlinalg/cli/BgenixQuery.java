/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import java.util.regex.Pattern;

/** File-backed selectors avoid the SQLite bound-parameter limit for large marker lists. */
final class BgenixQuery {
    private static final Pattern RANGE = Pattern.compile("([^\\s:]+):([0-9]+)-([0-9]+)");
    private static final String FIELDS =
            "chromosome,position,rsid,number_of_alleles,allele1,allele2,file_start_position,size_in_bytes";
    private BgenixQuery() {}

    private static String selector(Connection db, String key, Path path) throws Exception {
        boolean ranges = key.endsWith("ranges");
        String name = key.replace('-', '_');
        try (var st = db.createStatement()) {
            st.execute("CREATE TEMP TABLE " + name + (ranges
                    ? "(chrom TEXT,lo INTEGER,hi INTEGER,PRIMARY KEY(chrom,lo,hi)) WITHOUT ROWID"
                    : "(marker TEXT PRIMARY KEY) WITHOUT ROWID"));
        }
        try (var reader = FollowupSupport.textReader(path);
                var row = db.prepareStatement("INSERT OR IGNORE INTO " + name
                        + (ranges ? " VALUES(?,?,?)" : " VALUES(?)"))) {
            int n = 0;
            for (String s; (s = reader.readLine()) != null;) {
                s = s.strip();
                if (s.isEmpty()) continue;
                if (ranges) {
                    var m = RANGE.matcher(s);
                    if (!m.matches()) throw new IOException("Use CHR:FROM-TO in --" + key + " for " + s);
                    long lo = Long.parseLong(m.group(2)), hi = Long.parseLong(m.group(3));
                    if (lo > hi || hi > 0xffffffffL) throw new IOException("Invalid interval " + s);
                    row.setString(1, m.group(1));
                    row.setLong(2, lo);
                    row.setLong(3, hi);
                } else {
                    if (s.chars().anyMatch(Character::isWhitespace))
                        throw new IOException("Use one exact identifier per line in --" + key);
                    row.setString(1, s);
                }
                row.executeUpdate();
                ++n;
            }
            if (n == 0) throw new IOException("Empty selector --" + key);
        }
        // Drive sparse range lookups from the selector, using the BGI chromosome/position key.
        return "SELECT " + FIELDS + " FROM " + name + " CROSS JOIN Variant WHERE "
                + (ranges ? "chromosome=chrom AND position BETWEEN lo AND hi" : "rsid=marker");
    }

    static long run(Connection db, BgenixIndex source, Map<String,String> options, Path dir,
            Map<String,Object> manifest, boolean extract) throws Exception {
        db.setAutoCommit(false);
        var include = new ArrayList<String>();
        var exclude = new ArrayList<String>();
        var hashes = new TreeMap<String,String>();
        for (String key : List.of("include-rsids", "include-ranges", "exclude-rsids", "exclude-ranges")) {
            if (!options.containsKey(key)) continue;
            var pin = AnalysisFileSupport.input(options, key);
            (key.startsWith("include") ? include : exclude).add(selector(db, key, pin.path()));
            pin.check();
            hashes.put(key, pin.sha256());
        }
        manifest.put("selector_sha256", hashes);
        if (include.isEmpty()) include.add("SELECT " + FIELDS + " FROM Variant");
        String sql = "SELECT DISTINCT " + FIELDS + " FROM (" + String.join(" UNION ", include) + ")"
                + (exclude.isEmpty() ? "" : " EXCEPT " + String.join(" EXCEPT ", exclude))
                + " ORDER BY chromosome,position,rsid,allele1,allele2,file_start_position";
        long count = 0;
        try (var st = db.createStatement();
                var records = st.executeQuery(sql);
                var table = VariantScoreAnalysis.output(dir, "variants.tsv", FIELDS.split(","));
                var target = extract ? FileChannel.open(dir.resolve("data.bgen"),
                        StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE) : null) {
            if (extract) source.copy(0, source.begin, target);
            while (records.next()) {
                var v = new BgenixIndex.Variant(records.getString(1), records.getLong(2),
                        records.getString(3), records.getInt(4), records.getString(5),
                        records.getString(6), records.getLong(7), records.getLong(8));
                if (++count > source.variants || !v.equals(source.at(v.start())))
                    throw new IOException("Stale BGI entry at " + v.start() + ". Rebuild with bgenix index");
                table.printRecord(v.chrom(), v.pos(), v.rsid(), v.count(), v.first(), v.second(), v.start(), v.size());
                if (extract) source.copy(v.start(), v.size(), target);
            }
            if (hashes.isEmpty() && count != source.variants)
                throw new IOException("Incomplete index. Rebuild with bgenix index");
            if (extract) {
                target.position(8);
                var m = ByteBuffer.allocate(4).order(ByteOrder.LITTLE_ENDIAN).putInt((int)count).flip();
                while (m.hasRemaining()) target.write(m);
            }
        }
        return count;
    }
}

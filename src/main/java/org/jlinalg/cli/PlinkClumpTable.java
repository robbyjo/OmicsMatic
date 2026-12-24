/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.genetics.PlinkBedDataset;

/** Association rows in report order within each physical marker, indexed by BIM ordinal. */
final class PlinkClumpTable {
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Pattern NUMBER = Pattern.compile("[+\\-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+\\-]?\\d+)?");
    private static final Set<String> ABSENT = Set.of(".", "NA", "NaN", "nan", "N/A");
    private static final int LINE_LIMIT = 16 * 1024 * 1024;

    record Row(double p, int file, Row next) {}
    static final class Marker {
        final String id;
        final int chr, bp, ordinal;
        Row rows, best;
        boolean assigned;

        Marker(String id, int chr, int bp, int ordinal) {
            this.id = id;
            this.chr = chr;
            this.bp = bp;
            this.ordinal = ordinal;
        }
    }

    final List<Marker> markers = new ArrayList<>();
    final Map<String,Double> missing = new TreeMap<>();
    long records, unmatched, unavailable, matched, repeats;
    int eligible;

    static PlinkClumpTable read(PlinkBedDataset bed, Path bim, List<Path> files,
            Set<String> extract, PlinkClumpCli.Options options) throws IOException {
        var table = new PlinkClumpTable();
        var ids = new HashMap<String,Marker>();
        var visited = new HashSet<Integer>();
        int priorChr = 0, priorBp = -1, ordinal = 0;
        try (var reader = FollowupSupport.textReader(bim)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] cols = SPACE.split(line.strip());
                if (cols.length != 6) throw new IOException("Expected six BIM fields at marker " + (ordinal + 1));
                String id = cols[1];
                int chr = Integer.parseInt(cols[0].replaceFirst("(?i)^chr", ""));
                int bp = Integer.parseInt(cols[3]);
                if (chr < 1 || chr > 22 || bp < 0 || id.indexOf(',') >= 0)
                    throw new IOException("Use diploid autosomes 1–22, nonnegative BP and comma-free IDs. Check " + id);
                if (priorChr != chr) {
                    if (!visited.add(chr)) throw new IOException("Split chromosome block in BIM at " + id);
                    priorChr = chr;
                    priorBp = -1;
                }
                if (bp < priorBp) throw new IOException("Unsorted BIM coordinates at " + id + ". Sort the entire BED set together");
                priorBp = bp;
                int row = ordinal++;
                if (extract != null && !extract.contains(id)) continue;
                if ((row & 0x3fff) == 0) table.capacity(ids.size());
                var marker = new Marker(id, chr, bp, row);
                if (ids.putIfAbsent(id, marker) != null) throw new IOException("Duplicate BIM ID " + id);
                table.markers.add(marker);
            }
        }
        if (bed != null && bed.variantCount() != ordinal) throw new IOException("Inconsistent BIM row count");
        if (ids.isEmpty()) throw new IOException("No panel markers left. Check --extract against BIM IDs");
        // PLINK reads files in reverse and prepends records. SP2 lists files in ascending order.
        for (int f = files.size(); f > 0; f--)
            table.readReport(files.get(f - 1), f, ids, options);
        table.markers.removeIf(m -> m.rows == null);
        if (table.records == table.unavailable) throw new IOException("No usable association P values. Check the report and --p-field");
        return table;
    }

    // Estimate retained metadata before admitting more rows. Genotypes are read on demand.
    private void capacity(int size) throws IOException {
        long estimated = size * 192L + 40L * matched + 160L * missing.size();
        if (estimated > Runtime.getRuntime().maxMemory() * 0.75)
            throw new IOException("Panel and report metadata exceed the heap budget. Increase -Xmx or process whole chromosomes separately");
    }

    private void readReport(Path path, int file, Map<String,Marker> ids, PlinkClumpCli.Options o)
            throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            int idCol = -1, pCol = -1;
            long line = 0;
            String text;
            while ((text = in.readLine()) != null) {
                line++;
                if (text.isBlank()) continue;
                if (text.length() > LINE_LIMIT) throw new IOException("Oversized report row at " + path + ":" + line);
                if (idCol < 0) {
                    String[] header = SPACE.split(text.strip());
                    idCol = locate(header, o.snpField(), path);
                    pCol = locate(header, o.pField(), path);
                    continue;
                }
                if ((records++ & 0x3fff) == 0) capacity(ids.size());
                var tokens = new StringTokenizer(text);
                String id = null, token = null;
                for (int i = 0; i <= Math.max(idCol, pCol); i++) {
                    if (!tokens.hasMoreTokens()) throw new IOException("Short report row at " + path + ":" + line);
                    String field = tokens.nextToken();
                    if (i == idCol) id = field;
                    if (i == pCol) token = field;
                }
                if (ABSENT.contains(token)) {
                    unavailable++;
                    continue;
                }
                double p = parseProbability(token, path + ":" + line);
                Marker marker = ids.get(id);
                boolean index = (!o.indexFirst() || file == 1) && p <= o.p1();
                if (marker == null) {
                    unmatched++;
                    if (index) missing.merge(id, p, Math::min);
                    continue;
                }
                matched++;
                if (marker.rows != null) {
                    repeats++;
                    if (o.indexFirst() && file == 1 && marker.rows.file == 1)
                        throw new IOException("Duplicate first-file ID with --index-first at " + id
                                + ". Supply one first-file test per marker or disable --index-first");
                }
                marker.rows = new Row(p, file, marker.rows);
                if (index && (marker.best == null || p <= marker.best.p)) {
                    if (marker.best == null) eligible++;
                    marker.best = marker.rows;
                }
            }
            if (idCol < 0) throw new IOException("Missing report header in " + path);
        }
    }

    private static int locate(String[] header, String key, Path path) throws IOException {
        int found = -1;
        for (int i = 0; i < header.length; i++) if (header[i].equals(key)) {
            if (found >= 0) throw new IOException("Duplicate column " + key + " in " + path);
            found = i;
        }
        if (found < 0) throw new IOException("Missing column " + key + " in " + path + ". Set --snp-field and --p-field");
        return found;
    }

    static double parseProbability(String value, String where) throws IOException {
        if (!NUMBER.matcher(value).matches()) throw new IOException("Invalid P value at " + where);
        double p = Double.parseDouble(value);
        if (!Double.isFinite(p) || p < 0 || p > 1)
            throw new IOException("P outside [0,1] at " + where);
        if (p == 0 && new java.math.BigDecimal(value).signum() != 0)
            throw new IOException("P value underflow at " + where + ". Check the original precision");
        return p;
    }
}

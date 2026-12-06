/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import com.google.gson.JsonParser;

/** Reads sample-labelled expression matrices in the Broad GTEx GCT 1.2 and pandas Parquet representations. */
record GtexPrepMatrix(List<String> genes, List<String> samples, double[][] values, GtexPrepNormalization.Storage storage) {
    static BufferedReader reader(Path file) throws IOException {
        var input = Files.newInputStream(file);
        try {
            return new BufferedReader(new InputStreamReader(file.toString().endsWith(".gz") ? new GZIPInputStream(input) : input,
                    StandardCharsets.UTF_8), 1 << 16);
        } catch (IOException e) {
            input.close();
            throw e;
        }
    }

    static GtexPrepMatrix read(Path file, List<String> requested) throws Exception {
        String name = file.toString();
        if (name.endsWith(".parquet")) return parquet(file, requested);
        if (!name.endsWith(".gct") && !name.endsWith(".gct.gz")) throw new IOException("Use .gct, .gct.gz or pandas .parquet for expression matrices: " + file);
        try (var in = reader(file)) {
            in.readLine();
            in.readLine();
            String header = in.readLine();
            if (header == null) throw new IOException("GCT header missing: " + file);
            String[] columns = header.split("\t", -1);
            if (columns.length < 2 || !columns[0].equals("Name")) throw new IOException("GCT needs a Name field and sample columns: " + file);
            List<String> names = new ArrayList<>();
            List<Integer> index = new ArrayList<>();
            Set<String> subset = requested == null ? null : new HashSet<>(requested);
            for (int i = 1; i < columns.length; i++) {
                if (!columns[i].equals("Description") && (subset == null || subset.contains(columns[i]))) {
                    names.add(columns[i]);
                    index.add(i);
                }
            }
            if (requested != null && !new HashSet<>(names).containsAll(requested)) throw new IOException("Sample list contains an ID absent from " + file);
            checkSamples(names);
            int[] selected = index.stream().mapToInt(Integer::intValue).toArray();
            boolean integer = true;
            List<String> genes = new ArrayList<>();
            List<double[]> values = new ArrayList<>();
            for (String line; (line = in.readLine()) != null;) {
                if (line.isEmpty()) continue;
                String[] row = line.split("\t", -1);
                if (row.length != columns.length || row[0].isEmpty()) throw new IOException("Invalid GCT row " + (genes.size() + 4) + " in " + file);
                var data = new double[selected.length];
                for (int j = 0; j < selected.length; j++) {
                    String field = row[selected[j]];
                    data[j] = number(field);
                    if (integer && !integerLiteral(field)) integer = false;
                }
                genes.add(row[0]);
                values.add(data);
            }
            return new GtexPrepMatrix(genes, names, values.toArray(double[][]::new),
                    integer ? GtexPrepNormalization.Storage.INTEGER : GtexPrepNormalization.Storage.DOUBLE);
        }
    }

    private static boolean integerLiteral(String s) {
        int i = s.startsWith("+") || s.startsWith("-") ? 1 : 0;
        if (i == s.length()) return false;
        for (; i < s.length(); i++) if (s.charAt(i) < '0' || s.charAt(i) > '9') return false;
        return true;
    }

    private static double number(String field) throws IOException {
        return switch (field) {
            case "", "NA", "NaN", "nan", "N/A", "n/a", "NULL", "null", "<NA>", "None",
                    "#N/A", "#NA", "#N/A N/A", "-NaN", "-nan", "1.#QNAN", "-1.#QNAN",
                    "1.#IND", "-1.#IND" -> Double.NaN;
            default -> {
                switch (field.toLowerCase(Locale.ROOT)) {
                    case "inf", "+inf", "infinity", "+infinity" -> { yield Double.POSITIVE_INFINITY; }
                    case "-inf", "-infinity" -> { yield Double.NEGATIVE_INFINITY; }
                    default -> {
                        try { yield Double.parseDouble(field); }
                        catch (NumberFormatException e) { throw new IOException("Expression matrix field is not numeric: " + field, e); }
                    }
                }
            }
        };
    }

    private static void checkSamples(List<String> names) throws IOException {
        if (names.isEmpty() || names.contains("") || new HashSet<>(names).size() != names.size())
            throw new IOException("Expression matrix requires nonempty, unique sample columns.");
    }

    private static GtexPrepMatrix parquet(Path file, List<String> requested) throws Exception {
        String path = GtexParquet.literal(file.toAbsolutePath().toString());
        try (var db = GtexParquet.open(); var st = db.createStatement()) {
            String index;
            try (var rs = st.executeQuery("SELECT value FROM parquet_kv_metadata(" + path + ") WHERE decode(key)='pandas'")) {
                if (!rs.next()) throw new IOException("Input Parquet requires a pandas gene index; use GCT or save the DataFrame with its gene index.");
                var axes = JsonParser.parseString(new String(rs.getBytes(1), StandardCharsets.UTF_8)).getAsJsonObject().getAsJsonArray("index_columns");
                if (axes.size() != 1 || !axes.get(0).isJsonPrimitive()) throw new IOException("Expected a single physical pandas gene-ID index in " + file);
                index = axes.get(0).getAsString();
            }
            Map<String,Integer> types = new LinkedHashMap<>();
            try (var rs = st.executeQuery("SELECT * FROM read_parquet(" + path + ") LIMIT 0")) {
                var md = rs.getMetaData();
                for (int i = 1; i <= md.getColumnCount(); i++) types.put(md.getColumnName(i), md.getColumnType(i));
            }
            List<String> names = new ArrayList<>(types.keySet());
            names.remove(index);
            names.remove("Description");
            if (requested != null) {
                if (!index.equals("Name") || !names.containsAll(requested))
                    throw new IOException("Parquet sample subsetting requires a Name index and all requested samples: " + file);
                names = requested;
            }
            checkSamples(names);
            boolean ints = true, floats = true;
            StringJoiner projection = new StringJoiner(", ");
            projection.add(GtexParquet.identifier(index));
            for (String col : names) {
                int type = types.get(col);
                ints &= type == Types.INTEGER || type == Types.BIGINT || type == Types.SMALLINT || type == Types.TINYINT;
                floats &= type == Types.REAL || type == Types.FLOAT;
                projection.add(GtexParquet.identifier(col));
            }
            List<String> genes = new ArrayList<>();
            List<double[]> values = new ArrayList<>();
            try (var rs = st.executeQuery("SELECT " + projection + " FROM read_parquet(" + path + ")")) {
                while (rs.next()) {
                    String gene = rs.getString(1);
                    if (gene == null || gene.isEmpty()) throw new IOException("Missing Parquet gene identifier.");
                    genes.add(gene);
                    double[] row = new double[names.size()];
                    for (int j = 0; j < row.length; j++) {
                        row[j] = rs.getDouble(j + 2);
                        if (rs.wasNull()) { row[j] = Double.NaN; ints = false; }
                    }
                    values.add(row);
                }
            }
            return new GtexPrepMatrix(genes, names, values.toArray(double[][]::new),
                    ints ? GtexPrepNormalization.Storage.INTEGER : floats ? GtexPrepNormalization.Storage.FLOAT : GtexPrepNormalization.Storage.DOUBLE);
        }
    }
}

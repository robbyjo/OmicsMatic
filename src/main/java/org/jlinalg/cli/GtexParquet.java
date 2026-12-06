/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import com.google.gson.GsonBuilder;

/** Parquet transport using the bundled DuckDB driver and pandas' public index metadata. */
final class GtexParquet {
    private GtexParquet() {}

    static Connection open() throws SQLException {
        return DriverManager.getConnection("jdbc:duckdb:");
    }

    static String literal(String s) { return "'" + s.replace("'", "''") + "'"; }
    static String identifier(String s) { return "\"" + s.replace("\"", "\"\"") + "\""; }

    static void write(Connection con, String select, Path out, String pandasJson) throws SQLException, IOException {
        if (Files.exists(out)) throw new FileAlreadyExistsException(out.toString());
        String options = "FORMAT PARQUET, COMPRESSION SNAPPY, KV_METADATA {pandas: " + literal(pandasJson) + "}";
        try (var st = con.createStatement()) {
            st.execute("COPY (" + select + ") TO " + literal(out.toString()) + " (" + options + ")");
        }
    }

    private static Map<String,Object> column(String name, String type) {
        var c = new LinkedHashMap<String,Object>();
        c.put("name",name);
        c.put("field_name",name);
        c.put("pandas_type",type);
        c.put("numpy_type",type.equals("unicode") ? "object" : type);
        c.put("metadata",null);
        return c;
    }

    static void writeAggregation(Path raw, Path out, String annotation, List<String> samples, String index) throws Exception {
        var columns = new ArrayList<String>();
        columns.add(annotation);
        columns.addAll(samples);
        columns.add(index);
        if (new HashSet<>(columns).size() != columns.size())
            throw new IOException("Parquet requires distinct annotation, sample and index column names");
        var folded = new TreeSet<>(String.CASE_INSENSITIVE_ORDER);
        var fields = new ArrayList<String>();
        var select = new ArrayList<String>();
        var metaColumns = new ArrayList<Map<String,Object>>();
        for (int i=0; i<columns.size(); i++) {
            String name = columns.get(i);
            if (!folded.add(name)) throw new IOException("Column names differing only in case need aggregate-rsem-original for Parquet");
            boolean numeric = i>0 && i+1<columns.size();
            fields.add("'c" + i + "': '" + (numeric ? "FLOAT" : "VARCHAR") + "'");
            select.add("c" + i + " AS " + identifier(name));
            metaColumns.add(column(name,numeric ? "float32" : "unicode"));
        }
        var columnIndex = column(null,"unicode");
        columnIndex.put("metadata",Map.of("encoding","UTF-8"));
        var metadata = Map.of("index_columns",List.of(index),"column_indexes",List.of(columnIndex),
                "columns",metaColumns,"creator",Map.of("library","OmicsMatic","version",JLinAlgCli.version()),
                "pandas_version","2.2.3");
        String read = "read_csv(" + literal(raw.toString()) + ", columns={" + String.join(",",fields)
                + "}, delim='\t', header=false, auto_detect=false, parallel=false, max_line_size=134217728)";
        String query = "SELECT " + String.join(",",select) + " FROM " + read;
        try (Connection con = open()) {
            write(con,query,out,new GsonBuilder().serializeNulls().create().toJson(metadata));
        }
    }
}

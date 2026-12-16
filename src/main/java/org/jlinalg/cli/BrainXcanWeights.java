/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** BrainXcan SNP-by-feature tables. Keep only nonzero cells of the selected models. */
final class BrainXcanWeights {
    record Key(String chr, String id) {}
    record Row(String a0, String a1, int[] column, float[] beta) {}
    private static final List<String> META = List.of("snpid","a0","a1","chr");
    final Map<Key,Row> bySnp = new LinkedHashMap<>();
    final List<String> traits;
    final int[] nonzero;
    private final int[] source;
    private final int[] indices;
    private final float[] values;

    private BrainXcanWeights(List<String> header, String requested) throws IOException {
        if (header.size() <= 4 || !header.subList(0,4).equals(META)
                || new HashSet<>(header).size() != header.size() || header.stream().anyMatch(String::isBlank))
            throw new IOException("Expected unique columns snpid, a0, a1, chr, then MRI feature weights");
        List<String> available = new ArrayList<>(header.subList(4,header.size()));
        available.remove("__index_level_0__");
        traits = requested == null ? available : Arrays.asList(requested.split(",",-1));
        if (traits.isEmpty() || !available.containsAll(traits) || traits.contains("indiv")
                || new HashSet<>(traits).size() != traits.size())
            throw new IOException("Choose unique, present feature names excluding indiv");
        source = traits.stream().mapToInt(header::indexOf).toArray();
        nonzero = new int[traits.size()];
        indices = new int[traits.size()];
        values = new float[traits.size()];
    }

    private int cell(int k, int count, float value) throws IOException {
        if (!Float.isFinite(value)) throw new IOException("Invalid model weight for " + traits.get(k));
        if (value == 0) return count;
        indices[count] = k;
        values[count] = value;
        nonzero[k]++;
        return count+1;
    }

    private void add(String chr, String id, String a0, String a1, int count) throws IOException {
        if (id == null || id.isBlank() || id.equals(".") || chr == null || a0 == null || a1 == null
                || !base(a0) || !base(a1) || a0.equals(a1))
            throw new IOException("Expected distinct A/C/G/T SNP alleles and nonempty model keys for " + id);
        var key = new Key(chromosome(chr),id);
        var row = new Row(a0,a1,Arrays.copyOf(indices,count),Arrays.copyOf(values,count));
        if (bySnp.putIfAbsent(key,row) != null) throw new IOException("Duplicate model SNP " + key);
    }

    static boolean base(String value) {
        return value.length() == 1 && "ACGT".indexOf(value.charAt(0)) >= 0;
    }

    static String chromosome(String token) throws IOException {
        String chr = token.startsWith("chr") ? token.substring(3) : token;
        int value = positive(chr,"autosome 1 to 22");
        if (value > 22) throw new IOException("Expected autosome 1 to 22, found " + token);
        return Integer.toString(value);
    }

    static BrainXcanWeights load(Path path, String features) throws Exception {
        BrainXcanWeights w;
        if (path.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".parquet")) {
            if (path.toString().matches(".*[?*\\[\\]].*"))
                throw new IOException("Use a single Parquet path without glob characters");
            try (var con = GtexParquet.open(); var query = con.prepareStatement("select * from read_parquet(?)")) {
                query.setString(1,path.toString());
                try (var data = query.executeQuery()) {
                    var meta = data.getMetaData();
                    List<String> header = new ArrayList<>();
                    for (int i=1; i<=meta.getColumnCount(); i++) header.add(meta.getColumnName(i));
                    w = new BrainXcanWeights(header,features);
                    while (data.next()) {
                        int count = 0;
                        for (int i=0; i<w.source.length; i++) {
                            float v = data.getFloat(w.source[i]+1);
                            if (data.wasNull()) throw new IOException("Missing weight for " + w.traits.get(i));
                            count = w.cell(i,count,v);
                        }
                        w.add(data.getString(4),data.getString(1),data.getString(2),data.getString(3),count);
                    }
                }
            }
        } else {
            try (var rows = open(path,"snpid","a0","a1","chr")) {
                w = new BrainXcanWeights(rows.getHeaderNames(),features);
                for (var row : rows) {
                    String id = field(row,"snpid");
                    int count = 0;
                    for (int i=0; i<w.source.length; i++)
                        count = w.cell(i,count,(float)number(row.get(w.source[i]),w.traits.get(i)));
                    w.add(field(row,"chr"),id,field(row,"a0"),field(row,"a1"),count);
                }
            }
        }
        if (w.bySnp.isEmpty()) throw new IOException("Supply nonempty model weights");
        return w;
    }
}

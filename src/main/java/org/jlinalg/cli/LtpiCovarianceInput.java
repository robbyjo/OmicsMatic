/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Match both axes by identifier. A missing estimate must never become a zero. */
record LtpiCovarianceInput(List<Trait> traits, double[][] genetic, double[][] intercepts,
                           boolean joint, boolean nativeBatch, List<Pin> files) {
    record Trait(String id, double h2, String scale) {}
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();

    static LtpiCovarianceInput read(Map<String,String> opts, Map<String,Object> manifest) throws IOException {
        String pi = FollowupSupport.required(opts,"pi");
        Set<String> inputs = new HashSet<>(opts.keySet());
        inputs.removeAll(Set.of("pi","out"));
        boolean joint = inputs.equals(Set.of("s","i"));
        boolean batch = inputs.equals(Set.of("h2","rg-dir"));
        if (!joint && !batch && !inputs.equals(Set.of("h2","pairs")))
            throw new IOException("Supply --s and --i, or --h2 with exactly one of --pairs and --rg-dir");
        Map<String,Pin> files = new LinkedHashMap<>();
        var names = new LinkedHashMap<String,Trait>();
        LtpiNativeData.Table s = null;
        if (joint) {
            files.put("S", input(opts,"s"));
            files.put("I", input(opts,"i"));
            s = square(files.get("S"),"S");
            for (int i=0; i<s.rows().size(); i++) {
                String id = s.header().get(i+1);
                names.put(id,new Trait(id,number(s.rows().get(i)[i+1],id),"as-supplied"));
            }
        } else {
            files.put("h2",input(opts,"h2"));
            try (var rows = open(files.get("h2").path(),TSV,"trait","h2","scale")) {
                for (var row : rows) {
                    String id = field(row,"trait"), scale = field(row,"scale");
                    if (!scale.equals("observed") && !scale.equals("liability"))
                        throw new IOException("Specify observed or liability scale for " + id);
                    admitted(row);
                    if (names.put(id,new Trait(id,number(field(row,"h2"),id),scale)) != null)
                        throw new IOException("Duplicate heritability for " + id);
                }
            }
        }
        if (names.size()<2 || !names.containsKey(pi))
            throw new IOException("Supply at least two distinct traits including target " + pi);
        var traits = new ArrayList<Trait>();
        traits.add(names.remove(pi));
        traits.addAll(names.values());
        Map<String,Integer> ids = new HashMap<>();
        for (var trait : traits) {
            String id = trait.id();
            if (id.isBlank() || id.equals("NA") || id.contains("\"") ||
                    id.codePoints().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
                throw new IOException("Use nonmissing trait IDs without whitespace, quotes or controls");
            ids.put(id, ids.size());
        }
        int n = ids.size();
        double[][] g = new double[n][n], ce = new double[n][n];
        for (int j=0; j<n; j++) {
            Arrays.fill(g[j],Double.NaN);
            Arrays.fill(ce[j],Double.NaN);
        }
        if (joint) {
            align(s,ids,g,"S");
            align(square(files.get("I"),"I"),ids,ce,"I");
        } else if (batch) {
            Path dir = Path.of(FollowupSupport.required(opts,"rg-dir")).toAbsolutePath().normalize();
            for (String key : List.of("pairs","correlations","diagnostics"))
                files.put(key,Pin.read(dir.resolve(key+".tsv")));
            batch(files,ids,g,ce);
        } else {
            files.put("pairs",input(opts,"pairs"));
            pairs(files.get("pairs"),ids,g,ce);
        }
        manifest.put("input_format",joint ? "S-and-I" : batch ? "rg-batch" : "LDSC-pairs");
        for (var item : files.entrySet()) manifest.put(item.getKey()+"_sha256",item.getValue().sha256());
        return new LtpiCovarianceInput(traits,g,ce,joint,batch,List.copyOf(files.values()));
    }

    private static LtpiNativeData.Table square(Pin file,String label) throws IOException {
        var table = LtpiNativeData.read(file.path(),false);
        if (!table.header().get(0).equals("id") || table.header().size()!=table.rows().size()+1)
            throw new IOException("Expected a square matrix " + label + " with first header id");
        for (int i=0; i<table.rows().size(); i++)
            if (!table.rows().get(i)[0].equals(table.header().get(i+1)))
                throw new IOException("Check row names and order in " + label);
        return table;
    }

    private static void align(LtpiNativeData.Table matrix, Map<String,Integer> ids, double[][] dest,
                              String label) throws IOException {
        int n = ids.size();
        if (matrix.rows().size()!=n) throw new IOException("Different numbers of traits in S and I");
        int[] map = new int[n];
        for (int i=0; i<n; i++) map[i]=index(ids,matrix.header().get(i+1));
        for (int i=0; i<n; i++) {
            for (int j=0; j<=i; j++) {
                double x = number(matrix.rows().get(i)[j+1],label);
                if (x!=number(matrix.rows().get(j)[i+1],label))
                    throw new IOException("Asymmetric " + label + " for " + matrix.header().get(i+1)
                            + " and " + matrix.header().get(j+1));
                dest[map[i]][map[j]] = dest[map[j]][map[i]] = x;
            }
        }
    }

    private static int index(Map<String,Integer> ids,String name) throws IOException {
        Integer id = ids.get(name);
        if (id == null) throw new IOException("Unexpected trait " + name + ". Match trait names exactly");
        return id;
    }

    private static void admitted(CSVRecord row) throws IOException {
        if (row.isMapped("status") && !field(row,"status").equals("OK"))
            throw new IOException("Unadmitted estimate at row " + row.getRecordNumber() + ". Review the LDSC fit");
    }

    private static void pairs(Pin pin, Map<String,Integer> ids, double[][] g, double[][] ce) throws IOException {
        // LDSC's printed summary is whitespace-delimited, whereas prepared exports are TSV.
        boolean whitespace;
        try (var in = FollowupSupport.textReader(pin.path())) {
            String first = in.readLine();
            if (first==null) throw new IOException("Empty pair file");
            whitespace = !first.contains("\t");
        }
        var table = LtpiNativeData.read(pin.path(),whitespace);
        boolean stock = table.header().contains("gcov_int");
        if (stock && table.header().contains("gcov_intercept"))
            throw new IOException("Ambiguous cross-trait intercept columns");
        int left = table.column(stock ? "p1" : "trait1"), right = table.column(stock ? "p2" : "trait2");
        int rg = table.column("rg"), intercept = table.column(stock ? "gcov_int" : "gcov_intercept");
        int status = table.header().indexOf("status");
        for (String[] row : table.rows()) {
            int a = index(ids,row[left]), b = index(ids,row[right]);
            if (a==b || !Double.isNaN(g[a][b])) throw new IOException("Repeated or self pair " + row[left] + " / " + row[right]);
            if (status >= 0 && !row[status].equals("OK")) throw new IOException("Unadmitted pair " + row[left] + " / " + row[right]);
            g[a][b] = g[b][a] = number(row[rg],"rg");
            ce[a][b] = ce[b][a] = number(row[intercept],"gcov_intercept");
        }
    }

    private static void batch(Map<String,Pin> files, Map<String,Integer> ids, double[][] g, double[][] ce)
            throws IOException {
        // Keep the original direction for the three-way join. Reverse duplicates are invalid.
        int[][] key = new int[ids.size()][ids.size()];
        var seen = new HashSet<Integer>();
        try (var rows = open(files.get("pairs").path(),TSV,"trait1","trait2","pair","status","gcov_intercept")) {
            for (var row : rows) {
                admitted(row);
                if (!field(row,"gcov_intercept").equals("free"))
                    throw new IOException("Fixed cross-trait intercept for pair " + field(row,"pair")
                            + ". Fit a free bivariate intercept before using this proxy");
                int a = index(ids,field(row,"trait1")), b = index(ids,field(row,"trait2"));
                int pair = positive(field(row,"pair"),"pair");
                if (a==b || key[a][b]!=0 || key[b][a]!=0 || !seen.add(pair))
                    throw new IOException("Duplicate pair ID, reversed or self pair " + pair);
                key[a][b] = pair;
            }
        }
        for (boolean fit : new boolean[]{false,true}) {
            String table = fit ? "diagnostics" : "correlations";
            String value = fit ? "raw_rg" : "rg";
            try (var rows = open(files.get(table).path(),TSV,"trait1","trait2","pair",value)) {
                for (var row : rows) {
                    int a = index(ids,field(row,"trait1")), b = index(ids,field(row,"trait2"));
                    int pair = positive(field(row,"pair"),"pair");
                    if (key[a][b]!=pair || !Double.isNaN((fit ? ce : g)[a][b]))
                        throw new IOException("Mismatched or duplicate " + table + " row for pair " + pair);
                    double rg = number(field(row,value),value);
                    if (fit) {
                        if (!field(row,"status").equals("OK") || rg!=g[a][b])
                            throw new IOException("Unadmitted or inconsistent LDSC diagnostics for pair " + pair);
                        ce[a][b] = ce[b][a] = number(field(row,"gcov_intercept"),"gcov_intercept");
                    } else {
                        admitted(row);
                        g[a][b] = g[b][a] = rg;
                    }
                }
            }
        }
    }
}

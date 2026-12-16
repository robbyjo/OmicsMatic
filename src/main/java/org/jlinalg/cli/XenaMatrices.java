/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Stream dense Xena matrices. The first occurrence of a repeated source identifier is displayed. */
final class XenaMatrices {
    record Expression(List<String> samples, Map<String,double[]> selected, int featureRows,
                      int duplicateSamples, int duplicateSelectedRows) {}
    record Phenotype(Map<String,String> groups, int duplicateSamples, int duplicateFields) {}
    private XenaMatrices() {}

    static List<String> requested(Map<String,String> options) throws IOException {
        if (options.containsKey("gene")==options.containsKey("genes"))
            throw new IOException("Supply exactly one of --gene and --genes.");
        if (options.containsKey("gene")) return List.of(id(options.get("gene"),"gene"));
        var genes=new LinkedHashSet<String>();
        try (var reader=IbdSegments.reader(Path.of(options.get("genes")))) {
            String line;
            while ((line=reader.readLine())!=null)
                if (!genes.add(id(line,"requested gene"))) throw new IOException("Duplicate requested gene: "+line);
        }
        if (genes.isEmpty()) throw new IOException("Supply at least one gene.");
        return List.copyOf(genes);
    }

    static Expression expression(Path path,List<String> genes) throws IOException {
        try (var reader=IbdSegments.reader(path)) {
            String[] header=header(reader);
            var samples=sampleColumns(header);
            var requested=Set.copyOf(genes);
            var values=new HashMap<String,double[]>();
            int count=0, duplicateRows=0;
            String line;
            while ((line=reader.readLine())!=null) {
                count++;
                int tab=line.indexOf('\t');
                if (tab<1) throw new IOException("Missing feature identifier or tab on expression row "+count);
                String gene=line.substring(0,tab);
                int tabs=1;
                for (int i=tab+1;i<line.length();i++) if (line.charAt(i)=='\t') tabs++;
                if (tabs!=header.length-1) throw new IOException("Wrong number of expression fields on row "+count);
                if (!requested.contains(gene)) continue;
                if (values.containsKey(gene)) { duplicateRows++; continue; }
                String[] cells=line.split("\t",-1);
                double[] row=new double[samples.size()];
                int j=0;
                for (int i:samples.values()) row[j++]=number(cells[i],gene,header[i]);
                values.put(gene,row);
            }
            return new Expression(List.copyOf(samples.keySet()),Map.copyOf(values),count,
                                  header.length-1-samples.size(),duplicateRows);
        }
    }

    private static Map<String,Integer> sampleColumns(String[] header) throws IOException {
        var samples=new LinkedHashMap<String,Integer>();
        for (int i=1;i<header.length;i++) samples.putIfAbsent(id(header[i],"specimen"),i);
        return samples;
    }

    static Phenotype phenotype(Path path,String field,boolean transposed) throws IOException {
        try (var reader=IbdSegments.reader(path)) {
            String[] header=header(reader);
            return transposed ? phenotypeColumns(reader,header,field) : phenotypeRows(reader,header,field);
        }
    }

    private static Phenotype phenotypeRows(BufferedReader reader,String[] header,String field) throws IOException {
        int col=-1,repeats=0;
        for (int i=1;i<header.length;i++) {
            if (header[i].equals(field)) {
                if (col<0) col=i; else repeats++;
            }
        }
        if (field!=null && col<0) throw new IOException("Unknown phenotype field: "+field);
        var groups=new LinkedHashMap<String,String>();
        String line;
        int duplicates=0,row=0;
        while ((line=reader.readLine())!=null) {
            String[] cells=fields(line,header.length,++row,"phenotype");
            if (groups.putIfAbsent(id(cells[0],"phenotype specimen"),col<0 ? "" : cells[col])!=null) duplicates++;
        }
        return new Phenotype(groups,duplicates,repeats);
    }

    private static Phenotype phenotypeColumns(BufferedReader reader,String[] header,String field) throws IOException {
        var samples=sampleColumns(header);
        String[] selected=null;
        int repeats=0,row=0;
        String line;
        while ((line=reader.readLine())!=null) {
            String[] cells=fields(line,header.length,++row,"phenotype");
            if (cells[0].equals(field)) {
                if (selected==null) selected=cells; else repeats++;
            }
        }
        if (field!=null && selected==null) throw new IOException("Unknown phenotype field: "+field);
        var groups=new LinkedHashMap<String,String>();
        for (var entry:samples.entrySet()) groups.put(entry.getKey(),selected==null ? "" : selected[entry.getValue()]);
        return new Phenotype(groups,header.length-1-samples.size(),repeats);
    }

    static Map<String,String> groupFile(Path path) throws IOException {
        var groups=new LinkedHashMap<String,String>();
        try (var reader=IbdSegments.reader(path)) {
            if (!Arrays.equals(header(reader),new String[]{"sample","group"}))
                throw new IOException("Explicit group TSV requires the header sample, group.");
            String line;
            int row=0;
            while ((line=reader.readLine())!=null) {
                String[] cells=fields(line,2,++row,"group map");
                if (groups.putIfAbsent(id(cells[0],"group-map specimen"),cells[1])!=null)
                    throw new IOException("Duplicate specimen in explicit group map: "+cells[0]);
            }
        }
        return groups;
    }

    private static String[] header(BufferedReader reader) throws IOException {
        String line=reader.readLine();
        if (line==null || !line.contains("\t")) throw new IOException("A headered, tab-delimited Xena matrix is required.");
        if (line.startsWith("\uFEFF")) line=line.substring(1);
        return line.split("\t",-1);
    }

    private static String[] fields(String line,int count,int row,String table) throws IOException {
        String[] cells=line.split("\t",-1);
        if (cells.length!=count) throw new IOException("Wrong number of fields on "+table+" row "+row);
        return cells;
    }

    static boolean missing(String s) { return s==null || s.isEmpty() || s.equals("NA"); }

    private static String id(String s,String kind) throws IOException {
        if (s==null || s.isBlank() || s.indexOf('\t')>=0 || s.indexOf('\n')>=0 || s.indexOf('\r')>=0)
            throw new IOException("Invalid or empty "+kind+" identifier.");
        return s;
    }

    private static double number(String s,String gene,String sample) throws IOException {
        if (missing(s)) return Double.NaN;
        try {
            double x=Double.parseDouble(s);
            if (Double.isFinite(x)) return x==0 ? 0 : x;
        } catch (NumberFormatException ignore) {
            // Attach the original identifier and value to the failure.
        }
        throw new IOException("Invalid expression for "+gene+", specimen "+sample+": "+s);
    }
}

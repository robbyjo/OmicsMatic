/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** One fixed complete-case cohort and a sparse roster of positive carrier calls. */
final class LovoInput {
    private LovoInput() {}
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
    record Mask(String gene, String mask) {}
    record Cohort(Map<String,Integer> index, double[] y, double[][] x, int[] group, int levels) {
        int size() { return y.length; }
    }

    private static String id(CSVRecord row, String key) throws IOException {
        String s = field(row,key);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use unpadded " + key + " identifiers on row " + row.getRecordNumber());
        return s;
    }

    static Map<Mask,Set<String>> masks(Path path) throws IOException {
        var masks = new LinkedHashMap<Mask,Set<String>>();
        try (var table = open(path,TSV,"gene","mask","variant")) {
            for (var row : table) {
                var mask = new Mask(id(row,"gene"),id(row,"mask"));
                String variant = id(row,"variant");
                if (variant.equals("ALL") || variant.equals("NA"))
                    throw new IOException("Use a distinct variant identifier. ALL and NA are reserved");
                if (!masks.computeIfAbsent(mask,k -> new LinkedHashSet<>()).add(variant))
                    throw new IOException("Duplicate gene, mask and variant on row " + row.getRecordNumber());
            }
        }
        if (masks.isEmpty()) throw new IOException("Supply at least one gene, mask and variant");
        return masks;
    }

    static Map<String,int[]> calls(Path path, Cohort data, Map<Mask,Set<String>> masks) throws IOException {
        var calls = new LinkedHashMap<String,Set<Integer>>();
        for (var panel : masks.values()) for (String v : panel) calls.computeIfAbsent(v,k -> new HashSet<>());
        try (var table = open(path,TSV,"sample","variant")) {
            if (table.getHeaderNames().size()!=2)
                throw new IOException("Use only sample and variant columns for positive carrier calls");
            for (var row : table) {
                Set<Integer> samples = calls.get(id(row,"variant"));
                Integer index = data.index.get(id(row,"sample"));
                if (samples == null || index == null)
                    throw new IOException("Unknown sample or unlisted variant on carrier row " + row.getRecordNumber());
                if (!samples.add(index))
                    throw new IOException("Duplicate sample and variant on carrier row " + row.getRecordNumber());
            }
        }
        var retained = new HashMap<String,int[]>();
        calls.forEach((v,ix) -> retained.put(v,ix.stream().mapToInt(i -> i).filter(i -> i>=0).toArray()));
        return retained;
    }

    private static boolean missing(String s) { return s.isEmpty() || s.equals("NA") || s.equals("."); }

    static Cohort samples(Path path, String response, String covariates, String batch, boolean binary)
            throws IOException {
        var names = new ArrayList<>(List.of(response));
        if (covariates!=null) names.addAll(List.of(covariates.split(",",-1)));
        var fields = new ArrayList<>(names);
        if (batch!=null) fields.add(batch);
        fields.add("sample");
        if (fields.stream().anyMatch(String::isBlank) || new HashSet<>(fields).size()!=fields.size())
            throw new IOException("Select distinct sample, response, covariate and batch columns");
        var levels = new LinkedHashMap<String,Integer>();
        var index = new HashMap<String,Integer>();
        int n=0, capacity=1024;
        double[][] cols = new double[names.size()][capacity];
        int[] group = new int[capacity];
        try (var table = open(path,TSV,fields.toArray(String[]::new))) {
            for (var row : table) {
                String sample=id(row,"sample");
                if (n==capacity) {
                    capacity = Math.multiplyExact(capacity,2);
                    for (int j=0;j<cols.length;j++) cols[j] = Arrays.copyOf(cols[j],capacity);
                    group = Arrays.copyOf(group,capacity);
                }
                boolean skip = false;
                for (int j=0;j<cols.length;j++) {
                    String value = row.get(names.get(j));
                    if (missing(value)) { skip=true; continue; }
                    double v = number(value,names.get(j));
                    if (binary && j==0 && v!=0 && v!=1)
                        throw new IOException("Use 0 or 1 for a binomial response");
                    cols[j][n] = v;
                }
                if (batch!=null && missing(row.get(batch))) skip=true;
                // Distinct negative IDs let us detect duplicate calls even on excluded rows.
                if (index.putIfAbsent(sample,skip ? -index.size()-1 : n)!=null)
                    throw new IOException("Duplicate sample on row " + row.getRecordNumber());
                if (!skip) {
                    String b = batch==null ? "" : id(row,batch);
                    group[n++] = levels.computeIfAbsent(b,k -> levels.size());
                }
            }
        }
        if (n<=levels.size()+cols.length)
            throw new IOException("Need residual degrees of freedom. Check missing values and covariate count");
        for (int j=0;j<cols.length;j++) cols[j] = Arrays.copyOf(cols[j],n);
        if (Arrays.stream(cols[0]).allMatch(v -> v==cols[0][0]))
            throw new IOException("Response is constant among complete cases");
        return new Cohort(index,cols[0],Arrays.copyOfRange(cols,1,cols.length),Arrays.copyOf(group,n),levels.size());
    }
}

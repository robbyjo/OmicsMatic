/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.xwas.StratifiedLdsc;

/** Ordered reference, regression subset and signed window contributions for matched S-LDSC. */
final class LdscMatchedInputs {
    private static final String[] REF = {"SNP","CHR","BP","MAF","TSS_DISTANCE","COUNTED","POOL"};
    private static final String[] STATS = {"SNP","N","CHISQ","WEIGHT_LD"};
    private static final String[] LD = {"SNP","PARTNER","R2_ADJ"};
    final List<String> ids = new ArrayList<>();
    final List<String> columns;
    final int[] target;
    final double[] maf;
    final long[] distance;
    final boolean[] pool;
    final BitSet counted = new BitSet();
    final BitSet[] annotations;
    final double[] chi, n, weight;
    final double[][] scores;
    private final int[][] partners;
    private final double[][] values;
    long edges;

    LdscMatchedInputs(Path reference, Path statistics, Path ld, List<String> targets) throws IOException {
        var index = new HashMap<String,Integer>();
        var chrom = new ArrayList<Integer>();
        var frequencies = new ArrayList<Double>();
        var distances = new ArrayList<Long>();
        var eligible = new BitSet();
        if (targets.isEmpty() || new HashSet<>(targets).size() != targets.size())
            throw new IOException("Require unique target annotation names");
        try (CSVParser table = AnalysisFileSupport.open(reference, REF)) {
            var header = table.getHeaderNames();
            if (!header.subList(0, REF.length).equals(List.of(REF)))
                throw new IOException("Expected ordered reference header " + String.join(" ", REF));
            columns = List.copyOf(header.subList(REF.length, header.size()));
            if (!columns.containsAll(targets) || columns.size() <= targets.size()
                    || columns.size() > StratifiedLdsc.MAXIMUM_ANNOTATIONS
                    || columns.stream().anyMatch(s -> !s.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*")))
                throw new IOException("Require named binary target columns and at least one baseline column");
            target = targets.stream().mapToInt(columns::indexOf).toArray();
            annotations = new BitSet[columns.size()];
            Arrays.setAll(annotations, j -> new BitSet());
            int lastChr = 0, lastPos = 0;
            for (var row : table) {
                int i = ids.size();
                String id = token(row,"SNP");
                if (index.putIfAbsent(id, i) != null) throw new IOException("Duplicate reference SNP " + id);
                int chr = AnalysisFileSupport.positive(token(row,"CHR"), "CHR");
                int bp = AnalysisFileSupport.positive(token(row,"BP"), "BP");
                if (chr > 22 || chr < lastChr || chr == lastChr && bp < lastPos)
                    throw new IOException("Expected autosomes in genomic order at " + id);
                lastChr = chr;
                lastPos = bp;
                chrom.add(chr);
                ids.add(id);
                frequencies.add(number(row,"MAF"));
                distances.add(Long.parseLong(token(row,"TSS_DISTANCE")));
                if (flag(row,"COUNTED")) counted.set(i);
                if (flag(row,"POOL")) eligible.set(i);
                for (int j = 0; j < annotations.length; j++)
                    if (flag(row, columns.get(j))) annotations[j].set(i);
            }
        }
        if (counted.isEmpty()) throw new IOException("Empty COUNTED reference universe");
        maf = new double[ids.size()];
        distance = new long[ids.size()];
        pool = new boolean[ids.size()];
        for (int i = 0; i < ids.size(); i++) {
            maf[i] = frequencies.get(i);
            distance[i] = distances.get(i);
            pool[i] = eligible.get(i);
        }

        var focus = new ArrayList<Integer>();
        var samples = new ArrayList<Double>();
        var responses = new ArrayList<Double>();
        var weights = new ArrayList<Double>();
        try (CSVParser table = AnalysisFileSupport.open(statistics, STATS)) {
            exact(table, STATS);
            int last = -1;
            for (var row : table) {
                String id = token(row,"SNP");
                int i = index.getOrDefault(id,-1);
                if (i <= last) throw new IOException("Unknown, duplicate or out-of-order regression SNP " + id);
                last = i;
                focus.add(i);
                samples.add(number(row,"N"));
                responses.add(number(row,"CHISQ"));
                weights.add(number(row,"WEIGHT_LD"));
            }
        }
        int count = focus.size();
        if (count == 0 || (long)count * columns.size() > StratifiedLdsc.MAXIMUM_DESIGN_CELLS)
            throw new IOException("Empty or over-capacity partitioned design. Check the full regression population");
        n = samples.stream().mapToDouble(Double::doubleValue).toArray();
        chi = responses.stream().mapToDouble(Double::doubleValue).toArray();
        weight = weights.stream().mapToDouble(Double::doubleValue).toArray();
        scores = new double[count][columns.size()];
        partners = new int[count][];
        values = new double[count][];
        // Build fixed baseline scores once. Retain only partners needed for rescoring.
        var moving = (BitSet)eligible.clone();
        var fixed = new BitSet(columns.size());
        fixed.set(0, columns.size());
        for (int j : target) {
            fixed.clear(j);
            moving.or(annotations[j]);
        }
        try (CSVParser table = AnalysisFileSupport.open(ld, LD)) {
            exact(table, LD);
            var rows = table.iterator();
            CSVRecord row = rows.hasNext() ? rows.next() : null;
            int[] elements = new int[128];
            double[] r2 = new double[128];
            for (int i = 0; i < count; i++) {
                int locus = focus.get(i);
                String id = ids.get(locus);
                int used = 0, last = -1;
                boolean diagonal = false;
                while (row != null && token(row,"SNP").equals(id)) {
                    String partner = token(row,"PARTNER");
                    int k = index.getOrDefault(partner,-1);
                    double value = number(row,"R2_ADJ");
                    if (k <= last || !chrom.get(k).equals(chrom.get(locus)))
                        throw new IOException("Unknown, duplicate, trans or unsorted LD partner " + partner + " for " + id);
                    if (value < -1 || value > 1) throw new IOException("R2_ADJ outside [-1,1] at " + id);
                    last = k;
                    edges++;
                    if (k == locus) {
                        if (value != 1) throw new IOException("Self LD must be 1 at " + id);
                        diagonal = true;
                    }
                    for (int j = fixed.nextSetBit(0); j >= 0; j = fixed.nextSetBit(j+1))
                        if (annotations[j].get(k)) scores[i][j] += value;
                    if (moving.get(k) && value != 0) {
                        if (elements.length == used) {
                            elements = Arrays.copyOf(elements, used * 2);
                            r2 = Arrays.copyOf(r2, used * 2);
                        }
                        elements[used] = k;
                        r2[used++] = value;
                    }
                    row = rows.hasNext() ? rows.next() : null;
                }
                if (!diagonal) throw new IOException("Missing diagonal or incorrect LD row order for " + id);
                partners[i] = Arrays.copyOf(elements, used);
                values[i] = Arrays.copyOf(r2, used);
            }
            if (row != null) throw new IOException("Unexpected additional LD rows after the regression panel");
        }
    }

    void score(int column, BitSet membership) {
        annotations[column] = membership;
        for (int i = 0; i < scores.length; i++) {
            double sum = 0;
            for (int j = 0; j < partners[i].length; j++)
                if (membership.get(partners[i][j])) sum += values[i][j];
            scores[i][column] = sum;
        }
    }

    private static String token(CSVRecord row, String key) throws IOException {
        String value = AnalysisFileSupport.field(row, key);
        if (value.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c))
                || value.equals(".")) throw new IOException("Invalid " + key + " token at row " + row.getRecordNumber());
        return value;
    }

    private static boolean flag(CSVRecord row, String key) throws IOException {
        return switch (token(row, key)) {
            case "1" -> true;
            case "0" -> false;
            default -> throw new IOException(key + " must be 0 or 1 at row " + row.getRecordNumber());
        };
    }

    private static double number(CSVRecord row, String key) throws IOException {
        return AnalysisFileSupport.number(token(row, key), key);
    }

    private static void exact(CSVParser table, String[] header) throws IOException {
        if (!table.getHeaderNames().equals(List.of(header)))
            throw new IOException("Expected columns " + String.join(" ", header));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.PhmTables.*;

/** Exact identifiers and one-based closed gene intervals for MAGMA and scDRS input tables. */
final class MagmaRankInput {
    record Gene(String id, String symbol, String reason, double[] values) {}
    record Interval(String chromosome, int start, int stop) {
        boolean overlaps(Interval region) {
            return chromosome.equals(region.chromosome) && start <= region.stop && region.start <= stop;
        }

        static Interval of(String chromosome, String start, String stop) throws IOException {
            int left = positive(start,"START"), right = positive(stop,"STOP");
            if (right < left || !chromosome.matches("[A-Za-z0-9_.-]+"))
                throw new IOException("Use literal chromosomes and one-based closed gene intervals");
            return new Interval(chromosome,left,right);
        }
    }

    final List<Gene> genes = new ArrayList<>();
    final Map<String,Integer> traits = new TreeMap<>();
    final Set<String> expressed;
    final boolean pvalue;
    final int excluded, unmapped;

    private static String gene(String value) throws IOException {
        if (value.isBlank() || value.matches(".*[\\s,:\"]+.*") || value.equals(".") || value.equals("NA"))
            throw new IOException("Invalid or ambiguous gene ID in .gs output [" + value + "]");
        return value;
    }

    private static String trait(String value) throws IOException {
        if (!value.matches("[A-Za-z0-9][A-Za-z0-9_.-]{0,119}") || Set.of("NA","NaN","NULL","None").contains(value))
            throw new IOException("Use a safe nonmissing scDRS trait label, found [" + value + "]");
        return value;
    }

    private static Set<String> readList(Path file, String column) throws IOException {
        if (file == null) return null;
        var result = new HashSet<String>();
        try (var table = open(file,column)) {
            for (var row : table) {
                String name = field(row,column);
                if (!result.add(column.equals("TRAIT") ? trait(name) : gene(name)))
                    throw new IOException("Repeated " + column + " in " + file);
            }
        }
        if (result.isEmpty()) throw new IOException("Empty " + column + " list");
        return result;
    }

    private static Map<String,String> mapping(Path file) throws IOException {
        var result = new HashMap<String,String>();
        if (file != null) try (var table = open(file,"GENE","SYMBOL")) {
            for (var row : table) {
                String id = gene(field(row,"GENE"));
                if (result.putIfAbsent(id,gene(field(row,"SYMBOL"))) != null)
                    throw new IOException("Repeated mapping for " + id);
            }
        }
        return result;
    }

    private static Map<String,Interval> positions(Path file) throws IOException {
        var result = new HashMap<String,Interval>();
        if (file != null) try (var table = open(file,"GENE","CHR","START","STOP")) {
            for (var row : table) {
                String id = gene(field(row,"GENE"));
                Interval span = Interval.of(field(row,"CHR"),field(row,"START"),field(row,"STOP"));
                if (result.putIfAbsent(id,span) != null) throw new IOException("Repeated coordinates for " + id);
            }
        }
        return result;
    }

    private static String next(BufferedReader in, boolean magma) throws IOException {
        String line;
        while ((line = in.readLine()) != null) {
            if (!line.isBlank() && (!magma || !line.startsWith("#"))) return line;
        }
        return null;
    }

    private static String[] fields(String line, boolean magma) {
        return magma ? line.strip().split("\\s+") : line.split("\t",-1);
    }

    private static double statistic(String value, boolean pvalue) throws IOException {
        if (Set.of("","NA","NaN",".").contains(value)) return Double.NaN;
        double x = number(value,"gene statistic");
        if (pvalue && (x < 0 || x > 1)) throw new IOException("Expected gene P in [0,1]");
        return x == 0 ? 0 : x;
    }

    MagmaRankInput(Map<String,String> options, Map<String,Path> files) throws IOException {
        String format = FollowupSupport.required(options,"format");
        boolean magma = format.equals("magma");
        pvalue = format.equals("pvalue");
        if (!magma && !pvalue && !format.equals("zscore"))
            throw new IOException("Use --format magma, zscore or pvalue");
        if (magma != options.containsKey("trait") || (magma && (files.containsKey("traits") || options.containsKey("header"))))
            throw new IOException("Use --trait only for MAGMA. Matrix inputs use their column names and optional --traits");
        String header = options.getOrDefault("header","explicit");
        if (!Set.of("explicit","implicit").contains(header)) throw new IOException("Invalid matrix header mode");
        boolean implicit = header.equals("implicit");
        boolean map = files.containsKey("mapping"), drop = "drop".equals(options.get("unmapped"));
        if (options.containsKey("unmapped") && (!map || !Set.of("drop","error").contains(options.get("unmapped"))))
            throw new IOException("Use --unmapped error or drop with --mapping only");
        var symbols = mapping(files.get("mapping"));
        var positions = positions(files.get("positions"));
        expressed = readList(files.get("expressed"),"GENE");
        var subset = readList(files.get("traits"),"TRAIT");
        Interval region = null;
        if (options.containsKey("exclude-region")) {
            String[] parts = options.get("exclude-region").split("[:-]",-1);
            if (parts.length != 3 || !options.getOrDefault("build","").matches("[A-Za-z0-9_.-]{1,80}"))
                throw new IOException("Supply --exclude-region CHR:START-STOP and --build BUILD");
            region = Interval.of(parts[0],parts[1],parts[2]);
        }
        if (files.containsKey("positions") != (region != null && !magma))
            throw new IOException("Use --positions exactly when filtering a score matrix by region");
        var ids = new HashSet<String>();
        var used = new HashSet<String>();
        int outside = 0, absent = 0;
        try (var in = FollowupSupport.textReader(files.get("input"))) {
            String first = next(in,magma);
            if (first == null) throw new IOException("Empty gene statistics");
            List<String> names = List.of(fields(first,magma));
            if (names.contains("") || new HashSet<>(names).size() != names.size())
                throw new IOException("Missing or duplicate column labels");
            int width = names.size() + (implicit ? 1 : 0);
            List<Integer> columns = new ArrayList<>();
            if (magma) {
                if (!names.containsAll(List.of("GENE","CHR","START","STOP","ZSTAT")))
                    throw new IOException("Supply MAGMA GENE CHR START STOP ZSTAT columns");
                traits.put(trait(options.get("trait")),0);
                columns.add(names.indexOf("ZSTAT"));
            } else {
                if (!implicit && !names.get(0).equals("GENE")) throw new IOException("Expected first column GENE");
                for (int i = 1; i < width; i++) {
                    String name = names.get(implicit ? i-1 : i);
                    if (subset != null && !subset.contains(name)) continue;
                    traits.put(trait(name),columns.size());
                    columns.add(i);
                }
                if (columns.isEmpty() || subset != null && !traits.keySet().equals(subset))
                    throw new IOException("Check selected trait names and matrix header");
            }
            int idIndex = magma ? names.indexOf("GENE") : 0;
            for (String line; (line = next(in,magma)) != null;) {
                String[] row = fields(line,magma);
                if (row.length != width) throw new IOException("Inconsistent statistics row after " + ids.size() + " genes");
                String id = gene(row[idIndex]);
                if (!ids.add(id)) throw new IOException("Duplicate gene " + id);
                Interval span = magma ? Interval.of(row[names.indexOf("CHR")],row[names.indexOf("START")],
                        row[names.indexOf("STOP")]) : positions.get(id);
                if (region != null && span == null) throw new IOException("Missing coordinates for " + id);
                String symbol = map ? symbols.get(id) : id;
                String reason = "eligible";
                if (region != null && span.overlaps(region)) {
                    reason = "excluded_region";
                    outside++;
                } else if (symbol == null) {
                    if (!drop) throw new IOException("No mapping for " + id + ". Check the namespace or request --unmapped drop");
                    reason = "unmapped";
                    absent++;
                } else if (!used.add(symbol)) throw new IOException("Multiple eligible genes map to " + symbol);
                double[] values = new double[columns.size()];
                for (int j = 0; j < columns.size(); j++) values[j] = statistic(row[columns.get(j)],pvalue);
                genes.add(new Gene(id,symbol,reason,values));
            }
        }
        if (genes.isEmpty()) throw new IOException("No gene rows found");
        excluded = outside;
        unmapped = absent;
    }
}

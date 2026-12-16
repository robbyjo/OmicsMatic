/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Preserve row order and multi-column keys without joining arbitrary values into a single string. */
record StudyStatsTable(Map<String,String> options, List<String> names, List<String> strata,
                       Map<String,double[]> columns, Map<List<String>,int[]> groups, int rows) {
    static List<String> names(String text) throws IOException {
        var result = Arrays.stream(text.split(",",-1)).map(String::strip).toList();
        if (result.stream().anyMatch(String::isBlank) || new HashSet<>(result).size()!=result.size())
            throw new IOException("Use distinct nonempty column names in " + text);
        return result;
    }

    static StudyStatsTable read(Path path, Map<String,String> map, String op) throws IOException {
        var values = new ArrayList<String>();
        String required = switch (op) {
            case "ranknorm", "pcor" -> "values";
            case "ptdt" -> "child mother father";
            case "ptdt-summary" -> "mean se n";
            case "sumz" -> "p";
            case "auc-se" -> "auc positive negative";
            case "fisher" -> "counts";
            case "compare" -> "outcome add";
            case "vqtl" -> "outcome genotype";
            case "pair-meta" -> "effect se";
            default -> throw new IOException("Unknown operation " + op);
        };
        if (map.containsKey("weight") && map.containsKey("sample-size"))
            throw new IOException("Choose either --weight or --sample-size");
        for (String key : required.split(" ")) {
            String field = FollowupSupport.required(map,key);
            if (Set.of("counts","values","add").contains(key)) values.addAll(names(field));
            else values.add(field);
        }
        if (op.equals("fisher") && values.size()!=4) throw new IOException("Supply exactly four counts");
        if (map.containsKey("adjust")) values.addAll(names(map.get("adjust")));
        for (String key : List.of("weight","sample-size")) if (map.containsKey(key)) values.add(map.get(key));
        var by = map.containsKey("by") ? names(map.get("by")) : List.<String>of();
        var fields = new ArrayList<>(values);
        fields.addAll(by);
        if (map.containsKey("id")) fields.add(map.get("id"));
        if (fields.size()!=new HashSet<>(fields).size())
            throw new IOException("Use distinct measurement, ID and grouping columns");
        var data = new LinkedHashMap<String,double[]>();
        for (String key : values) data.put(key,new double[256]);
        var members = new LinkedHashMap<List<String>,List<Integer>>();
        var seen = new HashMap<List<String>,Set<String>>();
        int n=0;
        try (var table = open(path,fields.toArray(String[]::new))) {
            for (var row : table) {
                var key = new ArrayList<String>();
                for (String group : by) key.add(field(row,group));
                if (map.containsKey("id") && !seen.computeIfAbsent(key,k -> new HashSet<>()).add(field(row,map.get("id"))))
                    throw new IOException("Duplicate trio ID in one stratum at row "+(n+1));
                members.computeIfAbsent(key,k -> new ArrayList<>()).add(n);
                for (String name : values) {
                    double[] col = data.get(name);
                    if (col.length==n) data.put(name,col=Arrays.copyOf(col,n*2));
                    double value = number(field(row,name),name+" at row "+(n+1));
                    col[n] = value==0 ? 0 : value;
                }
                n++;
            }
        }
        if (n==0) throw new IOException("Supply at least one data row");
        var indices = new LinkedHashMap<List<String>,int[]>();
        members.forEach((k,v) -> indices.put(k,v.stream().mapToInt(Integer::intValue).toArray()));
        for (String name : values) data.put(name,Arrays.copyOf(data.get(name),n));
        return new StudyStatsTable(map,values,by,data,indices,n);
    }

    double[] column(int index) { return columns.get(names.get(index)); }

    double[] slice(int index,int[] selected) {
        double[] source = column(index);
        return Arrays.stream(selected).mapToDouble(i -> source[i]).toArray();
    }

    VariantScoreAnalysis.TableWriter writer(Path directory,String file,String... header) throws IOException {
        var all = new ArrayList<String>();
        for (String field : strata) all.add("by_"+field);
        all.addAll(List.of(header));
        return VariantScoreAnalysis.output(directory,file,all.toArray(String[]::new));
    }

    static void emit(VariantScoreAnalysis.TableWriter writer,List<String> key,Object... fields) throws IOException {
        var row = new ArrayList<Object>(key);
        row.addAll(Arrays.asList(fields));
        writer.printRecord(row.toArray());
    }
}

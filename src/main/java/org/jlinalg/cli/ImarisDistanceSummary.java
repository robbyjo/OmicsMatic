/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.F;

final class ImarisDistanceSummary {
    private ImarisDistanceSummary() {}
    static final Set<String> OPTIONS = Set.of("input","group","distance","anova","out");
    static final String HELP = """
            imaris summarize-distances --input DISTANCES.tsv[.gz] --out NEW
              [--group group --distance distance_um --anova false|true]
              Preserves signed measurements in micrometres by population. NA distances are counted.
              Optional ordinary one-way ANOVA treats each measured input row as one observation.
            """;

    private static final class Stats {
        long n, missing;
        double mean, m2, min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        void add(double value) {
            if (Double.isNaN(value)) { missing++; return; }
            n++;
            double delta = value-mean;
            mean += delta/n;
            m2 += delta*(value-mean);
            min = Math.min(min,value);
            max = Math.max(max,value);
        }
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts,"input"));
        String group = opts.getOrDefault("group","group");
        String distance = opts.getOrDefault("distance","distance_um");
        if (group.equals(distance)) throw new IOException("Select different group and distance columns");
        String anova = opts.getOrDefault("anova","false");
        if (!anova.equals("false") && !anova.equals("true")) throw new IOException("--anova must be true or false");
        var groups = new LinkedHashMap<String,Stats>();
        var pooled = new Stats();
        long negative = 0;
        try (var table = IntogenTables.open(path,List.of(group,distance))) {
            for (var row : table) {
                if (!row.isConsistent() || row.get(group).isBlank()) throw new IOException("Invalid group or row width at record " + row.getRecordNumber());
                double value = IntogenTables.numeric(row.get(distance));
                if (Double.isInfinite(value)) throw new IOException("Infinite distance at record " + row.getRecordNumber());
                if (value < 0) negative++;
                groups.computeIfAbsent(row.get(group), key -> new Stats()).add(value);
                pooled.add(value);
            }
        }
        if (groups.isEmpty()) throw new IOException("The distance file contains no data rows");
        try (var summary = VariantScoreAnalysis.output(dir,"summary.tsv","group","n","missing","mean_um","sd_um","min_um","max_um")) {
            for (var e : groups.entrySet()) {
                var s = e.getValue();
                summary.printRecord(e.getKey(),s.n,s.missing,s.n>0?s.mean:"NA",s.n>1?Math.sqrt(s.m2/(s.n-1)):"NA",
                                    s.n>0?s.min:"NA",s.n>0?s.max:"NA");
            }
        }
        if (pooled.missing != 0) warnings.add(pooled.missing+" missing distances were excluded from numerical summaries. Review unmatched spots or source blanks.");
        if (negative > 0) warnings.add(negative + " signed values below zero were retained. Check the source distance definition before comparing these measurements to spot-center distances.");
        if (anova.equals("true")) writeAnova(dir,groups.values(),pooled,warnings);
        manifest.put("input_sha256",FollowupSupport.hash(path));
        manifest.put("distance_unit","micrometre");
        manifest.put("negative_values_retained",negative);
        manifest.put("measured",pooled.n);
        manifest.put("missing",pooled.missing);
    }

    private static void writeAnova(Path dir, Collection<Stats> groups, Stats pooled, List<String> warnings) throws IOException {
        int nonempty = 0;
        double within = 0, between = 0;
        for (Stats s : groups) {
            if (s.n == 0) continue;
            nonempty++;
            double difference = s.mean-pooled.mean;
            between += s.n*difference*difference;
            within += s.m2;
        }
        long df1 = nonempty-1L, df2 = pooled.n-nonempty;
        if (!Double.isFinite(between) || !Double.isFinite(within)) throw new IOException("Distance variation exceeds numeric range");
        boolean estimable = df1 > 0 && df2 > 0 && (within > 0 || between > 0);
        try (var tab = VariantScoreAnalysis.output(dir,"anova.tsv","groups","observations","df_between","df_within","ss_between","ss_within","F","p")) {
            if (estimable) {
                double f = within == 0 ? Double.POSITIVE_INFINITY : (between/df1)/(within/df2);
                tab.printRecord(nonempty,pooled.n,df1,df2,between,within,f,Double.isInfinite(f)?0.0:F.cumulative(f,df1,df2,false,false));
            } else {
                tab.printRecord(nonempty,pooled.n,Math.max(0,df1),df2,between,within,"NA","NA");
                warnings.add("One-way ANOVA is undefined. Check the group counts, residual degrees of freedom and variation.");
            }
        }
    }
}

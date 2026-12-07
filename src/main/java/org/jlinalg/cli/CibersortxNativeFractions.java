/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import static org.jlinalg.cli.CibersortxNative.*;

final class CibersortxNativeFractions {
    private CibersortxNativeFractions() {}
    record Mixture(String id, String group, double[] values) {}

    static Map<String,Object> summarize(Map<String,String> opts, Path out) throws IOException {
        Path path = required(opts,"fractions");
        String mode = opts.getOrDefault("mode","relative");
        if (!Set.of("relative","absolute").contains(mode)) throw new IOException("Use --mode relative or absolute");
        boolean absolute = mode.equals("absolute");
        double threshold = opts.containsKey("p-below") ? nonnegative(opts.get("p-below"), "p-below") : Double.NaN;
        if (threshold > 1) throw new IOException("--p-below must be in [0,1]");
        String omnibus = opts.getOrDefault("omnibus","false");
        if (!Set.of("true","false").contains(omnibus)) throw new IOException("--omnibus must be true or false");
        boolean testOmnibus = Boolean.parseBoolean(omnibus);
        String adjustBy=opts.getOrDefault("adjust-by","cell-type");
        if(!Set.of("cell-type","contrast").contains(adjustBy) || (opts.containsKey("adjust-by") && !opts.containsKey("contrasts")))
            throw new IOException("--adjust-by cell-type|contrast requires --contrasts");
        var groups = opts.containsKey("groups") ? mapping(Path.of(opts.get("groups")),"mixture","group") : null;
        if ((testOmnibus || opts.containsKey("contrasts")) && groups == null)
            throw new IOException("Supply --groups for group tests");
        var retained = new ArrayList<Mixture>();
        var seen = new HashSet<String>();
        var types = new ArrayList<String>();
        var retainedByGroup = new LinkedHashMap<String,List<Mixture>>();
        var warnings = new ArrayList<String>();
        int irregularSums = 0, missingFractions = 0, missingP = 0, unavailableP = 0;
        try (var input = reader(path); var result = Files.newBufferedWriter(out.resolve("fractions.tsv"));
             var audit = Files.newBufferedWriter(out.resolve("mixtures.tsv"))) {
            String first = input.readLine();
            if (first == null) throw new IOException("Empty fraction table");
            char delimiter = first.indexOf('\t') >= 0 ? '\t' : ',';
            List<String> header = DelimitedData.parse(first.replaceFirst("^\\uFEFF",""),delimiter,1,path);
            if (header.isEmpty() || !header.get(0).equalsIgnoreCase("Mixture"))
                throw new IOException("First fraction-table column must be Mixture");
            if (header.stream().anyMatch(String::isBlank) || new HashSet<>(header).size()!=header.size())
                throw new IOException("Blank or duplicate fraction-table column");
            var index = new ArrayList<Integer>();
            int pColumn = -1;
            for (int j=1;j<header.size();j++) {
                String label = header.get(j);
                String normalized = label.toLowerCase(Locale.ROOT);
                if (Set.of("p-value","p.value","p value").contains(normalized)) {
                    if (pColumn >= 0) throw new IOException("Ambiguous P-value columns");
                    pColumn = j;
                } else if (normalized.startsWith("absolute score")) {
                    if (!absolute) throw new IOException("Absolute-score column found: specify --mode absolute");
                } else if (!Set.of("rmse","correlation").contains(normalized)) {
                    index.add(j);
                    types.add(label);
                }
            }
            if (types.isEmpty()) throw new IOException("No cell abundance columns supplied");
            if (pColumn<0 && Double.isFinite(threshold)) throw new IOException("P-value column required by --p-below");
            row(result,header.toArray());
            row(audit,"mixture","group","p_value","reported_sum","nonmissing_cell_types","status","p_value_status");
            int lineNumber = 1;
            for (String line; (line=input.readLine())!=null;) {
                List<String> cells = DelimitedData.parse(line,delimiter,++lineNumber,path);
                if(cells.size()!=header.size()) throw new IOException("Incorrect fraction width at row "+lineNumber);
                String id=cells.get(0);
                if(id.isBlank() || !seen.add(id)) throw new IOException("Empty or repeated mixture: " + id);
                String group=groups==null ? "all" : groups.get(id);
                if(group==null || group.isBlank()) throw new IOException("Missing group assignment for mixture: "+id);
                double p = pColumn<0 || missing(cells.get(pColumn)) ? Double.NaN : nonnegative(cells.get(pColumn),"P-value");
                String pStatus=pColumn<0 ? "not_supplied" : Double.isNaN(p) ? "missing" : "available";
                if(p==9999) {
                    unavailableP++;
                    p=Double.NaN;
                    pStatus="original_9999_unavailable";
                }
                if(p>1) throw new IOException("P-value outside [0,1] for "+id);
                double[] values=new double[index.size()];
                int n=0; double sum=0;
                for(int j=0;j<index.size();j++) {
                    String field=cells.get(index.get(j));
                    if(missing(field)) { values[j]=Double.NaN; missingFractions++; continue; }
                    double value=nonnegative(field,"abundance of "+types.get(j)+" in "+id);
                    if(!absolute && value>1) throw new IOException("Relative fraction exceeds one at "+id+", "+types.get(j)+"; check units or --mode absolute");
                    values[j]=value; sum+=value; n++;
                }
                if(!absolute && n==values.length && Math.abs(sum-1)>1e-6) irregularSums++;
                String status="retained";
                if(Double.isFinite(threshold) && !Double.isFinite(p)) { status="missing_p_value"; missingP++; }
                else if(Double.isFinite(threshold) && p>=threshold) status="p_at_or_above_threshold";
                row(audit,id,group,pColumn<0?"NA":cells.get(pColumn),n==values.length?number(sum):"NA",n,status,pStatus);
                if(status.equals("retained")) {
                    var mixture=new Mixture(id,group,values);
                    retained.add(mixture);
                    retainedByGroup.computeIfAbsent(group, g->new ArrayList<>()).add(mixture);
                    row(result,cells.toArray());
                }
            }
            if(seen.isEmpty()) throw new IOException("Fraction table contains no mixtures");
        }
        if(groups!=null && groups.size()>seen.size()) warnings.add("Group assignments without a corresponding mixture: "+(groups.size()-seen.size()));
        if(irregularSums>0) warnings.add("Complete relative rows with |sum - 1| > 1e-6: "+irregularSums+". Reported values are preserved.");
        if(missingFractions>0) warnings.add("Missing source abundances: "+missingFractions+". Summaries use finite observations per cell type.");
        if(unavailableP>0) warnings.add("Original unavailable P-value sentinel 9999 occurred in "+unavailableP+" mixtures; it cannot pass a significance filter.");
        if(missingP>0) warnings.add("Mixtures excluded for missing fit P-value: "+missingP);
        if(retained.isEmpty()) warnings.add("No mixtures passed the requested P-value filter.");
        try(var tab=Files.newBufferedWriter(out.resolve("group-summary.tsv"))) {
            row(tab,"group","cell_type","mixtures","n","mean","sd","median","min","max");
            for(var e:retainedByGroup.entrySet()) for(int j=0;j<types.size();j++) {
                double[] a=values(e.getValue(),j);
                Arrays.sort(a);
                double mean=Arrays.stream(a).average().orElse(Double.NaN);
                double ss=0;
                for(double z:a) ss+=(z-mean)*(z-mean);
                int n=a.length;
                double median=n==0?Double.NaN:(a[(n-1)/2]+a[n/2])/2;
                row(tab,e.getKey(),types.get(j),e.getValue().size(),n,number(mean),
                        number(n>1?Math.sqrt(ss/(n-1)):Double.NaN),number(median),
                        number(n>0?a[0]:Double.NaN),number(n>0?a[n-1]:Double.NaN));
            }
        }
        if(opts.containsKey("contrasts")) CibersortxNativeRanks.contrasts(Path.of(opts.get("contrasts")),
                new HashSet<>(groups.values()),retainedByGroup,types,adjustBy,out);
        if(testOmnibus) CibersortxNativeRanks.omnibus(retainedByGroup,types,out);
        return Map.of("mixtures",seen.size(),"retained_mixtures",retained.size(),
                "cell_types",types,"mode",mode,"groups_with_retained_mixtures",retainedByGroup.size(),
                "incomplete_abundances",missingFractions,"nonunit_relative_sums",irregularSums,"warnings",warnings);
    }

    private static boolean missing(String s) { return s.isEmpty() || s.equals("NA") || s.equals("NaN"); }
    static String number(double v) { return Double.isFinite(v) ? Double.toString(v) : "NA"; }
    static double[] values(List<Mixture> rows, int j) {
        return rows.stream().mapToDouble(x->x.values()[j]).filter(Double::isFinite).toArray();
    }
}

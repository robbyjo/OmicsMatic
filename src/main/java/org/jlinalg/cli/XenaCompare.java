/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

final class XenaCompare {
    static final String HELP="""
            xena compare --expression MATRIX --phenotype MATRIX (--gene NAME | --genes LIST)
              (--group-column EXACT_FIELD | --groups SAMPLE_GROUP_TSV) --out NEW
              [--phenotype-layout samples-by-fields|fields-by-samples]
              [--expression-metadata JSON] [--phenotype-metadata JSON]
            Plain or gzip TSV. Expression rows are features and columns are specimens.
            Join literal specimen identifiers. Values and metadata units are preserved.
            Explicit group TSV header: sample, group. Every included specimen must also occur in the phenotype.
            joined.tsv, unmatched.tsv, features.tsv, groups.tsv and comparisons.tsv retain match and test denominators.
            Raw two-sided Wilcoxon rank-sum p-values; exact for two groups each below 50 without ties,
            otherwise tie-corrected normal with continuity correction. Missing values are excluded per feature.
            """;
    private XenaCompare() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length<=1 || Arrays.asList(args).contains("--help")) { out.print(HELP);return 0; }
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                Set.of("expression","phenotype","gene","genes","group-column","groups","out","phenotype-layout",
                       "expression-metadata","phenotype-metadata"));
            return VariantScoreAnalysis.execute("xena","compare",opts,out,err,
                (work,manifest,warnings)->analyze(opts,work,manifest,warnings));
        } catch (Exception ex) {err.println("FAIL2. "+ex.getMessage());return 2;}
    }

    private static Path input(Map<String,String> opts,String key,Map<String,Object> manifest) throws Exception {
        Path path=Path.of(FollowupSupport.required(opts,key));
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply the --"+key+" file.");
        manifest.put(key+"_sha256",FollowupSupport.hash(path));
        return path;
    }

    private static void metadata(Map<String,String> opts,String key,Map<String,Object> manifest,Path work) throws Exception {
        if (!opts.containsKey(key)) return;
        Path path=input(opts,key,manifest);
        if (!(SimpleJson.parse(Files.readString(path)) instanceof Map<?,?> object))
            throw new IOException("Expected JSON object for --"+key);
        Files.copy(path,work.resolve(key+".json"));
        for (String field:List.of("unit","version","date","label","cohort","type","normalization"))
            if (object.containsKey(field)) manifest.put(key+"_"+field,object.get(field));
    }

    private static void analyze(Map<String,String> opts,Path work,Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        boolean mapped=opts.containsKey("groups");
        if (mapped==opts.containsKey("group-column"))
            throw new IOException("Supply exactly one of --group-column and --groups.");
        String layout=opts.getOrDefault("phenotype-layout","samples-by-fields");
        if (!Set.of("samples-by-fields","fields-by-samples").contains(layout))
            throw new IOException("Unknown phenotype layout: "+layout);
        Path expression=input(opts,"expression",manifest), phenotype=input(opts,"phenotype",manifest);
        if (opts.containsKey("genes")) input(opts,"genes",manifest);
        List<String> genes=XenaMatrices.requested(opts);
        var x=XenaMatrices.expression(expression,genes);
        var p=XenaMatrices.phenotype(phenotype,opts.get("group-column"),layout.equals("fields-by-samples"));
        var source=mapped ? XenaMatrices.groupFile(input(opts,"groups",manifest)) : p.groups();
        metadata(opts,"expression-metadata",manifest,work);
        metadata(opts,"phenotype-metadata",manifest,work);
        if (!manifest.containsKey("expression-metadata_unit"))
            warnings.add("Expression units were not supplied in the source metadata. Values are reported on the input scale.");
        manifest.put("phenotype_layout",layout);
        manifest.put("group_definition",mapped ? "explicit sample/group table" : opts.get("group-column"));
        manifest.put("expression_specimens",x.samples().size());
        manifest.put("phenotype_specimens",p.groups().size());
        manifest.put("expression_feature_rows",x.featureRows());
        manifest.put("matched_specimen_ids",x.samples().stream().filter(p.groups()::containsKey).count());
        manifest.put("expression_duplicate_specimens",x.duplicateSamples());
        manifest.put("expression_duplicate_requested_rows",x.duplicateSelectedRows());
        manifest.put("phenotype_duplicate_specimens",p.duplicateSamples());
        manifest.put("phenotype_duplicate_selected_fields",p.duplicateFields());
        if (x.duplicateSamples()+x.duplicateSelectedRows()+p.duplicateSamples()+p.duplicateFields()>0)
            warnings.add("Repeated source identifiers were found. The first occurrence was used, as in the Xena display.");
        List<String> absent=genes.stream().filter(g->!x.selected().containsKey(g)).toList();
        manifest.put("absent_features",absent);
        if (!absent.isEmpty()) warnings.add("Requested features absent from the expression matrix: "+String.join(", ",absent));
        unmatched(work,x.samples(),p.groups(),source,mapped);
        var groups=new TreeMap<String,List<Integer>>();
        for (int i=0;i<x.samples().size();i++) {
            String s=x.samples().get(i),g=source.get(s);
            if (p.groups().containsKey(s) && !XenaMatrices.missing(g))
                groups.computeIfAbsent(g,k->new ArrayList<>()).add(i);
        }
        if (groups.size()<2) warnings.add("Fewer than two matched nonmissing groups. Check specimen IDs and group definitions.");
        manifest.put("matched_groups",groups.size());
        try (var joined=VariantScoreAnalysis.output(work,"joined.tsv","gene","sample","expression","group","status");
             var features=VariantScoreAnalysis.output(work,"features.tsv","gene","present","expression_samples","nonmissing_expression",
                                                       "matched_group_samples","tested_values");
             var summary=VariantScoreAnalysis.output(work,"groups.tsv","gene","group","matched_samples","n","missing","mean","min","q1","median","q3","max");
             var comparisons=VariantScoreAnalysis.output(work,"comparisons.tsv","gene","group1","group2","n1","n2","U1","p_two_sided","method")) {
            for (String gene:genes) {
                double[] vec=x.selected().get(gene);
                int nonmissing=0, tested=0;
                for (int i=0;i<x.samples().size();i++) {
                    String s=x.samples().get(i),g=source.get(s);
                    double y=vec==null ? Double.NaN : vec[i];
                    String status;
                    if (vec==null) status="feature-absent";
                    else if (!p.groups().containsKey(s)) status="phenotype-absent";
                    else if (!source.containsKey(s)) status="group-map-absent";
                    else if (XenaMatrices.missing(g)) status="group-missing";
                    else if (Double.isNaN(y)) status="expression-missing";
                    else { status="included";tested++; }
                    if (!Double.isNaN(y)) nonmissing++;
                    joined.printRecord(gene,s,num(y),XenaMatrices.missing(g) ? "NA" : g,status);
                }
                int matched=groups.values().stream().mapToInt(List::size).sum();
                features.printRecord(gene,vec!=null,x.samples().size(),nonmissing,matched,tested);
                var observed=new TreeMap<String,double[]>();
                for (var group:groups.entrySet()) {
                    double[] values=vec==null ? new double[0] :
                        group.getValue().stream().mapToDouble(i->vec[i]).filter(Double::isFinite).sorted().toArray();
                    observed.put(group.getKey(),values);
                    summary.printRecord(gene,group.getKey(),group.getValue().size(),values.length,group.getValue().size()-values.length,
                        num(Arrays.stream(values).average().orElse(Double.NaN)),num(XenaRanks.quantile(values,0)),
                        num(XenaRanks.quantile(values,.25)),num(XenaRanks.quantile(values,.5)),num(XenaRanks.quantile(values,.75)),
                        num(XenaRanks.quantile(values,1)));
                }
                for (var a:observed.entrySet()) for (var b:observed.tailMap(a.getKey(),false).entrySet()) {
                    var stat=XenaRanks.compare(a.getValue(),b.getValue());
                    comparisons.printRecord(gene,a.getKey(),b.getKey(),a.getValue().length,b.getValue().length,num(stat.u()),
                                            num(stat.p()),stat.method());
                }
            }
        }
    }

    private static String num(double n) {return Double.isFinite(n) ? Double.toString(n) : "NA";}

    private static void unmatched(Path work,List<String> samples,Map<String,String> phenotype,
                                  Map<String,String> source,boolean mapped) throws IOException {
        var expression=Set.copyOf(samples);
        var union=new LinkedHashSet<>(samples);
        union.addAll(phenotype.keySet());
        if (mapped) union.addAll(source.keySet());
        try (var rows=VariantScoreAnalysis.output(work,"unmatched.tsv","sample","in_expression","in_phenotype",
                                                  "in_group_definition","has_group")) {
            for (String s:union) {
                boolean x=expression.contains(s),p=phenotype.containsKey(s),g=source.containsKey(s);
                boolean valid=!XenaMatrices.missing(source.get(s));
                if (!(x && p && valid)) rows.printRecord(s,x,p,g,valid);
            }
        }
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.ScipyCorrelation;

final class ComplexHeatmapCorrelations {
    private ComplexHeatmapCorrelations() {}
    static final Set<String> OPTIONS=Set.of("input","assay","genes","fdr","shared-genes","out");
    static final String HELP="""
            complexheatmap prepare-correlations --input EFFECTS.tsv[.gz] --assay NAME --out NEW
              P024 fields: assay, dx, ID, estimate, FDR, crossDis_cat (shared or non-shared).
              Optional --shared-genes FILE supplies a gene exclusion list in place of crossDis_cat.
              Optional --genes all-common|either-significant|both-significant [--fdr 0.05].
              Spearman coefficients use paired, non-shared estimates with average ranks for ties.
              raw.tsv preserves undefined correlations. matrix.tsv displays them as zero as in P024.
            """;
    private record Effect(double value, boolean significant, boolean shared) {}
    private static double number(String s,String key) throws IOException {
        if(s.isBlank() || Set.of("NA","NaN",".").contains(s)) return Double.NaN;
        try { double x=Double.parseDouble(s); if(Double.isFinite(x)) return x; }
        catch(NumberFormatException ignored) {}
        throw new IOException("Nonfinite or invalid "+key+" value "+s);
    }
    private static boolean passes(String filter,Effect a,Effect b) {
        return switch(filter) {
            case "all-common" -> true;
            case "either-significant" -> a.significant || b.significant;
            default -> a.significant && b.significant;
        };
    }
    private static double correlation(double[] a,double[] b,int n) {
        if(n<2) return Double.NaN;
        var method=ScipyCorrelation.Method.SPEARMAN;
        var x=new ScipyCorrelation.Column(Arrays.copyOf(a,n),method);
        var y=new ScipyCorrelation.Column(Arrays.copyOf(b,n),method);
        return ScipyCorrelation.test(x,y,Alternative.TWO_SIDED,ScipyCorrelation.Missing.RAISE,"1.10.1").statistic();
    }
    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path file=Path.of(FollowupSupport.required(opts,"input"));
        String assay=FollowupSupport.required(opts,"assay"),filter=opts.getOrDefault("genes","all-common");
        if(!Set.of("all-common","either-significant","both-significant").contains(filter)) throw new IOException("Unknown --genes rule");
        double fdr=FollowupSupport.number(opts,"fdr",0.05);
        if(!(fdr>0 && fdr<=1)) throw new IOException("Set --fdr in (0,1]");
        String digest=FollowupSupport.hash(file);
        Path exclusionFile=opts.containsKey("shared-genes")?Path.of(opts.get("shared-genes")):null;
        var exclude=new HashSet<String>();
        String excludeDigest=null;
        if(exclusionFile!=null) {
            excludeDigest=FollowupSupport.hash(exclusionFile);
            try(var names=FollowupSupport.textReader(exclusionFile)) {
                String s;
                while((s=names.readLine())!=null) if(s.isBlank() || !exclude.add(s)) throw new IOException("Blank or duplicate gene in exclusion list");
            }
        }
        var groups=new LinkedHashMap<String,Map<String,Effect>>();
        long excluded=0,missing=0;
        var format=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        try(var stream=FollowupSupport.textReader(file);var table=format.parse(stream)) {
            var h=table.getHeaderNames();
            if(h.size()!=new HashSet<>(h).size() || !h.containsAll(List.of("assay","dx","ID","estimate","FDR")) || (exclusionFile==null && !h.contains("crossDis_cat")))
                throw new IOException("Expected unique headers including assay, dx, ID, estimate, FDR, crossDis_cat");
            for(var row:table) {
                if(row.size()!=h.size()) throw new IOException("Invalid field count at row "+row.getRecordNumber());
                if(!row.get("assay").equals(assay)) continue;
                String dx=row.get("dx"),gene=row.get("ID"),cat=exclusionFile==null?row.get("crossDis_cat"):(exclude.contains(gene)?"shared":"non-shared");
                if(dx.isBlank() || gene.isBlank() || dx.equals("id") || dx.equals("NA") || gene.equals("NA"))
                    throw new IOException("Invalid gene or disorder identifier");
                if(!Set.of("shared","non-shared").contains(cat)) throw new IOException("Unrecognized crossDis_cat "+cat);
                double estimate=number(row.get("estimate"),"estimate"),q=number(row.get("FDR"),"FDR");
                if(q<0 || q>1) throw new IOException("FDR outside [0,1]");
                boolean shared=cat.equals("shared");
                if(shared) excluded++;
                if(!Double.isFinite(estimate)) missing++;
                var set=groups.computeIfAbsent(dx,k->new LinkedHashMap<>());
                if(set.putIfAbsent(gene,new Effect(estimate,q<fdr,shared))!=null)
                    throw new IOException("Duplicate gene record for "+dx+" / "+gene);
            }
        }
        var labels=new ArrayList<>(groups.keySet());
        if(labels.size()<2) throw new IOException("Require at least two disorders in the selected assay");
        String[] h=new String[labels.size()+1];h[0]="id";
        for(int i=0;i<labels.size();i++) h[i+1]=labels.get(i);
        double[][] rho=new double[labels.size()][labels.size()];
        long undefined=0;
        try(var pairs=VariantScoreAnalysis.output(out,"pairs.tsv","first","second","common_nonshared","paired_for_correlation","rho");
            var annotations=VariantScoreAnalysis.output(out,"annotations.tsv","id","significant_genes","all_significant_genes");
            var raw=VariantScoreAnalysis.output(out,"raw.tsv",h);
            var plot=VariantScoreAnalysis.output(out,"matrix.tsv",h)) {
            for(int i=0;i<labels.size();i++) {
                var left=groups.get(labels.get(i));
                long all=left.values().stream().filter(Effect::significant).count();
                long retained=left.values().stream().filter(v->v.significant && !v.shared).count();
                annotations.printRecord(labels.get(i),retained,all);
                double[] a=new double[left.size()],b=new double[left.size()];
                for(int j=i;j<labels.size();j++) {
                    Map<String,Effect> right=groups.get(labels.get(j));
                    int paired=0,common=0;
                    for(var g:left.entrySet()) {
                        var x=g.getValue();var y=right.get(g.getKey());
                        if(y==null || x.shared || y.shared || !Double.isFinite(x.value) || !Double.isFinite(y.value)) continue;
                        common++;
                        if(!passes(filter,x,y)) continue;
                        a[paired]=x.value;b[paired]=y.value;paired++;
                    }
                    double r=correlation(a,b,paired);rho[i][j]=rho[j][i]=r;
                    if(!Double.isFinite(r)) undefined+=i==j?1:2;
                    pairs.printRecord(labels.get(i),labels.get(j),common,paired,Double.isFinite(r)?Double.toString(r):"NA");
                }
            }
            for(int i=0;i<labels.size();i++) {
                Object[] r=new Object[h.length],p=new Object[h.length];r[0]=p[0]=labels.get(i);
                for(int j=0;j<labels.size();j++) {
                    double v=rho[i][j];r[j+1]=Double.isFinite(v)?Double.toString(v):"NA";p[j+1]=Double.isFinite(v)?v:0d;
                }
                raw.printRecord(r);plot.printRecord(p);
            }
        }
        Files.writeString(out.resolve("colors.tsv"),"value\tcolor\n-1\t#0000ff\n0\t#ffffff\n1\t#ff0000\n");
        if(!digest.equals(FollowupSupport.hash(file))) throw new IOException("Effects input changed during preparation");
        if(exclusionFile!=null) {
            if(!excludeDigest.equals(FollowupSupport.hash(exclusionFile))) throw new IOException("Gene exclusion list changed during preparation");
            manifest.put("shared_genes_sha256",excludeDigest);manifest.put("shared_gene_list_count",exclude.size());
        }
        manifest.put("effect_file_sha256",digest);manifest.put("assay",assay);manifest.put("fdr_strictly_below",fdr);
        manifest.put("gene_rule",filter);manifest.put("input_disorder_order",labels);manifest.put("excluded_shared_records",excluded);
        manifest.put("missing_estimate_records",missing);manifest.put("undefined_display_cells",undefined);
        if(undefined>0) warnings.add(undefined+" undefined correlations appear as zero in matrix.tsv following P024. Use raw.tsv and pairs.tsv for statistical interpretation.");
    }
}

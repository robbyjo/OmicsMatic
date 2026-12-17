/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human count-matrix preprocessing in the paper and the published R014 scripts. */
final class GiottoCli {
    private GiottoCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    giotto prepare --profile PROFILE --counts TSV[.gz] --out NEW
                      Profiles: marrow-script, scrna-paper, visium-script, visium-paper, xenium
                      scrna-paper also needs --mito FILE (one feature ID per line without header)
                      and --mito-layer raw|normalized. The marrow script omits this filter.
                      Use a GENE column followed by unique cells or in-tissue spots, raw integer counts.
                      Output includes normalized.tsv and scaled.tsv. Check cell-filter.tsv and WARNINGS.md.
                      SKIP3 missing input. FAIL2 invalid input. See docs/literature/giotto.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("prepare")) throw new IllegalArgumentException("Choose prepare");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("counts","profile","out","mito","mito-layer"));
            return VariantScoreAnalysis.execute("giotto","prepare",opts,out,err,
                    (dir,m,w)->prepare(opts,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See giotto --help.");
            return 2;
        }
    }

    private record Profile(int minCells, int minFeatures, int scale, String stats) {
        static Profile of(String name) throws IOException {
            return switch (name) {
                case "marrow-script" -> new Profile(100,200,6000,"raw");
                case "scrna-paper" -> new Profile(50,500,6000,"normalized");
                case "visium-script" -> new Profile(20,70,6000,"normalized");
                case "visium-paper" -> new Profile(50,1000,6000,"normalized");
                case "xenium" -> new Profile(3,5,5000,"raw");
                default -> throw new IOException("Choose a named profile in giotto --help");
            };
        }
    }

    private record Feature(String id, int[] cells, int[] counts) {}
    private record Matrix(String[] cells, List<Feature> genes, int[] detected, long[] totals, int inputRows) {}

    private static void id(String key, Set<String> keys) throws IOException {
        if (key.isBlank() || !key.equals(key.strip()) || key.contains("\t") || !keys.add(key))
            throw new IOException("Expected unique nonblank identifiers without outer spaces. Check "+key);
    }

    // The public marrow matrix is wide and sparse. Keep only nonzeros for genes passing the first filter.
    private static Matrix read(Pin pin, Profile profile, Path dir) throws IOException {
        try (var in=FollowupSupport.textReader(pin.path());
             var qc=output(dir,"feature-filter.tsv","GENE","cells_at_least_one","pass")) {
            String line=in.readLine();
            if (line==null || !line.startsWith("GENE\t")) throw new IOException("Use GENE then tab-separated cell IDs");
            String[] cells=line.substring(5).split("\t",-1);
            var ids=new HashSet<String>();
            ids.add("GENE");
            for (String key:cells) id(key,ids);
            int n=cells.length;
            int[] detected=new int[n], ix=new int[n], values=new int[n];
            long[] totals=new long[n];
            var genes=new ArrayList<Feature>();
            ids.clear();
            while ((line=in.readLine())!=null) {
                int pos=line.indexOf('\t');
                if (pos<1) throw new IOException("Missing gene or counts on line "+(ids.size()+2));
                String key=line.substring(0,pos);
                id(key,ids);
                int nz=0;
                for (int i=0;i<n;i++) {
                    int from=pos+1;
                    pos=line.indexOf('\t',from);
                    if ((i==n-1)!=(pos==-1)) throw new IOException("Wrong column count for "+key);
                    if (pos<0) pos=line.length();
                    if (pos-from==1 && line.charAt(from)=='0') continue;
                    int value;
                    try {
                        if (pos==from || line.charAt(from)<'0' || line.charAt(from)>'9') throw new NumberFormatException();
                        value=Integer.parseInt(line,from,pos,10);
                    } catch (NumberFormatException e) {
                        throw new IOException("Expected nonnegative integer counts for "+key+" in "+cells[i]);
                    }
                    if (value>0) {
                        ix[nz]=i;
                        values[nz++]=value;
                    }
                }
                boolean pass=nz>=profile.minCells;
                qc.printRecord(key,nz,pass);
                if (pass) {
                    genes.add(new Feature(key,Arrays.copyOf(ix,nz),Arrays.copyOf(values,nz)));
                    for (int j=0;j<nz;j++) {
                        detected[ix[j]]++;
                        totals[ix[j]]+=values[j];
                    }
                }
            }
            if (genes.isEmpty()) throw new IOException("No features meet the minimum cell count. Check the profile and raw matrix");
            return new Matrix(cells,genes,detected,totals,ids.size());
        }
    }

    private static Set<String> mitochondria(Map<String,String> o,Map<String,Object> m,
                                             List<String> w,Matrix x,String name) throws IOException {
        var selected=new HashSet<String>();
        if (!name.equals("scrna-paper")) {
            if (o.containsKey("mito") || o.containsKey("mito-layer"))
                throw new IOException("Mitochondrial filtering is available only for scrna-paper");
            return selected;
        }
        if (!o.containsKey("mito")) throw new VariantScoreAnalysis.Unavailable("Supply --mito with curated feature IDs");
        if (!Set.of("normalized","raw").contains(o.getOrDefault("mito-layer","")))
            throw new IOException("Choose --mito-layer raw or normalized explicitly");
        Pin p=input(o,"mito");
        try (var in=FollowupSupport.textReader(p.path())) {
            for (String line;(line=in.readLine())!=null;) id(line,selected);
        }
        p.check();
        int requested=selected.size();
        selected.retainAll(x.genes.stream().map(Feature::id).collect(java.util.stream.Collectors.toSet()));
        if (selected.isEmpty()) throw new IOException("No mitochondrial IDs survived feature filtering. Check ID conventions");
        if (selected.size()!=requested) w.add((requested-selected.size())+" mitochondrial IDs absent after feature filtering.");
        m.put("mito_sha256",p.sha256());
        m.put("mito_matches",selected.size());
        m.put("mito_layer",o.get("mito-layer"));
        w.add("The paper does not specify the mitochondrial list or measurement layer. Check those choices and percentages in cell-filter.tsv.");
        return selected;
    }

    private static void prepare(Map<String,String> o, Path dir, Map<String,Object> m, List<String> w) throws IOException {
        var name=FollowupSupport.required(o,"profile");
        var profile=Profile.of(name);
        Pin pin=input(o,"counts");
        Matrix x=read(pin,profile,dir);
        var mito=mitochondria(o,m,w,x,name);
        int[] pos=new int[x.cells.length];
        int n=0;
        for (int i=0;i<x.cells.length;i++) pos[i]=x.detected[i]>=profile.minFeatures?n++:-1;
        if (n==0) throw new IOException("No cells pass after feature filtering. Check matrix and profile");
        int g=x.genes.size();
        if (8L*n*g>Runtime.getRuntime().maxMemory()/2)
            throw new IOException("Increase the Java heap for "+g+" by "+n+" retained values");
        double[][] expr=new double[g][n];
        double[] mt=new double[n], sum=new double[n];
        boolean useRaw="raw".equals(o.get("mito-layer"));
        for (int j=0;j<g;j++) {
            var gene=x.genes.get(j);
            boolean isMt=mito.contains(gene.id);
            for (int k=0;k<gene.cells.length;k++) {
                int c=gene.cells[k], p=pos[c];
                if (p<0) continue;
                double raw=gene.counts[k];
                expr[j][p]=Math.log(1+raw/x.totals[c]*profile.scale)/Math.log(2);
                double value=useRaw?raw:expr[j][p];
                sum[p]+=value;
                if (isMt) mt[p]+=value;
            }
        }
        boolean[] keep=new boolean[n];
        var names=new ArrayList<String>();
        names.add("GENE");
        try (var table=output(dir,"cell-filter.tsv","cell","features_at_least_one","library","mito_percent","decision")) {
            for (int i=0;i<pos.length;i++) {
                int k=pos[i];
                double pct=k<0 || mito.isEmpty()?Double.NaN:Math.rint((mt[k]/sum[k]*100)*100)/100;
                String why=k<0?"low_features":pct>15?"mitochondrial":"keep";
                if (why.equals("keep")) {
                    keep[k]=true;
                    names.add(x.cells[i]);
                }
                table.printRecord(x.cells[i],x.detected[i],x.totals[i],Double.isNaN(pct)?"NA":pct,why);
            }
        }
        if (names.size()==1) throw new IOException("No cells survive mitochondrial filtering. Check the list and measurement layer");
        statistics(dir,x,pos,expr,keep,names.size()-1,profile,w);
        String[] header=names.toArray(String[]::new);
        writeMatrix(dir,"normalized.tsv",x,expr,keep,header);
        long invalid=standardize(expr);
        if (invalid>0) w.add(invalid+" undefined scaled values before mitochondrial subsetting. A constant feature can propagate NaN across cells. Check scaled.tsv before dimensionality reduction.");
        writeMatrix(dir,"scaled.tsv",x,expr,keep,header);
        pin.check();
        if (name.startsWith("visium")) w.add("Use only in-tissue spots. Confirm the supplied columns match the intended tissue.");
        if (name.equals("marrow-script") || name.equals("scrna-paper"))
            w.add("The released human marrow script uses 100 cells and 200 features with no mitochondrial filter. The paper reports 50 and 500 with a 15% limit. Review --profile.");
        if (name.endsWith("paper")) w.add("Statistics use normalized expression by Giotto default. The paper does not identify that layer.");
        m.put("profile",name);
        m.put("counts_sha256",pin.sha256());
        m.put("input_features",x.inputRows);
        m.put("input_cells",x.cells.length);
        m.put("min_cells",profile.minCells);
        m.put("min_features",profile.minFeatures);
        m.put("scale_factor",profile.scale);
        m.put("statistics_layer",profile.stats);
        m.put("retained_features",g);
        m.put("cells_before_mito",n);
        m.put("retained_cells",names.size()-1);
        m.put("undefined_before_mito",invalid);
    }

    private static void statistics(Path dir,Matrix x,int[] pos,double[][] expr,boolean[] keep,
                                   int count,Profile profile,List<String> w) throws IOException {
        int g=x.genes.size(), empty=0;
        boolean raw=profile.stats.equals("raw");
        double[] totals=new double[keep.length];
        try (var ft=output(dir,"features.tsv","feats","nr_cells","perc_cells","total_expr","mean_expr","mean_expr_det");
             var ct=output(dir,"cells.tsv","cells","nr_feats","perc_feats","total_expr")) {
            for (int j=0;j<g;j++) {
                var gene=x.genes.get(j);
                double total=0;
                int hits=0;
                for (int i=0;i<gene.cells.length;i++) {
                    int k=pos[gene.cells[i]];
                    if (k<0 || !keep[k]) continue;
                    double value=raw?gene.counts[i]:expr[j][k];
                    total+=value;
                    totals[k]+=value;
                    hits++;
                }
                if (hits==0) empty++;
                ft.printRecord(gene.id,hits,(double)hits/count*100,total,total/count,total/hits);
            }
            for (int i=0;i<pos.length;i++) {
                int k=pos[i];
                if (k>=0 && keep[k]) ct.printRecord(x.cells[i],x.detected[i],(double)x.detected[i]/g*100,totals[k]);
            }
        }
        if (empty>0) w.add(empty+" retained features became undetected after cell filtering. Their detected means are NaN.");
    }

    private static void writeMatrix(Path dir,String name,Matrix x,double[][] values,
                                    boolean[] keep,String[] header) throws IOException {
        try (var table=output(dir,name,header)) {
            for (int j=0;j<values.length;j++) {
                Object[] row=new Object[header.length];
                row[0]=x.genes.get(j).id;
                int h=1;
                for (int k=0;k<keep.length;k++) if (keep[k]) row[h++]=values[j][k];
                table.printRecord(row);
            }
        }
    }

    // GiottoClass standardise_flex uses sample variance, first across cells then across features.
    private static long scale(double[] x) {
        double mean=Arrays.stream(x).sum()/x.length,ss=0;
        for (int i=0;i<x.length;i++) {
            x[i]-=mean;
            ss+=x[i]*x[i];
        }
        long bad=0;
        double norm=Math.sqrt(ss),factor=Math.sqrt(x.length-1);
        for (int i=0;i<x.length;i++) {
            x[i]=x[i]/norm*factor;
            if (!Double.isFinite(x[i])) bad++;
        }
        return bad;
    }

    private static long standardize(double[][] x) {
        for (double[] row:x) scale(row);
        double[] col=new double[x.length];
        long undefined=0;
        for (int i=0;i<x[0].length;i++) {
            for (int j=0;j<x.length;j++) col[j]=x[j][i];
            undefined+=scale(col);
            for (int j=0;j<x.length;j++) x[j][i]=col[j];
        }
        return undefined;
    }
}

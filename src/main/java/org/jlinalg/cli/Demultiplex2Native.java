/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.mrpresso.MrPressoRandom;

/** Native classification of prefiltered, measured sample-tag UMI count matrices. */
final class Demultiplex2Native {
    static final String HELP="""
            demultiplex2 classify --input CELLS_BY_TAG.tsv[.gz] --out NEW
              [--init-cos-cut 0.5 --prob-cut 0.5 --max-iter 30 --converge-threshold 0.001]
              [--min-cell-fit 10 --max-cell-fit 10000 --min-quantile-fit 0.05 --max-quantile-fit 0.95 --seed 1]
              First header is cell, followed by at least two unique sample-tag names. Supply observed nonnegative integer UMIs.
              Outputs assignments, tag-positive posteriors, Pearson residuals, negative coefficients and both fitted models.
            """;
    private static final Set<String> KEYS=Set.of("input","out","init-cos-cut","prob-cut","max-iter","converge-threshold",
            "min-cell-fit","max-cell-fit","min-quantile-fit","max-quantile-fit","seed");
    private Demultiplex2Native() {}
    private record Panel(List<String> tags,List<String> cells,int[][] counts,int[] totals,List<String> zero) {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 || Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),KEYS);
            return VariantScoreAnalysis.execute("demultiplex2","classify",options,out,err,(dir,m,w)->analyze(options,dir,m,w));
        } catch (Exception ex) {err.println("FAIL2. "+ex.getMessage());return 2;}
    }

    private static Panel read(Path file) throws IOException {
        try (var in=FollowupSupport.textReader(file)) {
            String line=in.readLine();
            if (line==null) throw new IOException("Empty sample-tag matrix");
            String[] header=line.split("\\t",-1);
            if (header.length<3 || !header[0].equals("cell")) throw new IOException("Header must start with cell followed by at least two sample tags");
            var tags=List.copyOf(Arrays.asList(header).subList(1,header.length));
            if (tags.stream().anyMatch(String::isBlank) || new HashSet<>(Arrays.asList(header)).size()!=header.length)
                throw new IOException("Sample tag names must be nonempty and unique");
            var seen=new HashSet<String>();var cells=new ArrayList<String>();var zero=new ArrayList<String>();
            var rows=new ArrayList<int[]>();var totals=new ArrayList<Integer>();
            while ((line=in.readLine())!=null) {
                if (line.isBlank()) continue;
                String[] f=line.split("\\t",-1);
                if (f.length!=header.length || f[0].isBlank() || !seen.add(f[0])) throw new IOException("Invalid, duplicate or ragged cell row");
                int[] row=new int[tags.size()];long sum=0;
                for (int j=0;j<row.length;j++) {
                    try {row[j]=Integer.parseInt(f[j+1]);}
                    catch (NumberFormatException ex) {throw new IOException("Expected integer UMI for "+f[0]+" / "+tags.get(j),ex);}
                    if (row[j]<0) throw new IOException("Negative UMI for "+f[0]+" / "+tags.get(j));
                    sum+=row[j];
                }
                if (sum>Integer.MAX_VALUE) throw new IOException("Cell UMI sum exceeds the supported integer range: "+f[0]);
                if (sum==0) {zero.add(f[0]);continue;}
                cells.add(f[0]);rows.add(row);totals.add((int)sum);
            }
            if (cells.isEmpty()) throw new IOException("No cells with nonzero tag counts remain");
            return new Panel(tags,cells,rows.toArray(int[][]::new),totals.stream().mapToInt(Integer::intValue).toArray(),zero);
        }
    }
    /**
     * For a single column, LAPACK's Householder step combines the first element
     * with the norm of the remaining elements. Its rounding matters at the
     * source program's strict cosine threshold. Count totals fit in an int.
     */
    static double tagVectorNorm(int[] counts) {
        double tailSquares = 0;
        for (int i = 1; i < counts.length; i++) {
            tailSquares += (double) counts[i] * counts[i];
        }
        double tail = Math.sqrt(tailSquares);
        double large = Math.max(counts[0], tail);
        double small = Math.min(counts[0], tail);
        if (small == 0) return large;
        double ratio = small / large;
        return large * Math.sqrt(1 + ratio * ratio);
    }

    private static double bounded(Map<String,String> options,String key,double def) {
        double value=FollowupSupport.finite(options.getOrDefault(key,Double.toString(def)),key);
        if (value<0 || value>1) throw new IllegalArgumentException("--"+key+" requires a number from zero through one");
        return value;
    }
    private static Demultiplex2Model.Options settings(Map<String,String> o) {
        double lo=bounded(o,"min-quantile-fit",.05), hi=bounded(o,"max-quantile-fit",.95);
        double tol=FollowupSupport.finite(o.getOrDefault("converge-threshold","0.001"),"converge-threshold");
        if (lo>hi || !(tol>0)) throw new IllegalArgumentException("Require ordered fit quantiles and a positive convergence threshold");
        return new Demultiplex2Model.Options(bounded(o,"init-cos-cut",.5),bounded(o,"prob-cut",.5),
                FollowupSupport.integer(o,"max-iter",30,1,Integer.MAX_VALUE),tol,
                FollowupSupport.integer(o,"min-cell-fit",10,1,Integer.MAX_VALUE),
                FollowupSupport.integer(o,"max-cell-fit",10000,1,Integer.MAX_VALUE),lo,hi,
                FollowupSupport.integer(o,"seed",1,Integer.MIN_VALUE+1,Integer.MAX_VALUE));
    }

    private static void analyze(Map<String,String> options,Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        var setting=settings(options);
        Path input=Path.of(FollowupSupport.required(options,"input"));var panel=read(input);
        int n=panel.cells.size(),k=panel.tags.size();
        double[] logTotal=new double[n],norm=new double[n];int[] ordered=panel.totals.clone();Arrays.sort(ordered);
        for (int i=0;i<n;i++) {
            logTotal[i]=Math.log(panel.totals[i]);
            norm[i]=tagVectorNorm(panel.counts[i]);
        }
        double lo=Demultiplex2Model.quantile(ordered,setting.loQuantile()),hi=Demultiplex2Model.quantile(ordered,setting.hiQuantile());
        var random=new MrPressoRandom(setting.seed(),MrPressoRandom.Sampling.REJECTION);
        var models=new Demultiplex2Model.Estimate[k];
        int failed=0,sampled=0;
        for (int j=0;j<k;j++) {
            int[] tag=new int[n];
            for (int i=0;i<n;i++) tag[i]=panel.counts[i][j];
            var fit=Demultiplex2Model.estimate(tag,panel.totals,logTotal,norm,lo,hi,setting,random);
            models[j]=fit;sampled+=fit.sampledFits();
            if (fit.background()==null) failed++;
            if (!fit.status().equals("converged")) warnings.add(panel.tags.get(j)+" — "+fit.status());
        }
        if (failed>0) warnings.add(failed+" failed tags have zero positive posteriors and unavailable coefficients/residuals, as in 1.0.1. Inspect model-fits.tsv before interpreting negative calls.");
        if (!panel.zero.isEmpty()) warnings.add(panel.zero.size()+" all-zero cells omitted as in the original. See omitted-cells.tsv.");
        if (setting.cosine()<.5) warnings.add("The Git 1.0.1 edition advises inspecting initial class balance below an initial cosine threshold of 0.5.");
        if (sampled>0) warnings.add(sampled+" class fits used seeded subsampling after quantile selection.");
        try (var t=output(dir,"omitted-cells.tsv","cell","reason")) {
            for (String cell:panel.zero) t.printRecord(cell,"zero-total-tag-UMI");
        }
        try (var t=output(dir,"coefficients.tsv","tag","intercept","slope","theta");
             var s=output(dir,"model-fits.tsv","tag","status","EM_steps","log_likelihood","positive_prior","subsampled_class_fits",
                        "negative_intercept","negative_slope","negative_theta","positive_intercept","positive_slope","positive_theta")) {
            for (int j=0;j<k;j++) {
                var f=models[j];var negative=f.background();var positive=f.positive();String tag=panel.tags.get(j);
                Object a=negative==null?"NA":negative.intercept(),b=negative==null?"NA":negative.slope(),th=negative==null?"NA":negative.theta();
                t.printRecord(tag,a,b,th);s.printRecord(tag,f.status(),f.iterations(),value(f.logLikelihood()),value(f.prior()),
                        f.sampledFits(),a,b,th,positive==null?"NA":positive.intercept(),positive==null?"NA":positive.slope(),positive==null?"NA":positive.theta());
            }
        }
        var h=new ArrayList<>(List.of("cell"));h.addAll(panel.tags);
        int singlets=0,multiplets=0;
        try (var a=output(dir,"assignments.tsv","cell","barcode_assign","barcode_count","droplet_type","final_assign");
             var p=output(dir,"posterior.tsv",h.toArray(String[]::new));
             var r=output(dir,"pearson-residuals.tsv",h.toArray(String[]::new))) {
            for (int i=0;i<n;i++) {
                String id=panel.cells.get(i),tag="NA";int called=0;
                Object[] probs=new Object[k+1],res=new Object[k+1];probs[0]=id;res[0]=id;
                for (int j=0;j<k;j++) {
                    double prob=models[j].probability()[i];probs[j+1]=prob;res[j+1]=value(models[j].residual()[i]);
                    if (prob>setting.cutoff()) {called++;tag=panel.tags.get(j);}
                }
                String type=called==0?"negative":called==1?"singlet":"multiplet";
                if (called==1) singlets++;
                if (called>1) multiplets++;
                a.printRecord(id,called==1?tag:"NA",called,type,called==1?tag:type);p.printRecord(probs);r.printRecord(res);
            }
        }
        meta.put("input_sha256",EnrichmentDownloads.sha256(input));meta.put("classified_cells",n);
        meta.put("zero_cells",panel.zero.size());meta.put("tags",k);meta.put("failed_tags",failed);
        meta.put("singlets",singlets);meta.put("multiplets",multiplets);meta.put("negative",n-singlets-multiplets);
        meta.put("fit_total_umi_lower",lo);meta.put("fit_total_umi_upper",hi);meta.put("seed",setting.seed());
    }
    private static Object value(double x) {return Double.isFinite(x)?x:"NA";}
}

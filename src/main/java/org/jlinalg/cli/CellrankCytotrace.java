/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class CellrankCytotrace {
    private CellrankCytotrace() {}
    static void run(CellrankData d, Map<String,String> opts, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String layer=opts.getOrDefault("layer","Ms"), aggregation=opts.getOrDefault("aggregation","mean");
        if (!Set.of("mean","median","gmean","hmean").contains(aggregation)) throw new IOException("Unknown CytoTRACE aggregation");
        boolean raw=CellrankCli.bool(opts,"use-raw",false);
        if (raw && d.node("raw/X")==null) {
            warnings.add("AnnData.raw is absent. CellRank uses X for detection and correlation.");
            raw=false;
        }
        int requested=FollowupSupport.integer(opts,"n-genes",200,1,Integer.MAX_VALUE);
        String[] sourceGenes=raw ? d.axis("raw/var") : d.genes;
        var detected=d.matrix(raw ? "raw/X" : "X");
        var expression=d.matrix(layer.equals("X") ? "X" : "layers/"+CellrankCli.key(layer));
        int n=d.cells.length,p=sourceGenes.length;
        detected.shape(n,p); expression.shape(n,d.genes.length);
        int[] expressed=new int[n];
        double[] sum=new double[p], squares=new double[p], cross=new double[p];
        detected.visit(false,(i,j,x)->{
            if (x>0) expressed[i]++;
            sum[j]+=x; squares[j]+=x*x;
        });
        double mean=Arrays.stream(expressed).average().orElseThrow();
        double variance=0;
        for (int count:expressed) variance+=(count-mean)*(count-mean);
        double sd=Math.sqrt(variance/n);
        detected.visit(false,(i,j,x)->cross[j]+=x*expressed[i]);
        Map<String,Integer> present=new HashMap<>();
        for (int g=0;g<d.genes.length;g++) present.put(d.genes[g],g);
        double[] correlations=new double[d.genes.length], sourceCorrelations=new double[p];
        Arrays.fill(correlations,Double.NaN);
        for (int j=0;j<p;j++) {
            double geneMean=sum[j]/n;
            double geneSd=Math.sqrt(squares[j]/n-geneMean*geneMean);
            double r=(cross[j]-sum[j]*mean)/((n-1.0)*geneSd*sd);
            sourceCorrelations[j]=Double.isFinite(r) && Math.abs(r)<=1 ? r : Double.NaN;
            Integer g=present.get(sourceGenes[j]);
            if (g!=null) correlations[g]=sourceCorrelations[j];
        }
        // The correlation table and its selected Series are each sorted descending in CellRank.
        int[] order=new int[p]; Arrays.setAll(order,i->i);
        order=descending(sourceCorrelations,descending(sourceCorrelations,order));
        List<Integer> ordered=new ArrayList<>();
        for (int j:order) {
            Integer g=present.get(sourceGenes[j]);
            if (g!=null) ordered.add(g);
        }
        int k=Math.min(requested,ordered.size());
        if (k==0) throw new IOException("No genes are common to the detection and aggregation matrices");
        if (k<requested) warnings.add("Only "+k+" shared genes are available for the requested top "+requested);
        if (!Double.isFinite(correlations[ordered.get(k-1)]))
            throw new IOException("The top gene set includes an undefined correlation. Inspect constant genes and detected counts or reduce --n-genes");
        if (k<ordered.size() && correlations[ordered.get(k-1)]==correlations[ordered.get(k)])
            warnings.add("Tied correlations at the top-gene cutoff. Selection uses the two pandas descending sorts with NumPy 1.24 indirect quicksort.");
        int[] selected=new int[d.genes.length]; Arrays.fill(selected,-1);
        for (int j=0;j<k;j++) selected[ordered.get(j)]=j;
        double[] scores=aggregate(expression,selected,k,aggregation);
        double low=Double.POSITIVE_INFINITY,high=Double.NEGATIVE_INFINITY;
        for (double s:scores) {low=Math.min(low,s);high=Math.max(high,s);}
        if (!Double.isFinite(low) || !Double.isFinite(high) || low==high)
            warnings.add("CytoTRACE scaling has a zero or nonfinite range. Undefined scores and pseudotimes are reported as NaN.");
        boolean floatMean=aggregation.equals("mean") && expression.float32();
        double span=CellrankData.Matrix.cast(high-low,floatMean);
        double[] time=new double[n];
        try (var cells=VariantScoreAnalysis.output(out,"cells.tsv","cell_id","ct_num_exp_genes","ct_score","ct_pseudotime");
             var genes=VariantScoreAnalysis.output(out,"genes.tsv","gene_id","ct_gene_corr","ct_correlates")) {
            for (int i=0;i<n;i++) {
                double shifted=CellrankData.Matrix.cast(scores[i]-low,floatMean);
                double scaled=CellrankData.Matrix.cast(shifted/span,floatMean);
                time[i]=CellrankData.Matrix.cast(1-scaled,floatMean);
                cells.printRecord(d.cells[i],expressed[i],scaled,time[i]);
            }
            for (int j=0;j<d.genes.length;j++) genes.printRecord(d.genes[j],correlations[j],selected[j]>=0);
        }
        if (CellrankCli.bool(opts,"transition",false))
            CellrankPseudotime.write(d,time,opts,out,manifest,warnings);
        manifest.put("use_raw",raw);manifest.put("layer",layer);manifest.put("aggregation",aggregation);
        manifest.put("detection_genes",p);manifest.put("selected_genes",k);
    }
    static int[] descending(double[] values, int[] source) {
        int count=0;
        for (int index:source) if (!Double.isNaN(values[index])) count++;
        int[] result=new int[source.length], reversed=new int[count];
        double[] keys=new double[count];
        int finite=count, missing=count;
        for (int index:source) {
            if (Double.isNaN(values[index])) result[missing++]=index;
            else { reversed[--finite]=index; keys[finite]=values[index]; }
        }
        int[] order=org.jlinalg.genetics.PopsOrder.argsort(keys);
        for (int i=0;i<count;i++) result[i]=reversed[order[count-1-i]];
        return result;
    }

    private static double[] aggregate(CellrankData.Matrix x, int[] selected, int k, String aggregation) throws IOException {
        if (aggregation.equals("mean")) return x.selectedMeans(selected,k);
        double[] out=new double[x.rows];
        int[] observed=new int[x.rows];
        double[][] ordered=aggregation.equals("median") ? new double[x.rows][k] : null;
        x.visit(false,(i,j,value)->{
            int position=selected[j];
            if (position<0) return;
            observed[i]++;
            switch (aggregation) {
                case "median" -> ordered[i][position]=value;
                case "gmean" -> out[i]+=Math.log(value);
                case "hmean" -> {
                    if (value<0) throw new IOException("Harmonic mean requires nonnegative aggregation-layer values");
                    out[i]+=1.0/value;
                }
                default -> throw new AssertionError(aggregation);
            }
        });
        for (int i=0;i<out.length;i++) {
            switch (aggregation) {
                case "median" -> {
                    Arrays.sort(ordered[i]);
                    out[i]=Double.isNaN(ordered[i][k-1]) ? Double.NaN : (ordered[i][(k-1)/2]+ordered[i][k/2])*0.5;
                }
                case "gmean" -> out[i]=Math.exp((out[i]+(observed[i]<k ? Double.NEGATIVE_INFINITY : 0))/k);
                case "hmean" -> out[i]=k/(out[i]+(observed[i]<k ? Double.POSITIVE_INFINITY : 0));
            }
        }
        return out;
    }
}

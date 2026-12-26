/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import static org.jlinalg.cli.FollowupSupport.integer;

/** Single-case GATK DenoiseReadCounts. Inputs are ordered target counts, never allele counts. */
final class GatkDenoise {
    private static final int BINS=101;
    private static final double DECAY=1.0/(0.02*BINS);
    private static final double FLOOR=1e-9;
    static final Set<String> OPTIONS=Set.of("method","out","input","annotated-intervals",
            "count-panel","number-of-eigensamples");
    record Interval(String contig,int start,int end) {}
    private GatkDenoise() {}

    static void run(Map<String,String> options, Path dir, Path file, Path panelFile, Path annotations,
                    Map<String,Object> manifest, List<String> warnings) throws IOException {
        var input=GatkReadCounts.read(file);
        int requested=options.containsKey("number-of-eigensamples")
                ? integer(options,"number-of-eigensamples",0,0,Integer.MAX_VALUE) : -1;
        int n=input.counts().length;
        int[] retained;
        double[] gc, medians;
        double[][] basis;
        int available;
        if (panelFile==null) {
            retained=IntStream.range(0,n).toArray();
            gc=input.annotations(annotations);
            medians=null;
            basis=new double[0][];
            available=0;
            if (requested>=0) warnings.add("Ignored --number-of-eigensamples without --count-panel.");
            warnings.add("No panel supplied. The denoised output equals the standardized output. "
                    +"Supply a matched panel to remove technical components.");
        } else {
            var panel=GatkReadCountPanel.read(panelFile,input.intervals(),requested);
            if (!GatkCopyTable.dictionary(panelFile,panel.dictionary()).equals(input.contigs()))
                throw new IOException("Panel and case sequence dictionaries differ. Check assembly and contig metadata");
            retained=panel.retained();
            gc=panel.gc();
            medians=panel.medians();
            basis=panel.vectors();
            available=panel.available();
            if (annotations!=null) warnings.add("Ignored --annotated-intervals because the panel determines GC correction.");
            if (requested>available) warnings.add("Requested "+requested+" eigensamples. Only "+available+" were available.");
            if (basis.length==0) warnings.add("No eigensamples used. Panel normalization still applies, "
                    +"but standardized and denoised ratios are identical.");
        }
        long total=0;
        for (int x:input.counts()) total+=x;
        if (total==0) throw new IOException("No reads. Check capture intervals and the sample");
        double[] coverage=new double[n];
        for (int i=0;i<n;i++) coverage[i]=(double)input.counts()[i]/total;
        // Original intervals contribute to the fraction and GC-bias curve, even if the panel filters them.
        if (gc!=null) correctGc(coverage,gc);
        double[] adjusted=new double[retained.length];
        for (int j=0;j<adjusted.length;j++)
            adjusted[j]=finite(coverage[retained[j]]/(medians==null ? 1 : medians[j]));
        double median=median(adjusted.clone());
        if (!(median>0)) throw new IOException("Nonpositive sample median. Check coverage and retained intervals");
        double[] z=new double[adjusted.length];
        int clipped=0;
        for (int i=0;i<z.length;i++) {
            double x=finite(adjusted[i]/median);
            if (x<FLOOR) clipped++;
            z[i]=Math.log(Math.max(FLOOR,x))/Math.log(2);
        }
        double center=median(z.clone());
        for (int i=0;i<z.length;i++) z[i]-=center;
        if (clipped>0) warnings.add("Applied the 1e-9 floor to "+clipped+
                " normalized ratios before log2. Inspect intervals.tsv for low or zero counts.");
        double[] denoised=subtractProjection(z,basis);
        warnings.add("Review sample identity, target coverage and normalization before segmentation. "
                +"These ratios alone do not establish copy number or loss of heterozygosity.");
        manifest.put("implementation","native Java, GATK 4.7.0.0 DenoiseReadCounts");
        manifest.put("count_format",input.hdf5()?"HDF5":"TSV");
        manifest.put("gc_corrected",gc!=null);
        manifest.put("eigensamples_used",basis.length);
        manifest.put("intervals_before",n);
        manifest.put("intervals_after",z.length);
        Files.writeString(dir.resolve("normalization.tsv"),
                "sample\tintervals\tretained\tfiltered\ttotal_count\tgc_corrected\tpanel\tavailable\trequested\tused"
                +"\tadjusted_median\tlog2_median\tfloored\n"
                +input.sample()+"\t"+n+"\t"+z.length+"\t"+(n-z.length)+"\t"+total+"\t"+(gc!=null)
                +"\t"+(panelFile!=null)+"\t"+available+"\t"+(requested<0?"all":requested)+"\t"+basis.length
                +"\t"+median+"\t"+center+"\t"+clipped+"\n");
        write(dir,input,retained,coverage,gc,medians,adjusted,median,z,denoised);
    }

    private static double finite(double value) throws IOException {
        if (!Double.isFinite(value)) throw new IOException("Nonfinite result. Check counts, GC bins and panel values");
        return value;
    }

    private static double median(double[] a) {
        Arrays.sort(a);
        int i=a.length/2;
        return a.length%2==1 ? a[i] : a[i-1]+0.5*(a[i]-a[i-1]);
    }

    private static int bin(double x) { return (int)Math.round((BINS-1)*x); }

    private static void correctGc(double[] x,double[] gc) throws IOException {
        int[] sizes=new int[BINS];
        for (double g:gc) sizes[bin(g)]++;
        double[][] buckets=new double[BINS][];
        for (int b=0;b<BINS;b++) buckets[b]=new double[sizes[b]];
        int[] used=new int[BINS];
        double before=0;
        for (int i=0;i<x.length;i++) {
            before+=x[i];
            int b=bin(gc[i]);
            buckets[b][used[b]++]=x[i];
        }
        double[] medians=new double[BINS], scale=new double[BINS];
        for (int b=0;b<BINS;b++) if (sizes[b]>0) medians[b]=median(buckets[b]);
        for (int b=0;b<BINS;b++) if (sizes[b]>0) {
            double sum=0, weight=0;
            for (int j=0;j<BINS;j++) if (sizes[j]>0) {
                double w=sizes[j]*Math.exp(-Math.abs(j-b)*DECAY);
                sum+=w*medians[j];
                weight+=w;
            }
            if (!(sum>0)) throw new IOException("Zero GC baseline. Check read depth across the GC bins");
            scale[b]=1.0/(sum/weight);
        }
        double after=0;
        for (int i=0;i<x.length;i++) {
            x[i]*=scale[bin(gc[i])];
            after+=x[i];
        }
        double factor=finite(before/after);
        for (int i=0;i<x.length;i++) x[i]=finite(x[i]*factor);
    }

    // Compute all coefficients from the original centered log ratios. There is no n-by-n projection matrix.
    static double[] subtractProjection(double[] z,double[][] basis) throws IOException {
        double[] projection=new double[z.length];
        for (double[] vector:basis) {
            if (vector.length!=z.length) throw new IOException("Panel basis length differs from retained intervals");
            double score=0;
            for (int j=0;j<z.length;j++) score+=z[j]*vector[j];
            for (int j=0;j<z.length;j++) projection[j]+=score*vector[j];
        }
        for (int j=0;j<z.length;j++) projection[j]=finite(z[j]-projection[j]);
        return projection;
    }

    private static void write(Path dir, GatkReadCounts input, int[] kept, double[] coverage, double[] gc,
                              double[] medians, double[] adjusted, double median, double[] z, double[] result)
            throws IOException {
        try (var standard=Files.newBufferedWriter(dir.resolve("sample.standardizedCR.tsv"));
             var denoised=Files.newBufferedWriter(dir.resolve("sample.denoisedCR.tsv"));
             var audit=Files.newBufferedWriter(dir.resolve("intervals.tsv"))) {
            for (var dest:List.of(standard,denoised)) {
                for (String line:input.header()) dest.write(line+"\n");
                dest.write(GatkCopyTable.RATIOS+"\n");
            }
            audit.write(GatkCopyTable.LOCUS+"COUNT\tGC_CONTENT\tFRACTION_AFTER_GC\tSTATUS\tPANEL_MEDIAN"
                    +"\tADJUSTED\tFLOORED\tSTANDARDIZED\tDENOISED\n");
            for (int i=0,j=0;i<coverage.length;i++) {
                Interval loc=input.intervals().get(i);
                String prefix=loc.contig()+"\t"+loc.start()+"\t"+loc.end()+"\t";
                audit.write(prefix+input.counts()[i]+"\t"+(gc==null?"NA":gc[i])+"\t"+coverage[i]+"\t");
                if (j==kept.length || kept[j]!=i) {
                    audit.write("PANEL_FILTERED\tNA\tNA\tNA\tNA\tNA\n");
                    continue;
                }
                standard.write(prefix+z[j]+"\n");
                denoised.write(prefix+result[j]+"\n");
                audit.write("RETAINED\t"+(medians==null?"NA":medians[j])+"\t"+adjusted[j]+"\t"
                        +(adjusted[j]/median<FLOOR)+"\t"+z[j]+"\t"+result[j]+"\n");
                j++;
            }
        }
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.HashMap;
import java.util.Locale;
import java.util.zip.GZIPOutputStream;

/** Method 1 estimators in upstream Calculate.h and the corresponding summary/histogram writers. */
final class PopLdDecayPairs {
    long compared, accepted, histogramBoundary;
    private final int type;
    private final long maximum;
    private final boolean joint, histogram, showSummaryD;
    private final HashMap<Long,Bin> bins = new HashMap<>();
    private long[] counts;
    private double[] sumsR, sumsD;
    private final DecimalFormat four = decimal(4), two = decimal(2);
    private final ChromosomeCopyLd pair = new ChromosomeCopyLd();
    private double r2, dprime;

    private static final class Bin {
        long count;
        double sumR2, sumD;
        final long[] rHist, dHist;
        Bin(boolean histogram,boolean joint) {
            rHist=histogram?new long[101]:null;
            dHist=histogram && joint?new long[101]:null;
        }
    }

    PopLdDecayPairs(int requestedType, long maximum, boolean legacy) {
        this.type=legacy ? switch(requestedType) {
            case 0 -> 1;
            case 1 -> 3;
            case 2 -> 2;
            case 3 -> 6;
            default -> throw new IllegalArgumentException("Unsupported legacy pair-output mode");
        } : requestedType;
        this.maximum=maximum;
        joint=type==2 || type==4 || type==6;
        histogram=type==4 || type==5;
        showSummaryD=requestedType==2 || requestedType==3;
    }

    void write(PopLdDecayVcf data,Path directory) throws IOException {
        boolean list = type==3 || type==6;
        if (!histogram) {
            long span=0;
            for (var chr:data.chromosomes.values()) span=Math.max(span,chr.lastKey()-chr.firstKey());
            int limit=(int)Math.min(maximum,span);
            // Dense mean tables avoid boxing each distance for millions of comparisons. Fall back
            // to sparse storage for physically wide panels with a large requested window.
            if (limit<=6_000_000) {
                counts=new long[limit+1]; sumsR=new double[limit+1];
                if (showSummaryD) sumsD=new double[limit+1];
            }
        }
        try (BufferedWriter pairs = list ? gzip(directory.resolve("decay.LD.gz")) : null) {
            if (pairs!=null) pairs.write(joint ? "#chr\tSite1\tSite2\tD'\tr^2\tDist\n" : "#chr\tSite1\tSite2\tr^2\tDist\n");
            for (var chromosome : data.chromosomes.entrySet()) {
                var sites = chromosome.getValue().values().toArray(PopLdDecayVcf.Site[]::new);
                for (int i=0;i<sites.length;i++) {
                    for (int j=i+1;j<sites.length;j++) {
                        long distance = sites[j].position() - sites[i].position();
                        if (distance>maximum) break;
                        compared++;
                        if (!compute(sites[i],sites[j])) continue;
                        accepted++;
                        if (histogram && distance==maximum) { histogramBoundary++; continue; }
                        if (counts!=null) {
                            int d=(int)distance;
                            counts[d]++; sumsR[d]+=r2;
                            if (showSummaryD) sumsD[d]+=dprime;
                        } else {
                            var bin=bins.computeIfAbsent(distance,unused->new Bin(histogram,joint));
                            bin.count++;
                            if (histogram) {
                                bin.rHist[hundredth(r2)]++;
                                if (joint) bin.dHist[hundredth(dprime)]++;
                            } else { bin.sumR2+=r2; bin.sumD+=dprime; }
                        }
                        if (pairs!=null) {
                            pairs.write(chromosome.getKey()+"\t"+sites[i].position()+"\t"+sites[j].position()+"\t");
                            if (joint) pairs.write(number(dprime)+"\t");
                            pairs.write(number(r2)+"\t"+distance+"\n");
                        }
                    }
                }
            }
        }
        try (var writer = gzip(directory.resolve("decay.stat.gz"))) {
            if (histogram) {
                writer.write(joint ? "#Dist\tR^2\tR^2_count\tD'\tD_count\n" : "#Dist\tR^2\tR^2_count\n");
                writer.write("#2SampleSize\t"+(2L*data.samples.size())+"\n");
            } else writer.write("#Dist\tMean_r^2\tMean_D'\tSum_r^2\tSum_D'\tNumberPairs\n");
            if (counts!=null) {
                for (int i=1;i<counts.length;i++)
                    if (counts[i]>0) writeMean(writer,i,counts[i],sumsR[i],showSummaryD?sumsD[i]:0);
            } else {
                for (long distance : bins.keySet().stream().sorted().toList()) {
                    Bin bin=bins.get(distance);
                    if (histogram) writeHistogram(writer,distance,bin);
                    else writeMean(writer,distance,bin.count,bin.sumR2,bin.sumD);
                }
            }
        }
    }

    private void writeMean(BufferedWriter writer,long d,long n,double sumR,double sumD) throws IOException {
        writer.write(d+"\t"+number(sumR/n)+"\t"+(showSummaryD?number(sumD/n):"NA")
                +"\t"+number(sumR)+"\t"+(showSummaryD?number(sumD):"NA")+"\t"+n+"\n");
    }

    private void writeHistogram(BufferedWriter writer,long distance,Bin bin) throws IOException {
        for (int i=0;i<=100;i++) {
            if (bin.rHist[i]==0 && (!joint || bin.dHist[i]==0)) continue;
            String label=two.format(i/100.0);
            writer.write((distance+1)+"\t"+label+"\t"+bin.rHist[i]);
            if (joint) writer.write("\t"+label+"\t"+bin.dHist[i]);
            writer.write('\n');
        }
    }

    private int hundredth(double measure) throws IOException {
        int bin=(int)(measure*100);
        if (!Double.isFinite(measure) || bin<0 || bin>100)
            throw new IOException("The original histogram index is undefined for this pair. "
                    + "Use a mean/pair output mode and inspect jointly called alleles");
        return bin;
    }

    private boolean compute(PopLdDecayVcf.Site x, PopLdDecayVcf.Site y) {
        boolean valid=pair.compute(x,y,joint);
        r2=pair.r2; dprime=pair.dprime;
        return valid;
    }

    private String number(double x) {
        if (Double.isFinite(x)) return four.format(x);
        if (Double.isNaN(x)) return "nan";
        return x>0 ? "inf" : "-inf";
    }

    private static DecimalFormat decimal(int digits) {
        var f=new DecimalFormat("0",DecimalFormatSymbols.getInstance(Locale.ROOT));
        f.setGroupingUsed(false); f.setMinimumFractionDigits(digits); f.setMaximumFractionDigits(digits);
        return f;
    }

    private static BufferedWriter gzip(Path file) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(file),65536),
                StandardCharsets.UTF_8),65536);
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.number;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native validation and tabulation of the original R draws and partitions. */
final class ConsensusClusterPlusAudit {
    private ConsensusClusterPlusAudit() {}

    private static void check(boolean condition, String msg) throws IOException {
        if (!condition) throw new IOException("Check ConsensusClusterPlus output. "+msg);
    }

    private static double[] values(BufferedReader reader, int width) throws IOException {
        String row = reader.readLine();
        check(row!=null,"Truncated table");
        var tokens = row.split("\t",-1);
        check(tokens.length==width,"Unexpected table width");
        double[] x = new double[width];
        for (int j=0;j<width;j++) x[j] = number(tokens[j],"R result");
        return x;
    }

    private static int count(double v, int min, int max) throws IOException {
        check(v>=min && v<=max && v==Math.rint(v),"Invalid integer or identifier");
        return (int)v;
    }

    private static int[][] draws(Path file, int m, int reps, int sampled, List<String> warnings) throws IOException {
        int[][] hits = new int[m][m];
        int absent = 0;
        long total = 0;
        try (var rd = Files.newBufferedReader(file)) {
            for (int i=0;i<m;i++) {
                double[] row = values(rd,m);
                long sum = 0;
                for (int j=0;j<m;j++) {
                    hits[i][j] = count(row[j],0,reps);
                    sum += hits[i][j];
                    if (j<i) {
                        check(hits[i][j]==hits[j][i] && hits[i][j]<=Math.min(row[i],hits[j][j]),"Inconsistent pair counts");
                        if (hits[i][j]==0) absent++;
                    }
                }
                check(sum==(long)sampled*hits[i][i],"Incorrect draw size");
                total += hits[i][i];
            }
            check(rd.readLine()==null && total==(long)reps*sampled,"Incorrect resampling totals");
        }
        if (absent>0) warnings.add(absent+" pairs were never sampled together. The package counts these as zero consensus. Increase --reps or --item-fraction.");
        return hits;
    }

    // The package integrates hist(..., breaks=seq(0,1,by=.01)) with right-closed intervals.
    static int bin(double p) {
        int i = 0;
        while (i<99 && p>(i+1)*0.01+1e-9) i++;
        return i;
    }

    static void read(Path tmp, Path dir, List<String> items, List<String> ids, int maxK, int reps, int sampled,
                     int chosen, List<String> warnings) throws IOException {
        int m = items.size();
        int[][] hits = draws(tmp.resolve("draws.txt"),m,reps,sampled,warnings);
        double previous = 0;
        try (var assignments = output(dir,"assignments.tsv","k","item","cluster","tree_position","times_drawn","within_consensus");
             var cells = output(dir,"consensus.tsv","k","item1","item2","draws","consensus");
             var areas = output(dir,"area.tsv","k","area","delta");
             var cdf = output(dir,"cdf.tsv","k","midpoint","cdf")) {
            for (int k=2;k<=maxK;k++) {
                int[] membership = new int[m], position = new int[m];
                boolean[] ranks = new boolean[m+1];
                int[] sizes = new int[k+1];
                long[] bins = new long[100];
                double[][] similarity = new double[m][m];
                try (var rd = Files.newBufferedReader(tmp.resolve("k"+k+".txt"))) {
                    for (int i=0;i<m;i++) {
                        var row = values(rd,m+2);
                        membership[i] = count(row[0],1,k);
                        sizes[membership[i]]++;
                        position[i] = count(row[1],1,m);
                        check(!ranks[position[i]],"Duplicated tree position");
                        ranks[position[i]]=true;
                        for (int j=0;j<m;j++) {
                            double p = row[j+2];
                            check(p>=0 && p<=1 && (hits[i][j]>0 || p==0)
                                    && Math.abs(p*hits[i][j]-Math.rint(p*hits[i][j]))<=1e-12*hits[i][j],
                                    "Consensus does not agree with draw count");
                            similarity[i][j]=p;
                            if (j<i) {
                                check(p==similarity[j][i],"Asymmetric matrix");
                                bins[bin(p)]++;
                                cells.printRecord(k,items.get(j),items.get(i),hits[i][j],p);
                            }
                        }
                        check(similarity[i][i]==(hits[i][i]>0 ? 1 : 0),"Invalid diagonal");
                    }
                    check(rd.readLine()==null,"Surplus rows");
                }
                for (int j=1;j<=k;j++) check(sizes[j]>0,"Empty cluster");
                for (int i=0;i<m;i++) {
                    int others = sizes[membership[i]]-1;
                    double sum = 0;
                    for (int j=0;j<m;j++) if (j!=i && membership[i]==membership[j]) sum += similarity[i][j];
                    assignments.printRecord(k,items.get(i),membership[i],position[i],hits[i][i],others==0 ? "NA" : sum/others);
                }
                double area = 0;
                long cumulative = 0, pairs = (long)m*(m-1)/2;
                for (int j=0;j<100;j++) {
                    cumulative+=bins[j];
                    double height = (double)cumulative/pairs;
                    cdf.printRecord(k,(j+0.5)/100,height);
                    area += height*((j+1)*0.01-j*0.01);
                }
                areas.printRecord(k,area,k==2 ? area : (area-previous)/previous);
                previous=area;
                if (k==chosen) pc(tmp,dir,items,ids,membership,k,warnings);
            }
        }
    }

    private static void pc(Path tmp, Path dir, List<String> items, List<String> ids, int[] membership,
                           int k, List<String> warnings) throws IOException {
        double[] length = new double[k];
        try (var rd = Files.newBufferedReader(tmp.resolve("rotation.txt"));
             var loadings = output(dir,"loadings.tsv","item","cluster","loading")) {
            for (int i=0;i<items.size();i++) {
                double[] r = values(rd,2);
                check(r[0]==membership[i],"PCA membership mismatch");
                length[membership[i]-1] += r[1]*r[1];
                loadings.printRecord(items.get(i),membership[i],r[1]);
            }
            check(rd.readLine()==null,"Surplus loadings");
            for (double norm : length) check(Math.abs(norm-1)<1e-9,"Invalid PC1 loadings");
        }
        String[] header = new String[k+1];
        header[0] = "id";
        for (int j=1;j<=k;j++) header[j] = "cluster_"+j;
        double[] sum = new double[k], square = new double[k];
        int removed = 0;
        try (var rd = Files.newBufferedReader(tmp.resolve("pc.txt"));
             var scores = output(dir,"scores.tsv",header)) {
            for (String id : ids) {
                var x = values(rd,k);
                Object[] row = new Object[k+1];
                row[0]=id;
                for (int j=0;j<k;j++) {
                    sum[j]+=x[j];
                    square[j]+=x[j]*x[j];
                    if (Math.abs(x[j])>3) {
                        row[j+1]="NA";
                        removed++;
                    } else row[j+1]=x[j];
                }
                scores.printRecord(row);
            }
            check(rd.readLine()==null,"Surplus scores");
            for (int j=0;j<k;j++) check(Math.abs(sum[j]/ids.size())<1e-9 &&
                    Math.abs(square[j]/(ids.size()-1)-1)<1e-9,"PC1 standardization failed");
        }
        if (removed>0) warnings.add(removed+" scores outside three SD were excluded per cluster and marked NA.");
    }
}

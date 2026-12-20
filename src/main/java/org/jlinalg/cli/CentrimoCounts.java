/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class CentrimoCounts {
    private CentrimoCounts() {}

    static double number(String text) throws IOException {
        double v=Double.parseDouble(text);
        if (!Double.isFinite(v)) throw new IOException("Expected finite number, found "+text);
        return v;
    }

    private static final class Best {
        final Set<Integer> observed = new HashSet<>();
        final List<Integer> tied = new ArrayList<>();
        double best = Double.NEGATIVE_INFINITY;
        void add(int key, int bin, double score) throws IOException {
            if (!observed.add(key)) throw new IOException("Repeated sequence/start/strand observation");
            if (score < best) return;
            if (score > best) {
                tied.clear();
                best=score;
            }
            tied.add(bin);
        }
        int count(double[] bins, double minimum) {
            if (best < minimum || tied.isEmpty()) return 0;
            double share=1.0/tied.size();
            for (int i:tied) bins[i]+=share;
            return 1;
        }
    }

    static CentrimoWindows.Counts observations(Path path, int n, double minimum, boolean flip) throws IOException {
        double[] counts=new double[n];
        int total=0;
        String previous=null;
        Best best=new Best();
        Set<String> completed=new HashSet<>();
        try (var r=FollowupSupport.textReader(path)) {
            if (!"sequence_id\tstart\tstrand\tscore".equals(r.readLine())) throw new IOException("Expected sequence_id, start, strand, score TSV");
            for (String line;(line=r.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=4 || f[0].isBlank()) throw new IOException("Malformed site observation");
                if (!f[0].equals(previous)) {
                    if (previous!=null) {
                        total+=best.count(counts,minimum);
                        completed.add(previous);
                    }
                    if (completed.contains(f[0])) throw new IOException("Group all site observations for each sequence ID together");
                    previous=f[0];
                    best=new Best();
                }
                int start=Integer.parseInt(f[1]);
                if (start<1 || start>n || !(f[2].equals("+")||f[2].equals("-")))
                    throw new IOException("Site outside the attainable starts or strand other than + or -");
                boolean minus=f[2].equals("-");
                best.add(2*(start-1)+(minus?1:0), flip&&minus?n-start:start-1, number(f[3]));
            }
        }
        total+=best.count(counts,minimum);
        return new CentrimoWindows.Counts(counts,total);
    }

    static CentrimoWindows.Counts[] histogram(Path path, int n, int posTotal, Integer negTotal, List<String> warnings) throws IOException {
        double[][] counts=new double[negTotal==null?1:2][n];
        try (var r=FollowupSupport.textReader(path)) {
            String h=negTotal==null?"position\tprimary":"position\tprimary\tcontrol";
            if (!h.equals(r.readLine())) throw new IOException("Histogram header must match presence of --control-total-sites");
            for (int i=0;i<n;i++) {
                String line=r.readLine();
                if (line==null) throw new IOException("Missing histogram bins");
                String[] f=line.split("\t",-1);
                if (f.length!=counts.length+1 || number(f[0])!=i-(n-1)*.5)
                    throw new IOException("Expected each attainable centered position in order at row "+(i+2));
                for (int j=0;j<counts.length;j++) {
                    counts[j][i]=number(f[j+1]);
                    if (counts[j][i]<0) throw new IOException("Negative histogram count");
                }
            }
            if (r.readLine()!=null) throw new IOException("Histogram contains extra positions");
        }
        var result=new CentrimoWindows.Counts[counts.length];
        for (int j=0;j<counts.length;j++) {
            int total=j==0?posTotal:negTotal;
            double delta=Math.abs(Arrays.stream(counts[j]).sum()-total);
            if (delta>Math.max(1e-7,5.1e-6*total)) throw new IOException("Histogram mass disagrees with supplied eligible sequence total");
            if (delta>Math.max(1e-8,1e-12*total)) warnings.add("Rounded histogram differs from supplied sequence total by "+delta+"; use full-precision counts for boundary decisions.");
            result[j]=new CentrimoWindows.Counts(counts[j],total);
        }
        return result;
    }
}

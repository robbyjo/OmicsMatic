/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** The depth-one CART split and the source's right-leaf conjunction search. */
final class NSForestStumps {
    private NSForestStumps() {}
    record Stump(String gene,double threshold,BitSet high) {}
    record Metrics(int tn,int fp,int fn,int tp,double f,double ppv) {}
    record Selection(List<String> genes,Metrics counts) {}

    static Stump fit(String name,List<double[]> cells,int gene,BitSet truth) throws IOException {
        int n=cells.size(), positives=truth.cardinality();
        // The sklearn tree coerces expression to float32 before finding adjacent distinct training values.
        Integer[] order=new Integer[n];
        float[] values=new float[n];
        for (int i=0; i<n; i++) { order[i]=i; values[i]=(float)cells.get(i)[gene]; }
        Arrays.sort(order,Comparator.comparingDouble(i -> values[i]));
        double best=Double.NEGATIVE_INFINITY, threshold=Double.NaN;
        int leftTrue=0;
        for (int split=1; split<n; split++) {
            if (truth.get(order[split-1])) leftTrue++;
            float smaller=values[order[split-1]], larger=values[order[split]];
            if (larger <= smaller + 1e-7f) continue;
            int left=split, right=n-split, rightTrue=positives-leftTrue;
            double proxy=-right*gini(rightTrue,right)-left*gini(leftTrue,left);
            if (proxy > best) {
                best=proxy;
                threshold=(double)smaller/2 + (double)larger/2;
                if (threshold==larger) threshold=smaller;
            }
        }
        if (!Double.isFinite(threshold)) throw new IOException("No usable two-leaf split for " + name
                + ". The original leaf-index classifier produces -1 for a one-node tree. Check the ranked inputs");
        var predicted=new BitSet(n);
        for (int i=0; i<n; i++) if (values[i]>threshold) predicted.set(i);
        return new Stump(name,threshold,predicted);
    }

    private static double gini(int positives,int total) {
        double ones=positives, zeros=total-positives;
        return 1-(ones*ones + zeros*zeros)/((double)total*total);
    }

    static Metrics metrics(BitSet predicted,BitSet truth,int n,double beta) {
        var shared=(BitSet)predicted.clone();
        shared.and(truth);
        int tp=shared.cardinality(), fp=predicted.cardinality()-tp, fn=truth.cardinality()-tp, tn=n-tp-fp-fn;
        double beta2=beta*beta;
        double score=0;
        if (tp>0) {
            if (beta2>1) score=(1+1/beta2)*tp/((1+1/beta2)*tp+fp/beta2+fn);
            else score=(1+beta2)*tp/((1+beta2)*tp+fp+beta2*fn);
        }
        return new Metrics(tn,fp,fn,tp,score,tp+fp==0 ? 0 : (double)tp/(tp+fp));
    }

    static Selection best(List<Stump> stumps,BitSet truth,int n,double beta,String cluster,
                          VariantScoreAnalysis.TableWriter output) throws IOException {
        Search search=new Search(stumps,truth,n,beta,cluster,output);
        BitSet all=new BitSet(n); all.set(0,n);
        for (int size=1; size<=stumps.size(); size++) search.visit(0,size,all,new ArrayList<>());
        return search.best;
    }

    private static final class Search {
        private final List<Stump> stumps;
        private final BitSet truth;
        private final int n;
        private final double beta;
        private final String cluster;
        private final VariantScoreAnalysis.TableWriter output;
        private Selection best;
        Search(List<Stump> stumps,BitSet truth,int n,double beta,String cluster,VariantScoreAnalysis.TableWriter output) {
            this.stumps=stumps;this.truth=truth;this.n=n;this.beta=beta;this.cluster=cluster;this.output=output;
        }

        void visit(int start,int remaining,BitSet prediction,List<String> chosen) throws IOException {
            if (remaining==0) {
                Metrics m=metrics(prediction,truth,n,beta);
                output.printRecord(cluster,String.join("&",chosen),m.f,m.ppv,m.tn,m.fp,m.fn,m.tp);
                if (best==null || m.f>best.counts.f) best=new Selection(List.copyOf(chosen),m);
                return;
            }
            for (int j=start; j<=stumps.size()-remaining; j++) {
                Stump stump=stumps.get(j);
                BitSet next=(BitSet)prediction.clone(); next.and(stump.high);
                chosen.add(stump.gene);
                visit(j+1,remaining-1,next,chosen);
                chosen.remove(chosen.size()-1);
            }
        }
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import java.util.Arrays;

/** The four continuous, single-ligand NicheNet activity measures on a matched receiver universe. */
public final class NicheNetActivity {
    private NicheNetActivity() {}

    public record Scores(double auroc, double aupr, double auprCorrected, double pearson) {
        public double metric(String name) {
            return switch (name) {
                case "auroc" -> auroc;
                case "aupr" -> aupr;
                case "aupr_corrected" -> auprCorrected;
                case "pearson" -> pearson;
                default -> throw new IllegalArgumentException("Unknown activity metric "+name);
            };
        }
    }

    public static Scores score(double[] predictions, boolean[] positive) {
        int n=predictions.length;
        if (positive.length!=n || n<3)
            throw new IllegalArgumentException("Supply at least three matched model targets for the original correlation test");
        int positives=0;
        double mean=0;
        for (int i=0;i<n;i++) {
            double value=predictions[i];
            if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite regulatory potential");
            if (positive[i]) positives++;
            mean+=(value-mean)/(i+1.0);
        }
        int negatives=n-positives;
        if (positives==0 || negatives==0)
            throw new IllegalArgumentException("Matched response needs both gene-set members and background negatives");
        double prevalence=(double)positives/n;
        double variance=0, covariance=0;
        var order=new Integer[n];
        for(int i=0;i<n;i++) {
            order[i]=i;
            double centered=predictions[i]-mean;
            variance+=centered*centered;
            covariance+=centered*((positive[i]?1.0:0.0)-prevalence);
        }
        Arrays.sort(order,(a,b)->Double.compare(predictions[b],predictions[a]));
        int tp=0,fp=0;
        double tpr=0,fpr=0,precision=1,rocArea=0,prArea=0;
        int start=0;
        while(start<n) {
            double threshold=predictions[order[start]];
            int end=start;
            do {
                if (positive[order[end]]) tp++; else fp++;
                end++;
            } while(end<n && predictions[order[end]]==threshold);
            double nextTpr=(double)tp/positives, nextFpr=(double)fp/negatives;
            double nextPrecision=(double)tp/(tp+fp);
            rocArea+=(nextFpr-fpr)*(tpr+nextTpr)/2;
            prArea+=(nextTpr-tpr)*(precision+nextPrecision)/2;
            tpr=nextTpr;fpr=nextFpr;precision=nextPrecision;start=end;
        }
        double pearson=variance==0 ? Double.NaN : covariance/Math.sqrt(variance*positives*((double)negatives/n));
        return new Scores(rocArea,prArea,prArea-prevalence,pearson);
    }
}

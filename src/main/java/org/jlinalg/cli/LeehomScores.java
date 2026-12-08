/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Bayesian observation model described by Renaud, Stenzel and Kelso (2014); Phred behavior of v1.1.5. */
final class LeehomScores {
    static final int Q=64;
    static final double RANDOM=Math.log(.25)/Math.log(10);
    static final LeehomScores INSTANCE=new LeehomScores();
    final double[] match=new double[Q], mismatch=new double[Q];
    final double[][] pairMatch=new double[Q][Q], pairMismatch=new double[Q][Q];
    private final byte[][] consensusQual=new byte[25][Q*Q];
    private final byte[][] posteriorChoice=new byte[25][Q*Q];
    private final int initDraws;

    private LeehomScores() {
        double[] good=new double[Q], bad=new double[Q];
        for (int q=0;q<Q;q++) {
            double error=Math.pow(10,-Math.max(2,q)/10.0);
            good[q]=1-error;
            bad[q]=error/3;
            match[q]=Math.log1p(-error)/Math.log(10);
            mismatch[q]=Math.log(bad[q])/Math.log(10);
        }
        for (int q=0;q<Q;q++) for (int r=0;r<Q;r++) {
            pairMatch[q][r]=Math.log10(good[q]*good[r]+3*bad[q]*bad[r]);
            pairMismatch[q][r]=Math.log10(good[q]*bad[r]+bad[q]*good[r]+2*bad[q]*bad[r]);
        }
        int draws=0;
        double[] weight=new double[4];
        for (int a=0;a<5;a++) for (int b=0;b<5;b++) {
            for (int q=0;q<Q;q++) for (int r=0;r<Q;r++) {
                // Historical consensus re-derives the mismatch probability from 1 - P(correct).
                double sum=0;
                for (int k=1;k<=4;k++) {
                    weight[k-1]=(a==k?good[q]:(1-good[q])/3)*(b==k?good[r]:(1-good[r])/3);
                    sum+=weight[k-1];
                }
                int q1=posteriorQuality(a,weight,sum), q2=a==b?q1:posteriorQuality(b,weight,sum);
                consensusQual[a*5+b][q*Q+r]=(byte)Math.max(q1,q2);
                posteriorChoice[a*5+b][q*Q+r]=(byte)Integer.compare(q1,q2);
                if (a!=b && q1==q2) draws++;
            }
        }
        initDraws=draws;
    }
    private static int posteriorQuality(int base,double[] weight,double sum) {
        double other=0;
        for (int k=1;k<=4;k++) if (base!=k) other+=weight[k-1];
        return (int)Math.floor(Math.min(60,-10*(Math.log10(other)-Math.log10(sum)))+.5);
    }
    void advanceInitialization(LeehomRandom rng) {
        // The upstream constructor randomly resolves ties while filling its quality table.
        for (int i=0;i<initDraws;i++) rng.nextInt();
    }
    int quality(char a,char b,int q,int r) { return consensusQual[base(a)*5+base(b)][q*Q+r]; }
    int posteriorChoice(char a,char b,int q,int r) { return posteriorChoice[base(a)*5+base(b)][q*Q+r]; }
    static int base(char c) {
        return switch(c) {
            case 'N' -> 0; case 'A' -> 1; case 'C' -> 2; case 'G' -> 3; case 'T' -> 4;
            default -> throw new IllegalArgumentException("Expected uppercase A, C, G, T or N in read; found '"+c+"'");
        };
    }
    static char complement(char c) {
        return switch(c) {
            case 'A' -> 'T'; case 'C' -> 'G'; case 'G' -> 'C'; case 'T' -> 'A'; case 'N' -> 'N';
            default -> throw new IllegalArgumentException("Unexpected read base '"+c+"'");
        };
    }
}

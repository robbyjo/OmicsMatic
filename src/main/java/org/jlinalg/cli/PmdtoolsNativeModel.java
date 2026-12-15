/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;

/** Finite likelihood products and terminal-coordinate tests in PMDtools 0.60. */
final class PmdtoolsNativeModel {
    enum Context { ALL, CPG, EXCLUDE_CPG, UDG_HALF }
    record Score(double damaged, double modern, double ratio, double logRatio) {}
    private static final double POLYMORPHISM = .001;
    private static final double MODERN_DAMAGE = .001;
    private static final double[] ANCIENT_DAMAGE = new double[999];
    static {
        for (int i=0;i<ANCIENT_DAMAGE.length;i++) ANCIENT_DAMAGE[i]=Math.pow(1-.3,i)*.3+.01;
    }
    private PmdtoolsNativeModel() {}

    static boolean fits(int[] positions,int size) {
        for (int p : positions) if (p>=size || (long)p < -size) return false;
        return true;
    }

    static boolean terminal(PmdtoolsNativeAlignment.Oriented a, int[] positions, boolean single, int baseq) {
        for (int offset : positions) {
            int i = offset < 0 ? a.read().length()+offset : offset;
            if (a.qualities().charAt(i)-33 < baseq) continue;
            char read=a.read().charAt(i), ref=a.reference().charAt(i);
            if (offset>=0 || single) {
                if (ref=='C' && read=='T') return true;
            } else if (ref=='G' && read=='A') return true;
        }
        return false;
    }

    static Score score(PmdtoolsNativeAlignment.Oriented a, boolean single, int baseq, Context context,
                       boolean udgInSamLine) throws IOException {
        int n=a.read().length();
        double damaged=1, modern=1;
        for (int i=0;i<n;i++) {
            char ref=a.reference().charAt(i), read=a.read().charAt(i);
            int q=a.qualities().charAt(i)-33, z=n-i-1;
            if (read=='N' || ref=='N' || q<baseq) continue;
            double error=Math.pow(10,-q/10.0)/3;
            if (ref=='C') {
                // The original source tests CpG twice in adjacent branches, so --noCpG only affects G.
                if (context==Context.CPG || context==Context.UDG_HALF || udgInSamLine) {
                    if (i+1>=n) break;
                    boolean cg=a.reference().charAt(i+1)=='G';
                    if (context==Context.CPG && !cg) continue;
                    if (context==Context.UDG_HALF && !cg && i!=0) continue;
                    if (context!=Context.CPG && context!=Context.UDG_HALF && udgInSamLine && !cg && i!=0 && z>1) continue;
                }
                if (read!='T' && read!='C') continue;
                boolean mismatch=read=='T';
                double left=damage(i);
                damaged*=likelihood(left,error,mismatch);
                modern*=likelihood(MODERN_DAMAGE,error,mismatch);
                if (single) {
                    // Single-strand mode multiplies this additional two-terminal term by the ordinary C term.
                    damaged*=singleLikelihood(left,damage(z),error,mismatch);
                    modern*=singleLikelihood(MODERN_DAMAGE,MODERN_DAMAGE,error,mismatch);
                }
            } else if (ref=='G' && !single) {
                boolean precededByC=a.reference().charAt(i==0 ? n-1 : i-1)=='C';
                if (context==Context.CPG && !precededByC) continue;
                if (context==Context.EXCLUDE_CPG && precededByC) continue;
                if (context==Context.UDG_HALF && !precededByC && z!=0) continue;
                if (read!='A' && read!='G') continue;
                damaged*=likelihood(damage(z),error,read=='A');
                modern*=likelihood(MODERN_DAMAGE,error,read=='A');
            }
        }
        double ratio=damaged/modern;
        if (!(ratio>0) || modern==0)
            throw new IOException("PMDtools likelihood products underflowed on this read; its original log score is undefined");
        return new Score(damaged,modern,ratio,Math.log(ratio));
    }

    private static double damage(int i) throws IOException {
        if (i>=ANCIENT_DAMAGE.length) throw new IOException("Informative position exceeds PMDtools 0.60's 999-entry damage model");
        return ANCIENT_DAMAGE[i];
    }

    private static double likelihood(double d,double e,boolean mismatch) {
        double p=POLYMORPHISM;
        double match=(1-d)*(1-e)*(1-p) + d*e*(1-p) + e*p*(1-d);
        return mismatch ? 1-match : match;
    }

    private static double singleLikelihood(double d,double other,double e,boolean mismatch) {
        double p=POLYMORPHISM;
        double match=(1-d)*(1-e)*(1-p)*(1-other) + d*e*(1-p)*(1-other)
                + other*e*(1-p)*(1-d) + e*p*(1-other)*(1-d);
        return mismatch ? 1-match : match;
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.finemap;

import java.io.IOException;
import java.math.BigInteger;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.stream.IntStream;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.CholeskyDecomposition;
import org.apache.commons.math3.linear.LUDecomposition;
import org.apache.commons.math3.linear.NonPositiveDefiniteMatrixException;
import static org.jlinalg.finemap.CaviarConfigurations.*;

/** Bayesian single-trait fine-mapping from signed Z scores and signed LD correlations. */
public final class CaviarFineMapping {
    private CaviarFineMapping() {}
    public enum Version {
        V2_0(5.7,0.1), V2_2(5.2,0.01);
        private final double variance,ridgeStep;
        Version(double variance,double ridgeStep) {this.variance=variance;this.ridgeStep=ridgeStep;}
        public double variance() {return variance;}
    }
    public record Marker(int index,int rank,double setWeight,double causalPosterior,boolean selected) {}
    public record Result(List<Marker> markers,List<Double> countPosterior,BigInteger configurations,
                         double addedToDiagonal,double logEvidence,double selectedSetWeight,
                         double allCausalInSet,double allCausalInSetGivenNonempty,
                         boolean tiedBoundary,boolean linearScaleRangeExceeded,boolean positiveDefiniteLd,long nearSingularConfigurations) {}
    @FunctionalInterface
    public interface ConfigurationSink {
        /** Indices are zero-based and in input order. The null configuration has an empty index array. */
        void write(int[] indices,double logBayesFactor,double posterior) throws IOException;
    }
    public static BigInteger configurations(int variants,int maxCausal) {
        if (maxCausal<1 || maxCausal>variants) throw new IllegalArgumentException("max-causal must be between one and the variant count");
        return count(variants,maxCausal);
    }

    /** Version selects the executable's effect variance and determinant-based ridge increment.
     * A positive configurationLimit can bound time before enumeration, zero permits all representable counts. */
    public static Result fit(double[] z,double[][] ld,int maxCausal,double gamma,double rho,
                             Version version,long configurationLimit,ConfigurationSink sink) throws IOException {
        if (z==null || ld==null || version==null || z.length!=ld.length || z.length==0)
            throw new IllegalArgumentException("Supply one nonempty Z vector and matching square LD matrix");
        if (!(gamma>0 && gamma<1) || !(rho>0 && rho<=1) || configurationLimit<0)
            throw new IllegalArgumentException("Require 0 < gamma < 1, 0 < rho <= 1 and a nonnegative configuration limit");
        int n=z.length;
        BigInteger configs=configurations(n,maxCausal);
        if (configs.compareTo(BigInteger.valueOf(configurationLimit==0?Long.MAX_VALUE:configurationLimit))>0)
            throw new IllegalArgumentException("Exact enumeration needs "+configs+" configurations. Reduce the locus or max-causal, or increase an explicit --max-configurations limit.");
        validate(z,ld);
        LdCheck check=sourceRidge(ld,version);
        double ridge=check.ridge;
        double priorOdds=Math.log(gamma)-Math.log1p(-gamma);
        double[] hist=emptyLogMass(maxCausal+1), marginal=emptyLogMass(n);
        int[] axis=IntStream.range(0,n).toArray();
        var distribution=new CaviarConfigurations(ld,z,axis,maxCausal,version.variance,ridge,priorOdds,
            (ix,k,bf,w)->{
                hist[k]=plus(hist[k],w);
                for (int i=0;i<k;i++) marginal[ix[i]]=plus(marginal[ix[i]],w);
            });
        distribution.run();
        double norm=sum(hist,0), nonempty=sum(hist,1), totalMarginal=sum(marginal,0);
        double logEvidence=norm+n*Math.log1p(-gamma);
        Integer[] sorted=IntStream.range(0,n).boxed().toArray(Integer[]::new);
        Arrays.sort(sorted,Comparator.<Integer>comparingDouble(i->marginal[i]).reversed().thenComparingInt(i->i));
        int[] ranks=new int[n];
        double[] weights=new double[n];
        double coverage=0;
        int size=0;
        for (int i:sorted) {
            ranks[i]=++size;
            weights[i]=Math.exp(marginal[i]-totalMarginal);
        }
        size=0;
        do {coverage+=weights[sorted[size++]];} while(size<n && (rho==1 || coverage<rho));
        boolean tie=false;
        if (size<n) {
            double first=marginal[sorted[size-1]], next=marginal[sorted[size]];
            tie=Math.abs(first-next)<=32*Math.ulp(Math.max(1,Math.max(Math.abs(first),Math.abs(next))));
        }
        int selectedSize=size;
        int[] selected=Arrays.stream(axis).filter(i->ranks[i]<=selectedSize).toArray();
        double[] covered=emptyLogMass(2);
        if (selectedSize==n && sink==null) {
            covered[0]=norm;covered[1]=nonempty;
        } else {
            new CaviarConfigurations(ld,z,sink==null?selected:axis,maxCausal,version.variance,ridge,priorOdds,
                (ix,k,bf,w)->{
                    if (sink!=null) sink.write(Arrays.copyOf(ix,k),bf,Math.exp(w-norm));
                    for (int i=0;i<k;i++) if (ranks[ix[i]]>selectedSize) return;
                    covered[0]=plus(covered[0],w);
                    if (k>0) covered[1]=plus(covered[1],w);
                }).run();
        }
        List<Marker> markers=new ArrayList<>(n);
        for(int i=0;i<n;i++) markers.add(new Marker(i,ranks[i],weights[i],Math.exp(marginal[i]-norm),ranks[i]<=size));
        List<Double> probabilities=Arrays.stream(hist).map(x->Math.exp(x-norm)).boxed().toList();
        double expectedCount=0;
        for(int k=1;k<probabilities.size();k++) expectedCount+=k*probabilities.get(k);
        double pipSum=markers.stream().mapToDouble(Marker::causalPosterior).sum();
        requireMass(Arrays.stream(weights).sum(),1);
        requireMass(probabilities.stream().mapToDouble(Double::doubleValue).sum(),1);
        requireMass(pipSum,expectedCount);
        boolean range=logEvidence>Math.log(Double.MAX_VALUE) || logEvidence<Math.log(Double.MIN_VALUE)
                || version==Version.V2_0 && (distribution.linearOverflow || n*Math.log1p(-gamma)<Math.log(Double.MIN_VALUE));
        return new Result(List.copyOf(markers),probabilities,configs,ridge,logEvidence,Math.min(1,coverage),
                probability(covered[0],norm),probability(covered[1],nonempty),tie,range,check.positive,distribution.nearSingular);
    }
    private static void requireMass(double observed,double expected) {
        if (!Double.isFinite(observed) || Math.abs(observed-expected)>1e-8*Math.max(1,expected))
            throw new ArithmeticException("Posterior mass lost floating-point precision. Inspect extreme Z scores and verify the input scale.");
    }
    private static double probability(double logMass,double denominator) {
        double p=Math.exp(logMass-denominator);
        if(p>1) requireMass(p,1);
        return Math.min(1,p);
    }
    private static void validate(double[] z,double[][] ld) {
        int n=z.length;
        for (int i=0;i<n;i++) {
            if (!Double.isFinite(z[i]) || ld[i]==null || ld[i].length!=n)
                throw new IllegalArgumentException("Nonfinite Z score or wrong LD dimensions at row "+(i+1));
            for (int j=0;j<n;j++)
                if (!Double.isFinite(ld[i][j]) || Math.abs(ld[i][j])>1.000001)
                    throw new IllegalArgumentException("Invalid LD correlation at row "+(i+1));
            if (Math.abs(ld[i][i]-1)>1e-6) throw new IllegalArgumentException("Raw LD must have unit diagonal");
            for (int j=0;j<i;j++) if (Math.abs(ld[i][j]-ld[j][i])>1e-8)
                throw new IllegalArgumentException("LD is asymmetric at rows "+(i+1)+" and "+(j+1));
        }
    }
    private record LdCheck(double ridge, boolean positive) {}
    private static LdCheck sourceRidge(double[][] ld,Version version) {
        var adjusted=new Array2DRowRealMatrix(ld,true);
        double ridge=0;
        while (true) {
            for (int i=0;i<ld.length;i++) adjusted.setEntry(i,i,ld[i][i]+ridge);
            double determinant=new LUDecomposition(adjusted,Double.MIN_VALUE).getDeterminant();
            if (determinant>0) {
                try {new CholeskyDecomposition(adjusted,1e-8,0);}
                catch (NonPositiveDefiniteMatrixException invalid) {
                    return new LdCheck(ridge,false);
                }
                return new LdCheck(ridge,true);
            }
            ridge+=version.ridgeStep;
        }
    }
}

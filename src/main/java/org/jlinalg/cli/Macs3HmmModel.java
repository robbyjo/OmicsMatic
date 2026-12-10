/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Set;

/** Posterior decoding of the three-state, four-signal models serialized by MACS3 3.0.3. */
final class Macs3HmmModel {
    final int binsize, open, nuc, bg;
    final String family;
    private final double[] start;
    private final double[][] transitions, locations;
    private final double[][][] factors = new double[3][4][4];
    private final double[] logVolume = new double[3];

    static Macs3HmmModel read(Path path) throws IOException {
        try (var reader = Files.newBufferedReader(path)) {
            return new Macs3HmmModel(JsonParser.parseReader(reader).getAsJsonObject());
        }
    }

    private Macs3HmmModel(JsonObject json) {
        if (integer(json,"n_features") != 4) throw new IllegalArgumentException("Expected four fragment signals in the MACS3 model");
        binsize = integer(json,"hmm_binsize");
        if (binsize < 1) throw new IllegalArgumentException("Model bin size must be positive");
        open = integer(json,"i_open_region");
        nuc = integer(json,"i_nucleosomal_region");
        bg = integer(json,"i_background_region");
        if (open==nuc || open==bg || nuc==bg || Math.min(open,Math.min(nuc,bg))<0 || Math.max(open,Math.max(nuc,bg))>2)
            throw new IllegalArgumentException("Model state indices must be a permutation of 0, 1 and 2");
        start = vector(json.get("startprob"),3,"startprob");
        transitions = matrix(json.get("transmat"),3,3,"transmat");
        logDistribution(start,"startprob");
        for (double[] row:transitions) logDistribution(row,"transmat");
        family = json.has("hmm_type") ? json.get("hmm_type").getAsString() : "gaussian";
        if (!Set.of("gaussian","poisson").contains(family)) throw new IllegalArgumentException("Unknown MACS3 model type "+family);
        if (family.equals("poisson")) {
            locations = matrix(json.get("lambdas"),3,4,"lambdas");
            for (double[] row:locations) for (double x:row)
                if (x<0) throw new IllegalArgumentException("Negative Poisson mean");
            return;
        }
        locations = matrix(json.get("means"),3,4,"means");
        String type = json.get("covariance_type").getAsString();
        if (!Set.of("diag","full").contains(type)) throw new IllegalArgumentException("Unknown covariance type "+type);
        JsonArray covars = array(json.get("covars"),3,"covars");
        for (int k=0;k<3;k++) {
            double[][] cov;
            if (type.equals("diag")) {
                cov = new double[4][4];
                double[] variances = vector(covars.get(k),4,"covars");
                for (int j=0;j<4;j++) cov[j][j]=variances[j];
            } else {
                cov=matrix(covars.get(k),4,4,"covars");
            }
            for (int i=0;i<4;i++) {
                for (int j=0;j<=i;j++) {
                    if (Math.abs(cov[i][j]-cov[j][i])>1e-8+1e-5*Math.abs(cov[j][i]))
                        throw new IllegalArgumentException("Asymmetric Gaussian covariance at state "+k);
                    double value=cov[i][j];
                    for (int q=0;q<j;q++) value-=factors[k][i][q]*factors[k][j][q];
                    if (i==j) {
                        if (!(value>0)) throw new IllegalArgumentException("Gaussian covariance is not positive definite at state "+k);
                        factors[k][i][j]=Math.sqrt(value);
                        logVolume[k]+=Math.log(factors[k][i][j]);
                    } else factors[k][i][j]=value/factors[k][j][j];
                }
            }
        }
    }

    private static int integer(JsonObject json,String key) {
        if (!json.has(key)) throw new IllegalArgumentException("Missing MACS3 model field "+key);
        return json.get(key).getAsBigDecimal().intValueExact();
    }

    private static JsonArray array(JsonElement data,int length,String name) {
        if (data==null || !data.isJsonArray() || data.getAsJsonArray().size()!=length)
            throw new IllegalArgumentException("Invalid dimensions for "+name);
        return data.getAsJsonArray();
    }

    private static double[] vector(JsonElement data,int length,String name) {
        JsonArray values=array(data,length,name);
        double[] result=new double[length];
        for (int i=0;i<length;i++) {
            result[i]=values.get(i).getAsDouble();
            if (!Double.isFinite(result[i])) throw new IllegalArgumentException("Nonfinite value in "+name);
        }
        return result;
    }

    private static double[][] matrix(JsonElement data,int rows,int columns,String name) {
        JsonArray entries=array(data,rows,name);
        double[][] result=new double[rows][];
        for (int i=0;i<rows;i++) result[i]=vector(entries.get(i),columns,name);
        return result;
    }

    private static void logDistribution(double[] row,String field) {
        double sum=0;
        for (double x:row) {
            if (x<0 || x>1) throw new IllegalArgumentException("Invalid probability in "+field);
            sum+=x;
        }
        if (Math.abs(sum-1)>1.01e-5) throw new IllegalArgumentException("Probabilities must sum to one in "+field);
        for (int i=0;i<row.length;i++) row[i]=Math.log(row[i]);
    }

    void emission(double[] signal,double[] result,int offset) {
        for (double x:signal)
            if (!Double.isFinite(x) || (family.equals("poisson") && (x<0 || Math.rint(x)!=x)))
                throw new IllegalArgumentException("Expected finite extracted signals and nonnegative integer counts for a Poisson model");
        double[] solved=new double[4];
        for (int k=0;k<3;k++) {
            double score=0;
            if (family.equals("poisson")) {
                // The log-factorial term depends only on the observation and cancels in posterior ratios.
                for (int f=0;f<4;f++) {
                    double mean=locations[k][f];
                    score-=mean;
                    if (signal[f]>0) score+=signal[f]*Math.log(mean);
                }
            } else {
                score=-logVolume[k];
                for (int f=0;f<4;f++) {
                    double delta=signal[f]-locations[k][f];
                    for (int j=0;j<f;j++) delta-=factors[k][f][j]*solved[j];
                    solved[f]=delta/factors[k][f][f];
                    score-=0.5*solved[f]*solved[f];
                }
            }
            result[offset+k]=score;
        }
        normalize(result,offset);
    }

    private static double logSum(double a,double b,double c) {
        double high=Math.max(a,Math.max(b,c));
        if (high==Double.NEGATIVE_INFINITY) return high;
        return high+Math.log(Math.exp(a-high)+Math.exp(b-high)+Math.exp(c-high));
    }

    private static void normalize(double[] values,int i) {
        double total=logSum(values[i],values[i+1],values[i+2]);
        if (!Double.isFinite(total)) throw new IllegalArgumentException("No finite HMM probability for a bin. Check signals, state transitions and model");
        for (int k=0;k<3;k++) values[i+k]-=total;
    }

    /** Run one independent sequence and replace its emissions with full forward-backward posteriors. */
    void posterior(double[] emission) {
        if (emission.length==0 || emission.length%3!=0) throw new IllegalArgumentException("Empty or invalid HMM sequence");
        double[] forward=new double[emission.length];
        for (int k=0;k<3;k++) forward[k]=start[k]+emission[k];
        normalize(forward,0);
        for (int i=3;i<forward.length;i+=3) {
            for (int k=0;k<3;k++)
                forward[i+k]=emission[i+k]+logSum(forward[i-3]+transitions[0][k],forward[i-2]+transitions[1][k],
                        forward[i-1]+transitions[2][k]);
            normalize(forward,i);
        }
        double[] back=new double[3], next=new double[3], weighted=new double[3];
        for (int i=emission.length-3;i>=0;i-=3) {
            for (int k=0;k<3;k++) {
                weighted[k]=emission[i+k]+back[k];
                emission[i+k]=forward[i+k]+back[k];
            }
            normalize(emission,i);
            for (int k=0;k<3;k++) emission[i+k]=Math.exp(emission[i+k]);
            if (i>0) {
                for (int k=0;k<3;k++) next[k]=logSum(transitions[k][0]+weighted[0],
                        transitions[k][1]+weighted[1],transitions[k][2]+weighted[2]);
                normalize(next,0);
                double[] previous=back;
                back=next;
                next=previous;
            }
        }
    }
}

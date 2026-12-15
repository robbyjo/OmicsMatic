/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.TreeMap;
import org.jlinalg.stats.NumpyRandomState;

/** CPU soft-clustering and ridge integration from the 0.1.7/0.1.8 Harmony-PyTorch releases. */
final class HarmonyPytorchNative {
    private HarmonyPytorchNative() {}

    record Options(Integer nClusters, int maxIterHarmony, int maxIterClustering,
            double tolHarmony, double tolClustering, double ridgeLambda, double sigma,
            double blockProportion, double theta, int tau, String correctionMethod, long randomState,
            String kmeansProfile) {
        static Options defaults() {
            return new Options(null, 10, 200, 1e-4, 1e-5, 1, .1, .05, 2, 0, "fast", 0, "legacy");
        }
    }

    record Result(double[][] corrected, int clusters, int batches, int harmonyIterations,
                  int[] clusteringIterations, double[] objectives, boolean converged) {}

    static Result integrate(double[][] pcs, String[] jointBatches, Options opt) {
        if (pcs == null || jointBatches == null || pcs.length == 0 || pcs.length != jointBatches.length
                || pcs[0] == null || pcs[0].length == 0) throw new IllegalArgumentException("Empty or unaligned cell coordinates");
        int n = pcs.length, p = pcs[0].length;
        int k = opt.nClusters() == null ? Math.min(100, n / 30) : opt.nClusters();
        if (k <= 0 || k > n) throw new IllegalArgumentException("Specify --n-clusters between 1 and the cell count; the upstream automatic value is floor(N/30), capped at 100");
        if (!(opt.blockProportion() > 0 && opt.blockProportion() <= 1) || (int)(n * opt.blockProportion()) < 1)
            throw new IllegalArgumentException("Increase --block-proportion so floor(cells * proportion) is at least 1");
        if (!(opt.ridgeLambda() > 0 && Float.isFinite((float)opt.ridgeLambda()))
                || !(opt.sigma() > 0 && Float.isFinite((float)opt.sigma())))
            throw new IllegalArgumentException("Native CPU correction requires finite positive --ridge-lambda and --sigma");
        if (opt.maxIterHarmony() < 1 || opt.maxIterClustering() < 0 || opt.tau() < 0
                || !Float.isFinite((float)opt.theta()) || !Double.isFinite(opt.tolHarmony()) || !Double.isFinite(opt.tolClustering()))
            throw new IllegalArgumentException("Invalid iteration limits, diversity penalty or convergence parameters");
        if (!"legacy".equals(opt.kmeansProfile()) && !"weighted".equals(opt.kmeansProfile()))
            throw new IllegalArgumentException("Use a legacy or weighted sklearn KMeans initialization profile");
        if (!"fast".equals(opt.correctionMethod()) && !"original".equals(opt.correctionMethod()))
            throw new IllegalArgumentException("Use fast or original ridge correction");
        TreeMap<String,Integer> levels = new TreeMap<>();
        float[][] original = new float[n][p];
        for (int i = 0; i < n; i++) {
            if (jointBatches[i] == null || jointBatches[i].isEmpty()) throw new IllegalArgumentException("Missing batch value");
            levels.put(jointBatches[i], 0);
            if (pcs[i] == null || pcs[i].length != p) throw new IllegalArgumentException("Ragged coordinate matrix");
            for (int j = 0; j < p; j++) {
                original[i][j] = (float)pcs[i][j];
                if (!Float.isFinite(original[i][j])) throw new IllegalArgumentException("Coordinates must be finite float32 values");
            }
        }
        int batchId = 0;
        for (var e : levels.entrySet()) e.setValue(batchId++);
        int[] batch = new int[n], sizes = new int[levels.size()];
        for (int i = 0; i < n; i++) { batch[i] = levels.get(jointBatches[i]); sizes[batch[i]]++; }
        float[] prior = new float[sizes.length], theta = new float[sizes.length];
        for (int b = 0; b < sizes.length; b++) {
            prior[b] = sizes[b] / (float)n;
            float discount = opt.tau() == 0 ? 0 : (float)Math.exp(-sizes[b] / ((float)k * opt.tau()));
            theta[b] = (float)opt.theta() * (1 - discount * discount);
        }
        NumpyRandomState rng = new NumpyRandomState(opt.randomState());
        float[][] z = normalizedRows(original);
        float[][] centers = HarmonyPytorchKmeans.fit(z, k, rng, opt.kmeansProfile());
        for (float[] row : centers) normalize(row);
        float sigma = (float)opt.sigma();
        float[][] r = new float[n][k], observed = new float[sizes.length][k], expected = new float[sizes.length][k];
        for (int i = 0; i < n; i++) {
            membership(z[i], centers, sigma, null, r[i]);
            for (int g = 0; g < k; g++) observed[batch[i]][g] += r[i][g];
        }
        float[] mass = new float[k];
        for (float[] row : r) for (int g = 0; g < k; g++) mass[g] += row[g];
        for (int b = 0; b < sizes.length; b++) for (int g = 0; g < k; g++) expected[b][g] = prior[b] * mass[g];
        var history = new ArrayList<Float>();
        history.add(objective(z, centers, r, theta, sigma, expected, observed));
        int[] iterations = new int[opt.maxIterHarmony()];
        float[][] corrected = null;
        boolean converged = false;
        int outer = 0;
        while (outer < iterations.length) {
            iterations[outer] = cluster(z, r, observed, expected, batch, prior, theta, opt, rng, history);
            corrected = correct(original, r, batch, observed, (float)opt.ridgeLambda(), opt.correctionMethod());
            outer++;
            int t = history.size();
            if (t > 1 && history.get(t-2) - history.get(t-1) < opt.tolHarmony() * Math.abs(history.get(t-2))) {
                converged = true;
                break;
            }
            if (outer < iterations.length) z = normalizedRows(corrected);
        }
        double[][] result = new double[n][p];
        for (int i = 0; i < n; i++) for (int j = 0; j < p; j++) result[i][j] = corrected[i][j];
        return new Result(result,k,sizes.length,outer,Arrays.copyOf(iterations,outer),
                history.stream().mapToDouble(Float::doubleValue).toArray(),converged);
    }

    private static float[][] normalizedRows(float[][] x) {
        float[][] out = new float[x.length][];
        for (int i = 0; i < x.length; i++) { out[i] = x[i].clone(); normalize(out[i]); }
        return out;
    }

    private static void normalize(float[] x) {
        float squares = 0;
        for (float v : x) squares += v * v;
        float scale = Math.max((float)Math.sqrt(squares), 1e-12f);
        for (int j = 0; j < x.length; j++) x[j] /= scale;
    }

    private static float dot(float[] x, float[] y) {
        float sum = 0;
        for (int j = 0; j < x.length; j++) sum += x[j] * y[j];
        return sum;
    }

    private static void membership(float[] z, float[][] centers, float sigma, float[] penalty, float[] row) {
        float sum = 0;
        for (int g = 0; g < centers.length; g++) {
            row[g] = (float)Math.exp((-2 / sigma) * (1 - dot(z, centers[g])));
            if (penalty != null) row[g] *= penalty[g];
            sum += row[g];
        }
        if (!(sum > 0) || !Float.isFinite(sum))
            throw new IllegalArgumentException("Nonfinite or zero soft-cluster probability mass; check sigma, input scale and diversity settings");
        float denom = Math.max(sum, 1e-12f);
        for (int g = 0; g < row.length; g++) row[g] /= denom;
    }

    private static int cluster(float[][] z,float[][] r,float[][] observed,float[][] expected,int[] batch,
                               float[] prior,float[] theta,Options opt,NumpyRandomState rng,ArrayList<Float> history) {
        int n=z.length, k=r[0].length, p=z[0].length, block=(int)(n*opt.blockProportion());
        int[] order=new int[n];
        float[][] centers = new float[k][p], removed = new float[prior.length][k], penalty = new float[prior.length][k];
        float[] mass = new float[k], recent = new float[4];
        float sigma=(float)opt.sigma();
        for (int iter=0; iter<opt.maxIterClustering(); iter++) {
            for (float[] row : centers) Arrays.fill(row,0);
            for (int i=0; i<n; i++) for(int g=0; g<k; g++) {
                float w=r[i][g];
                for (int j=0; j<p; j++) centers[g][j]+=w*z[i][j];
            }
            for (float[] row : centers) normalize(row);
            for (int i=0; i<n; i++) order[i]=i;
            for (int i=n-1; i>0; i--) {
                int at=HarmonyPytorchKmeans.numpyIndex(rng,i), tmp=order[i]; order[i]=order[at]; order[at]=tmp;
            }
            for (int from=0; from<n; from+=block) {
                int to=Math.min(n,from+block);
                updateTotals(r,order,from,to,batch,prior,removed,mass,observed,expected,-1);
                for (int b=0;b<prior.length;b++) for(int g=0;g<k;g++)
                    penalty[b][g]=(float)Math.pow((expected[b][g]+1)/(observed[b][g]+1),theta[b]);
                for (int at=from; at<to; at++) {
                    int i=order[at];
                    membership(z[i],centers,sigma,penalty[batch[i]],r[i]);
                }
                updateTotals(r,order,from,to,batch,prior,removed,mass,observed,expected,1);
            }
            float cur=objective(z,centers,r,theta,sigma,expected,observed);
            recent[iter%4]=cur;
            if (iter>=3) {
                float previous=0,next=0;
                for (int d=0;d<3;d++) {
                    previous+=recent[(iter-1-d)%4];
                    next+=recent[(iter-d)%4];
                }
                if (previous-next < opt.tolClustering()*Math.abs(previous)) {
                    history.add(cur);
                    return iter+1;
                }
            }
        }
        return opt.maxIterClustering();
    }

    private static void updateTotals(float[][] r,int[] order,int from,int to,int[] batch,float[] prior,
            float[][] block,float[] mass,float[][] observed,float[][] expected,int sign) {
        for (float[] row : block) Arrays.fill(row,0);
        Arrays.fill(mass,0);
        for(int at=from;at<to;at++) {
            int i=order[at];
            for(int g=0;g<mass.length;g++) {block[batch[i]][g]+=r[i][g];mass[g]+=r[i][g];}
        }
        for (int b=0;b<prior.length;b++) for (int g=0;g<mass.length;g++) {
            observed[b][g]+=sign*block[b][g];
            expected[b][g]+=sign*(prior[b]*mass[g]);
        }
    }

    private static float objective(float[][] z,float[][] centers,float[][] r,float[] theta,float sigma,
                                   float[][] expected,float[][] observed) {
        double error=0,entropy=0,diversity=0;
        for(int i=0;i<z.length;i++) {
            float mass=0; for(float w:r[i]) mass+=w;
            for(int g=0;g<centers.length;g++) {
                error+=r[i][g]*2*(1-dot(z[i],centers[g]));
                float prob=r[i][g]/mass;
                float bounded=Math.max(Math.ulp(1f),Math.min(1-Math.ulp(1f),prob));
                entropy+=prob*(float)Math.log(bounded);
            }
        }
        for(int b=0;b<theta.length;b++) for(int g=0;g<centers.length;g++)
            diversity+=theta[b]*observed[b][g]*(float)Math.log((observed[b][g]+1)/(expected[b][g]+1));
        return (float)((float)error+sigma*(float)entropy+sigma*(float)diversity);
    }
    /** Correct original (un-normalized) coordinates with intercept-exempt ridge regression for each cluster. */
    private static float[][] correct(float[][] input, float[][] r, int[] batch, float[][] trackedObserved,
                                     float lambda, String method) {
        int n = input.length, p = input[0].length, groups = trackedObserved.length;
        float[][] out = new float[n][];
        for (int i = 0; i < n; i++) out[i] = input[i].clone();
        for (int g = 0; g < r[0].length; g++) {
            float[][] rhs = new float[groups + 1][p];
            float[] direct = new float[groups];
            float total = 0;
            for (int i = 0; i < n; i++) {
                int b = batch[i];
                float w = r[i][g];
                total += w;
                direct[b] += w;
                for (int j = 0; j < p; j++) {
                    float term = w * input[i][j];
                    rhs[0][j] += term;
                    rhs[b + 1][j] += term;
                }
            }
            float[][] coefficients;
            if (method.equals("fast")) {
                float[] o = new float[groups];
                for (int b = 0; b < groups; b++) o[b] = trackedObserved[b][g];
                coefficients = fastCoefficients(o, rhs, lambda);
            } else {
                coefficients = originalCoefficients(direct, total, rhs, lambda);
            }
            for (int i = 0; i < n; i++) for (int j = 0; j < p; j++)
                out[i][j] -= r[i][g] * coefficients[batch[i]][j];
        }
        return out;
    }

    private static float[][] fastCoefficients(float[] observed, float[][] rhs, float lambda) {
        int bCount = observed.length, p = rhs[0].length;
        float[] factor = new float[bCount], off = new float[bCount];
        float total = 0, adjustment = 0;
        for (int b = 0; b < bCount; b++) {
            float mass = observed[b];
            factor[b] = 1 / (mass + lambda);
            off[b] = -factor[b] * mass;
            total += mass;
            adjustment -= factor[b] * (mass * mass);
        }
        float inverse = 1 / (total + adjustment);
        if (!Float.isFinite(inverse)) throw new IllegalArgumentException("Singular fast ridge correction; review the number of clusters, lambda and input scale");
        float[][] weights = new float[bCount][p];
        for (int b = 0; b < bCount; b++) {
            float intercept = off[b] * inverse;
            for(int j=0;j<p;j++) weights[b][j]=intercept*rhs[0][j];
            for (int c = 0; c < bCount; c++) {
                float coefficient = intercept * off[c];
                if (b == c) coefficient += factor[b];
                for (int j = 0; j < p; j++) weights[b][j] += coefficient * rhs[c+1][j];
            }
        }
        return weights;
    }

    private static float[][] originalCoefficients(float[] observed, float total, float[][] rhs, float lambda) {
        int size = observed.length + 1, p = rhs[0].length;
        float[][] matrix = new float[size][size * 2];
        matrix[0][0] = total;
        for (int i = 0; i < size; i++) matrix[i][size+i] = 1;
        for (int i = 1; i < size; i++) {
            matrix[0][i] = matrix[i][0] = observed[i-1];
            matrix[i][i] = observed[i-1] + lambda;
        }
        for (int j = 0; j < size; j++) {
            int max = j;
            for (int i = j+1; i < size; i++) if (Math.abs(matrix[i][j]) > Math.abs(matrix[max][j])) max = i;
            if (matrix[max][j] == 0) throw new IllegalArgumentException("Singular original ridge correction");
            float[] temp = matrix[j]; matrix[j] = matrix[max]; matrix[max] = temp;
            float pivot = matrix[j][j];
            for (int c = j; c < 2*size; c++) matrix[j][c] /= pivot;
            for (int i = 0; i < size; i++) if (i != j) {
                float scale = matrix[i][j];
                for (int c = j; c < 2*size; c++) matrix[i][c] -= scale * matrix[j][c];
            }
        }
        float[][] weights = new float[observed.length][p];
        for (int b = 0; b < weights.length; b++) for (int c = 0; c < size; c++)
            for (int j = 0; j < p; j++) weights[b][j] += matrix[b+1][size+c] * rhs[c][j];
        return weights;
    }
}

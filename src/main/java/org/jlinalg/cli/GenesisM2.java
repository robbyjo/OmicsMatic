/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Zhang et al., Nat Genet 2018, doi:10.1038/s41588-018-0193-x.
 * Independent implementation of the GENESIS 1.0 univariate two-component
 * fit (yandorazhang/GENESIS e4e6894d, R/genesis.R and src/EM_EM.cpp).
 * The caller supplies the filtered LD join and retains unmatched-tag diagnostics.
 */
final class GenesisM2 {
    private static final int INITIAL_CAP = 10, MAX_CAP = 20;
    private static final double LOG_NORMALIZER = .5*Math.log(2*Math.PI);

    /** Parameter order throughout is pi, sigma squared, a. Iterations are counted from one. */
    record Result(double pi, double sigma2, double a, double h2, double seH2, double causal,
                  double seCausal, double llk, double ds, double aic, double bic, int iterations,
                  int c0, boolean converged, double[][] information, double[][] j, double[][] covariance,
                  double[] start) {
        double sePi() { return Math.sqrt(covariance[0][0]); }
        double seSigma2() { return Math.sqrt(covariance[1][1]); }
        double seA() { return Math.sqrt(covariance[2][2]); }
    }

    private record Parameters(double pi, double sigma2, double a) {}
    private record Expectation(double llk, double pi) {}

    // The original accumulates many scalar reductions in extended precision.
    private static final class Sum {
        double value, correction;

        void add(double x) {
            double y = x-correction;
            double next = value+y;
            correction = (next-value)-y;
            value = next;
        }
    }

    /**
     * All rows with the same Nstar share the conditional count probabilities.
     * Form successive log ratios, omitting the common (1-pi)^Nstar factor,
     * then normalize over 0..min(c0,Nstar) for the composite likelihood.
     */
    private static final class Prior {
        final int size;
        final double[] logRatio, logMass, mass;
        int limit;

        Prior(int size) {
            this.size = size;
            int length = Math.min(MAX_CAP,size)+1;
            logRatio = new double[length];
            logMass = new double[length];
            mass = new double[length];
            for (int j=1;j<length;j++) logRatio[j] = Math.log((size-j+1.0)/j);
        }

        void update(double logOdds,int cap) {
            limit = Math.min(cap,size);
            double largest = 0;
            logMass[0] = 0;
            for (int j=1;j<=limit;j++) {
                logMass[j] = logMass[j-1]+logRatio[j]+logOdds;
                largest = Math.max(largest,logMass[j]);
            }
            double sum = 0;
            for (int j=0;j<=limit;j++) sum += mass[j] = Math.exp(logMass[j]-largest);
            double norm = largest+Math.log(sum);
            for (int j=0;j<=limit;j++) {
                logMass[j] -= norm;
                mass[j] /= sum;
            }
        }
    }

    private final int rows, panelSize;
    private final double[] b2, variance, loading, weights;
    private final Prior[] prior;
    private final Map<Integer,Prior> counts = new HashMap<>();
    private final double minVariance, totalTagged, meanN;
    private final List<String> warnings;
    private int varianceResets, tailRescales;

    static Result fit(double[] z,double[] n,double[] ld,int[] nstar,int[][] tags,
                      int m,int maxIterations,List<String> warnings) throws IOException {
        if (z==null || n==null || ld==null || nstar==null || tags==null || warnings==null
                || z.length!=n.length || z.length!=ld.length || z.length!=nstar.length
                || z.length!=tags.length || z.length<2 || m<1 || maxIterations<1)
            throw new IOException("Supply matching M2 arrays for at least two markers, positive M and an iteration limit");
        GenesisM2 model = new GenesisM2(z,n,ld,nstar,tags,m,warnings);
        return model.estimate(model.initialize(ld),tags,maxIterations);
    }

    private GenesisM2(double[] z,double[] n,double[] ld,int[] nstar,int[][] tags,
                      int m,List<String> warnings) throws IOException {
        this.warnings = warnings;
        rows = z.length;
        panelSize = m;
        b2 = new double[rows];
        variance = new double[rows];
        loading = new double[rows];
        prior = new Prior[rows];
        double minimum = Double.POSITIVE_INFINITY;
        Sum sample = new Sum();
        long tagged = 0, cells = 0, self = 0;
        for (int k=0;k<rows;k++) {
            if (!Double.isFinite(z[k]) || !Double.isFinite(n[k]) || !(n[k]>0)
                    || !Double.isFinite(ld[k]) || ld[k]<0 || nstar[k]<1 || tags[k]==null)
                throw new IOException("Check finite Z, positive N and Nstar, nonnegative LD and tags at M2 row "+(k+1));
            for (int neighbor:tags[k]) {
                if (neighbor<0 || neighbor>=rows)
                    throw new IOException("Invalid matched tag index at M2 row "+(k+1));
                if (neighbor==k) self++;
            }
            double beta = z[k]/Math.sqrt(n[k]);
            b2[k] = beta*beta;
            variance[k] = 1/n[k];
            if (!Double.isFinite(b2[k]) || !Double.isFinite(variance[k]))
                throw new IOException("Unrepresentable effect or sampling variance at M2 row "+(k+1));
            minimum = Math.min(minimum,variance[k]);
            loading[k] = ld[k]/nstar[k];
            prior[k] = counts.computeIfAbsent(nstar[k],Prior::new);
            tagged += nstar[k];
            sample.add(n[k]);
            cells += prior[k].mass.length;
        }
        if (self>0) warnings.add(self+" explicit self tags contribute again to J. Check the LD neighbor list.");
        if (cells>Integer.MAX_VALUE-8 || 8*cells+64L*rows>Runtime.getRuntime().maxMemory()*.85)
            throw new IOException("M2 posterior storage exceeds the Java heap budget. Increase -Xmx for this panel");
        weights = new double[(int)cells];
        minVariance = minimum;
        totalTagged = tagged;
        meanN = sample.value/rows;
    }

    private Parameters initialize(double[] ld) throws IOException {
        // OLS of the squared z statistic on LD * mean(N) / M, with intercept.
        boolean variable = false;
        Sum sx = new Sum(), sy = new Sum(), xx = new Sum(), xy = new Sum();
        for (int k=0;k<rows;k++) {
            variable |= ld[k]!=ld[0];
            sx.add(ld[k]*meanN/panelSize);
            sy.add(b2[k]/variance[k]);
        }
        double mx = sx.value/rows, my = sy.value/rows;
        for (int k=0;k<rows;k++) {
            double dx = ld[k]*meanN/panelSize-mx;
            xx.add(dx*dx);
            xy.add(dx*(b2[k]/variance[k]-my));
        }
        if (!variable || !(xx.value>0) || !Double.isFinite(xx.value))
            throw new IOException("M2 initialization requires varying LD scores. Check the matched panel");
        double slope = xy.value/xx.value, pi = .01;
        double sigma2 = slope/(panelSize*pi);
        double a = (my-slope*mx-1)/panelSize;
        if (sigma2<0) {
            warnings.add("Negative initial LD slope. Using the GENESIS starting variances 1e-5 and 2e-6. Inspect LD matching and study power.");
            sigma2 = 1e-5;
            a = 2e-6;
        }
        // Retrying with pi=.005 as in R cannot rescue a nonpositive j=0 variance.
        if (!Double.isFinite(sigma2) || !Double.isFinite(a) || !(minVariance+a>0))
            throw new IOException("Invalid M2 starting variance. Check M, LD scores and effective sample sizes");
        return new Parameters(pi,sigma2,a);
    }

    /** One E-step. Weights are stored consecutively by row, without padding. */
    private Expectation expectation(Parameters p,int cap) throws IOException {
        if (!(p.pi>0 && p.pi<1) || !(minVariance+p.a>0))
            throw new IOException("M2 hit a probability or variance boundary. Check the LD panel, M and study power");
        double logOdds = Math.log(p.pi)-Math.log1p(-p.pi);
        for (Prior q:counts.values()) q.update(logOdds,cap);
        Sum logL = new Sum(), expected = new Sum();
        int offset = 0;
        for (int k=0;k<rows;k++) {
            Prior q = prior[k];
            double base = variance[k]+p.a, increment = p.sigma2*loading[k], half = -.5*b2[k];
            double sum = 0, scale = 0;
            for (int j=0;j<=q.limit;j++) {
                double v = base+j*increment;
                sum += weights[offset+j] = q.mass[j]*Math.exp(half/v)/Math.sqrt(v);
            }
            if (sum<Double.MIN_NORMAL) {
                // Shift all components together in the far normal tail.
                tailRescales++;
                scale = Double.NEGATIVE_INFINITY;
                for (int j=0;j<=q.limit;j++) {
                    double v = base+j*increment;
                    double term = q.logMass[j]+half/v-.5*Math.log(v);
                    weights[offset+j] = term;
                    scale = Math.max(scale,term);
                }
                sum = 0;
                for (int j=0;j<=q.limit;j++) sum += weights[offset+j] = Math.exp(weights[offset+j]-scale);
            }
            if (!(sum>0) || !Double.isFinite(sum))
                throw new IOException("Nonfinite M2 density at row "+(k+1)+". Check Z, N and LD");
            logL.add(Math.log(sum)+scale-LOG_NORMALIZER);
            double inverse = 1/sum, count = 0;
            for (int j=0;j<=q.limit;j++) {
                weights[offset+j] *= inverse;
                count += j*weights[offset+j];
            }
            expected.add(count);
            offset += q.limit+1;
        }
        if (!Double.isFinite(logL.value)) throw new IOException("Nonfinite M2 composite likelihood. Check Z, N and LD");
        return new Expectation(logL.value,expected.value/totalTagged);
    }

    /** Two Newton updates with the same E-step weights. */
    private Parameters maximize(Parameters previous,double pi) throws IOException {
        double sigma2 = previous.sigma2, a = previous.a;
        for (int step=0;step<2;step++) {
            Sum g1 = new Sum(), g2 = new Sum(), h11 = new Sum(), h12 = new Sum(), h22 = new Sum();
            int offset = 0;
            for (int k=0;k<rows;k++) {
                double s1=0, s2=0, d11=0, d12=0, d22=0;
                double base = variance[k]+a;
                int limit = prior[k].limit;
                for (int j=0;j<=limit;j++) {
                    double x = j*loading[k], iv = 1/(base+x*sigma2);
                    double u = b2[k]*iv, half = .5*weights[offset++]*iv;
                    double score = half*(u-1), curvature = half*iv*(1-2*u);
                    s1 += score*x;
                    s2 += score;
                    d11 += curvature*x*x;
                    d12 += curvature*x;
                    d22 += curvature;
                }
                g1.add(s1);
                g2.add(s2);
                h11.add(d11);
                h12.add(d12);
                h22.add(d22);
            }
            double det = h11.value*h22.value-h12.value*h12.value;
            double nextSigma2 = sigma2-(h22.value*g1.value-h12.value*g2.value)/det;
            double nextA = a-(h11.value*g2.value-h12.value*g1.value)/det;
            if (!Double.isFinite(nextSigma2) || !Double.isFinite(nextA) || !Double.isFinite(det))
                throw new IOException("Singular M2 Newton step. Check the starting parameters, LD and sample sizes");
            if (Math.abs(nextSigma2-sigma2)<1e-20 && Math.abs(nextA-a)<1e-20) break;
            sigma2 = nextSigma2;
            a = nextA;
            if (sigma2>1) { sigma2 = 1e-5; varianceResets++; }
            if (sigma2<0) { sigma2 = 1e-12; varianceResets++; }
            if (a>1) { a = 1e-6; varianceResets++; }
            if (a < -minVariance) { a = -minVariance/2; varianceResets++; }
        }
        return new Parameters(pi,sigma2,a);
    }

    private Result estimate(Parameters start,int[][] tags,int maxIterations) throws IOException {
        Parameters p = start;
        int cap = INITIAL_CAP, iterations = 0;
        double last = 0;
        boolean converged = false, exhausted = false;
        double finalLlk = Double.NaN;
        while (iterations<maxIterations) {
            Expectation e = expectation(p,cap);
            Parameters next = maximize(p,e.pi);
            iterations++;
            if (e.llk<last) cap++;
            if (cap==MAX_CAP) {
                // EM_func recomputes likelihood at the next step but breaks
                // before copying that step's estimates into the returned fit.
                finalLlk = expectation(next,cap).llk;
                cap--;
                exhausted = true;
                warnings.add("M2 stopped on a likelihood decrease at c0=20. GENESIS reports the previous "
                        +"parameters and cap but evaluates likelihood one update later. Do not interpret this fit or its BIC.");
                break;
            }
            converged = Math.abs(next.pi-p.pi)<1e-6 && Math.abs(next.sigma2-p.sigma2)<1e-8
                    && Math.abs(next.a-p.a)<1e-9 && Math.abs((e.llk-last)/last)<1e-6;
            p = next;
            last = e.llk;
            if (converged) break;
        }
        if (!converged && !exhausted)
            warnings.add("M2 did not converge in "+iterations+" iterations. Increase the iteration limit and check LD matching before interpretation.");
        if (cap>INITIAL_CAP && !exhausted)
            warnings.add("A likelihood decrease raised the M2 truncation limit from "+INITIAL_CAP+" to "+cap+". Check convergence.");
        if (varianceResets>0)
            warnings.add("GENESIS reset variance parameters "+varianceResets+" times. Review boundary behavior and study power.");
        if (p.sigma2<=1e-12 || p.pi<=1e-8 || p.pi>=1-1e-8)
            warnings.add("M2 is near a parameter boundary. Treat estimates and standard errors as unstable.");
        if (p.a<0)
            warnings.add("The residual term a is negative. GENESIS allows this while all marginal variances stay positive. Check for deflation.");
        double atReported = expectation(p,cap).llk;
        if (!exhausted) finalLlk = atReported;
        if (tailRescales>0)
            warnings.add("M2 used log scaling for extreme normal tails. Check very large absolute Z scores.");
        return summarize(p,tags,finalLlk,iterations,cap,converged,start);
    }

    /**
     * Observed information and scores for the tagged-count mixture. GENESIS
     * renormalizes the truncated binomial in the likelihood but does not
     * differentiate that renormalizer in its score or information routines.
     */
    private double[][] information(Parameters p,double[] scores) {
        Sum[] info = sums(6);
        double ip = 1/p.pi, iq = 1/(1-p.pi);
        int offset = 0;
        for (int k=0;k<rows;k++) {
            double sp=0, ss=0, sa=0, pp=0, ps=0, pa=0, ss2=0, sa2=0, aa2=0;
            Prior group = prior[k];
            double base = variance[k]+p.a;
            for (int j=0;j<=group.limit;j++) {
                double w = weights[offset++], rest = group.size-j;
                double x = j*loading[k], iv = 1/(base+x*p.sigma2), u = b2[k]*iv;
                double r = j*ip-rest*iq;
                double g = .5*(u-1)*iv;
                double d = w*(g*g+.5*iv*iv*(1-2*u));
                sp += w*r;
                ss += w*g*x;
                sa += w*g;
                pp += w*(r*r-j*ip*ip-rest*iq*iq);
                ps += w*r*g*x;
                pa += w*r*g;
                ss2 += d*x*x;
                sa2 += d*x;
                aa2 += d;
            }
            scores[3*k] = sp;
            scores[3*k+1] = ss;
            scores[3*k+2] = sa;
            info[0].add(sp*sp-pp);
            info[1].add(sp*ss-ps);
            info[2].add(sp*sa-pa);
            info[3].add(ss*ss-ss2);
            info[4].add(ss*sa-sa2);
            info[5].add(sa*sa-aa2);
        }
        return new double[][]{{info[0].value,info[1].value,info[2].value},
                              {info[1].value,info[3].value,info[4].value},
                              {info[2].value,info[4].value,info[5].value}};
    }

    private static Sum[] sums(int n) {
        Sum[] a = new Sum[n];
        for (int i=0;i<n;i++) a[i] = new Sum();
        return a;
    }

    private static double[][] variability(double[] scores,int[][] tags) {
        Sum[] entries = sums(9);
        for (int k=0;k<tags.length;k++) {
            double sp=0, ss=0, sa=0;
            for (int t:tags[k]) {
                sp += scores[3*t];
                ss += scores[3*t+1];
                sa += scores[3*t+2];
            }
            sp += scores[3*k];
            ss += scores[3*k+1];
            sa += scores[3*k+2];
            for (int i=0;i<3;i++) {
                double s = scores[3*k+i];
                entries[3*i].add(s*sp);
                entries[3*i+1].add(s*ss);
                entries[3*i+2].add(s*sa);
            }
        }
        double[][] result = new double[3][3];
        for (int i=0;i<9;i++) result[i/3][i%3] = entries[i].value;
        return result;
    }

    private static double norm(double[][] a) {
        double largest = 0;
        for (int i=0;i<3;i++)
            largest = Math.max(largest,Math.abs(a[0][i])+Math.abs(a[1][i])+Math.abs(a[2][i]));
        return largest;
    }

    // Partial pivoting on the three-parameter information matrix.
    private double[][] inverse(double[][] input) throws IOException {
        double[][] a = new double[3][6];
        for (int i=0;i<3;i++) {
            System.arraycopy(input[i],0,a[i],0,3);
            a[i][3+i] = 1;
        }
        for (int i=0;i<3;i++) {
            int pivot=i;
            for (int k=i+1;k<3;k++) if (Math.abs(a[k][i])>Math.abs(a[pivot][i])) pivot=k;
            double[] row=a[pivot];
            a[pivot]=a[i];
            a[i]=row;
            double scale = row[i];
            if (scale==0 || !Double.isFinite(scale))
                throw new IOException("Singular M2 information. Check LD variation and model identifiability");
            for (int j=i;j<6;j++) row[j] /= scale;
            for (int k=0;k<3;k++) if (k!=i) {
                double factor = a[k][i];
                for (int j=i;j<6;j++) a[k][j] -= factor*row[j];
            }
        }
        double[][] result = new double[3][3];
        for (int i=0;i<3;i++) System.arraycopy(a[i],3,result[i],0,3);
        double condition = norm(result)*norm(input);
        if (!Double.isFinite(condition) || condition>1e20)
            throw new IOException("M2 information is numerically singular. Check model identifiability");
        if (condition>1e14)
            warnings.add("The M2 information matrix is ill-conditioned. Check parameter uncertainty before interpretation.");
        return result;
    }

    private static double[][] product(double[][] left,double[][] right) throws IOException {
        double[][] c = new double[3][3];
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) {
            for (int k=0;k<3;k++) c[i][j] += left[i][k]*right[k][j];
            if (!Double.isFinite(c[i][j]))
                throw new IOException("Nonfinite M2 sandwich product. Check LD neighborhoods and effective N");
        }
        return c;
    }

    private Result summarize(Parameters p,int[][] tags,double llk,int iterations,int cap,
                             boolean converged,Parameters start) throws IOException {
        double[] scores = new double[3*rows];
        double[][] info = information(p,scores), j = variability(scores,tags), inv = inverse(info);
        double[][] joint = product(inv,j), cov = product(joint,inv);
        double ds = joint[0][0]+joint[1][1]+joint[2][2];
        double aic = -2*llk+2*ds;
        // The default BIC.gamma is .5. Keep the original power and log order.
        double bic = -2*llk+ds*Math.log(meanN)+Math.log(Math.pow(5,ds));
        double causal = p.pi*panelSize, h2 = p.pi*p.sigma2*panelSize;
        double dp = p.sigma2*panelSize, dsigma = p.pi*panelSize;
        double hVar = dp*(cov[0][0]*dp+cov[0][1]*dsigma)+dsigma*(cov[1][0]*dp+cov[1][1]*dsigma);
        if (!Double.isFinite(ds) || !Double.isFinite(aic) || !Double.isFinite(hVar))
            throw new IOException("Nonfinite M2 derived statistics. Review the fitted parameters and LD neighborhoods");
        if (hVar<0 || cov[0][0]<0 || cov[1][1]<0 || cov[2][2]<0)
            warnings.add("Negative sandwich variance. Affected standard errors are NaN. Check the LD neighbors and model fit.");
        if (ds<=0 || !Double.isFinite(bic))
            warnings.add("Nonpositive effective dimension or nonfinite GENESIS BIC. Do not rank models by this fit.");
        if (h2>1)
            warnings.add("M2 heritability exceeds one. Verify the trait scale, sample sizes and LD reference.");
        return new Result(p.pi,p.sigma2,p.a,h2,Math.sqrt(hVar),causal,panelSize*Math.sqrt(cov[0][0]),
                llk,ds,aic,bic,iterations,cap,converged,info,j,cov,new double[]{start.pi,start.sigma2,start.a});
    }
}

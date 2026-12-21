/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.distribution.NormalDistribution;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Independent R051 likelihood and sampler for an executable built from model(). */
final class LooStan {
    private LooStan() {}
    private static final int MAX_DEPTH = 10;
    record Draw(int chain, int draw, double[] pi, double sigma2) {}

    /**
     * For component direction v, D=diag(se2), h=v'D^-1 v, q=(v'D^-1 beta)^2/h.
     * The determinant lemma and rank-one inverse update give the Gaussian log
     * likelihood relative to the null. Precompute all data-dependent terms once.
     */
    static String model() {
        return """
                // R051. Component order: null, female-biased, equal, male-biased.
                data {
                  int<lower=1> N;
                  matrix[N, 2] effect_pair;
                  matrix<lower=0>[N, 2] se2;
                  real<lower=0> alpha;
                  int<lower=1, upper=3> prior;
                }
                transformed data {
                  matrix[4, N] h = rep_matrix(0, 4, N);
                  matrix[4, N] q = rep_matrix(0, 4, N);
                  real null_lp = 0;
                  for (i in 1:N) {
                    real f = inv(se2[i,1]);
                    real m = inv(se2[i,2]);
                    null_lp += -log(2*pi()) - 0.5 * (log(se2[i,1]) + log(se2[i,2])
                               + f*square(effect_pair[i,1]) + m*square(effect_pair[i,2]));
                    for (k in 2:4) {
                      real a = k == 2 ? alpha : 1.0;
                      real b = k == 4 ? alpha : 1.0;
                      h[k,i] = square(a)*f + square(b)*m;
                      q[k,i] = square(a*f*effect_pair[i,1] + b*m*effect_pair[i,2]) / h[k,i];
                    }
                  }
                }
                parameters {
                  simplex[4] weights;
                  real z;
                }
                transformed parameters {
                  real<lower=0> sigma2 = prior == 1 ? inv_logit(z) : exp(z);
                }
                model {
                  matrix[4, N] t = sigma2 * h;
                  matrix[4, N] shift = 0.5 * (q .* (t ./ (1 + t)) - log1p(t));
                  array[N] vector[4] terms;
                  for (i in 1:N) terms[i] = shift[,i];
                  weights ~ dirichlet(rep_vector(0.25,4));
                  // The density is on the variance, including the Jacobian from z.
                  if (prior == 1) {
                    target += log_inv_logit(z) + log1m_inv_logit(z);
                  } else {
                    real a = prior == 2 ? 1.0 : 0.001;
                    sigma2 ~ inv_gamma(a,a);
                    target += z;
                  }
                  target += null_lp + log_mix(weights, terms);
                }
                """;
    }

    /** One process per chain, no warmup draws. Limits and diagnostics apply to each fit. */
    static List<Draw> sample(Path executable, Path dir, double[][] beta, double[][] se2, double alpha,
                             int prior, int chains, int warmup, int samples, int seed,
                             int timeout, double delta, List<String> warnings) throws Exception {
        if (!(delta>0 && delta<1))
            throw new IOException("Choose --adapt-delta strictly between zero and one");
        if (chains < 1 || warmup < 1 || samples < 1 || seed < 0 || timeout < 1
                || (long) chains*samples > Integer.MAX_VALUE)
            throw new IOException("Check CmdStan chain, iteration, seed and timeout settings");
        if (prior < 1 || prior > 3 || !(alpha > 0 && Double.isFinite(alpha)))
            throw new IOException("Choose prior 1, 2 or 3 and a finite positive alpha");
        if (beta == null || se2 == null || beta.length == 0 || se2.length != beta.length)
            throw new IOException("Provide matched effect and sampling variance rows");
        Path program = executable.toAbsolutePath().normalize();
        if (!Files.isRegularFile(program) || !Files.isExecutable(program))
            throw new VariantScoreAnalysis.Unavailable(
                    "Compile the emitted R051 model with CmdStan and supply the executable at " + program);
        Pin pin = Pin.read(program);
        Path run = Files.createTempDirectory(dir,"stan-").toAbsolutePath();
        var draws = new ArrayList<Draw>();
        try {
            double start = writeData(run.resolve("data.json"), beta, se2, alpha, prior);
            for (int c = 1; c <= chains; c++) {
                initialize(run.resolve("init.json"), start, prior, c, seed);
                String csv = "sample-" + c + ".csv";
                Path log = run.resolve("chain-" + c + ".log");
                var command = List.of(program.toString(), "sample", "num_samples=" + samples,
                        "num_warmup=" + warmup, "save_warmup=0", "adapt", "delta=" + delta,
                        "algorithm=hmc", "engine=nuts", "max_depth=" + MAX_DEPTH,
                        "id=" + c, "data", "file=data.json", "init=init.json",
                        "random", "seed=" + seed, "output", "file=" + csv, "sig_figs=17", "refresh=0");
                int status = process(command, log, run, timeout);
                if (status != 0) throw new IOException("CmdStan prior " + prior + " chain " + c
                        + " exited " + status + ". " + diagnostic(log));
                checkMessages(log,prior,c,warnings);
                readChain(run.resolve(csv), c, samples, prior, draws, warnings);
                pin.check();
            }
            if (chains < 2) warnings.add("Use multiple independent chains to evaluate convergence.");
            var rhat = splitRhat(draws);
            for (int i = 0; i < rhat.length; i++) {
                if (!Double.isFinite(rhat[i]) || rhat[i] > 1.01)
                    warnings.add("Prior " + prior + " " + (i == 4 ? "sigma2" : "pi[" + (i+1) + "]")
                            + " split R-hat = " + rhat[i] + ". Review convergence before interpreting LOO.");
            }
            return draws;
        } finally {
            FollowupSupport.removeTree(run);
        }
    }

    // Keep identifiable input columns out of the subprocess files. Use the typical
    // variance scale and dispersed chain-specific starting values on the log scale.
    static double writeData(Path file, double[][] beta, double[][] se2, double alpha, int prior)
            throws IOException {
        double[] variances = new double[beta.length];
        try (var writer = Files.newBufferedWriter(file)) {
            writer.write("{\"N\":" + beta.length + ",\"alpha\":" + alpha + ",\"prior\":" + prior);
            for (int block = 0; block < 2; block++) {
                writer.write(block == 0 ? ",\"effect_pair\":[" : ",\"se2\":[");
                double[][] matrix = block == 0 ? beta : se2;
                for (int i = 0; i < matrix.length; i++) {
                    double[] row = matrix[i];
                    if (row == null || row.length != 2)
                        throw new IOException("Expected female and male estimates at row " + (i+1));
                    for (double x : row) {
                        if (!Double.isFinite(x) || (block == 1 && (!(x > 0) || !Double.isFinite(1/x))))
                            throw new IOException("Expected finite effects and positive sampling variances at row " + (i+1));
                    }
                    if (block == 1) variances[i] = 0.5*row[0] + 0.5*row[1];
                    if (i > 0) writer.write(',');
                    writer.write(Arrays.toString(row));
                }
                writer.write(']');
            }
            writer.write("}\n");
        }
        Arrays.sort(variances);
        double start = 4*variances[variances.length/2];
        if (prior == 2) start = Math.max(start, 1/Math.sqrt(beta.length));
        if (prior == 3) start = Math.max(start, 0.001/Math.sqrt(beta.length));
        return Math.min(0.25, Math.max(start, 1e-10));
    }

    private static void initialize(Path file, double start, int prior, int chain, int seed) throws IOException {
        var random = new SplittableRandom(((long)seed << 32) | chain);
        double z = Math.log(start) + random.nextDouble(-1.5,1.5);
        if (prior == 1) z -= Math.log1p(-start);
        double nonnull = random.nextDouble(0.03,0.35);
        double[] w = {1-nonnull, 0, 0, 0};
        double sum = 0;
        for (int k = 1; k < 4; k++) {
            w[k] = random.nextDouble(0.2,1.0);
            sum += w[k];
        }
        for (int k = 1; k < 4; k++) w[k] *= nonnull/sum;
        Files.writeString(file,"{\"z\":" + z + ",\"weights\":" + Arrays.toString(w) + "}\n");
    }

    // Rejected proposals may occur even when CmdStan exits successfully. Surface
    // counts before removing the log, without printing data or private paths.
    static void checkMessages(Path log, int prior, int chain, List<String> warnings) throws IOException {
        int rejected = 0, alerts = 0;
        try (var reader = Files.newBufferedReader(log)) {
            for (String line; (line=reader.readLine())!=null;) {
                String s = line.stripLeading();
                if (s.startsWith("Exception:")) rejected++;
                if (s.startsWith("Warning:") || s.startsWith("WARNING:")) alerts++;
            }
        }
        if (rejected>0 || alerts>0)
            warnings.add("CmdStan prior "+prior+" chain "+chain+" reported "+rejected
                    +" exception message(s) and "+alerts+" warning(s) including warmup. Isolated rejected proposals "
                    +"can occur. Check parameter scales, initialization and convergence if messages recur.");
    }

    private static final List<String> REQUIRED = List.of("lp__", "accept_stat__", "stepsize__",
            "treedepth__", "n_leapfrog__", "divergent__", "energy__",
            "weights.1", "weights.2", "weights.3", "weights.4", "z", "sigma2");

    static void readChain(Path file, int chain, int samples, int prior, List<Draw> draws, List<String> warnings)
            throws IOException {
        String label = "CmdStan prior " + prior + " chain " + chain;
        if (!Files.isRegularFile(file)) throw new IOException(label + " produced no sample CSV");
        int divergent = 0, deep = 0;
        double mean = 0, m2 = 0, last = 0, transitions = 0;
        var parsed = new ArrayList<Draw>();
        try (var reader = Files.newBufferedReader(file)) {
            List<String> header = null;
            int[] index = new int[REQUIRED.size()];
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] row = line.split(",",-1);
                if (header == null) {
                    header = List.of(row);
                    if (!header.containsAll(REQUIRED) || header.contains("")
                            || new HashSet<>(header).size() != header.size())
                        throw new IOException(label + " has an incompatible header. Rebuild the emitted R051 model");
                    for (int k = 0; k < index.length; k++) index[k] = header.indexOf(REQUIRED.get(k));
                    continue;
                }
                if (parsed.size() >= samples || row.length != header.size())
                    throw new IOException(label + " contains unexpected columns or extra draws");
                double[] v = new double[index.length];
                for (int k = 0; k < v.length; k++) v[k] = number(row[index[k]],REQUIRED.get(k));
                if (v[1] < 0 || v[1] > 1 || v[2] <= 0 || v[3] < 0 || v[3] != Math.rint(v[3])
                        || v[3] > MAX_DEPTH || v[4] < 1 || v[4] != Math.rint(v[4]) || (v[5] != 0 && v[5] != 1))
                    throw new IOException(label + " contains invalid NUTS diagnostics");
                if (v[5] == 1) divergent++;
                if (v[3] == MAX_DEPTH) deep++;
                double energy = v[6];
                if (!parsed.isEmpty()) transitions += (energy-last)*(energy-last);
                double delta = energy-mean;
                mean += delta/(parsed.size()+1);
                m2 += delta*(energy-mean);
                last = energy;
                double[] pi = Arrays.copyOfRange(v,7,11);
                double total = 0;
                for (double x : pi) {
                    if (!(x > 0 && x < 1)) throw new IOException(label + " has a weight outside the open simplex");
                    total += x;
                }
                if (Math.abs(total-1) > 1e-10) throw new IOException(label + " weights do not sum to one");
                double z = v[11], s = v[12];
                double logS = prior != 1 ? z : Math.min(0,z)-Math.log1p(Math.exp(-Math.abs(z)));
                if (!(s > 0) || (prior == 1 && s > 1) || Math.abs(Math.log(s)-logS) > 1e-9)
                    throw new IOException(label + " has an inconsistent variance. Verify the selected prior and model");
                parsed.add(new Draw(chain,parsed.size()+1,pi,s));
            }
        }
        if (parsed.size() != samples)
            throw new IOException(label + " returned " + parsed.size() + " of " + samples + " expected draws");
        if (divergent > 0)
            warnings.add(label + " had " + divergent + " divergences. Check posterior geometry and try a higher --adapt-delta before using the fit.");
        if (deep > 0)
            warnings.add(label + " reached maximum tree depth " + deep + " times. Check sampling efficiency.");
        if (samples > 1 && (!(m2 > 0) || !Double.isFinite(transitions/m2) || transitions/m2 < 0.3))
            warnings.add(label + " has low or undefined E-BFMI. Check energy mixing and increase warmup.");
        draws.addAll(parsed);
    }

    /**
     * Maximum of rank-normalized split and folded split R-hat, as in posterior::rhat.
     * Order is the four mixing proportions followed by the variance. Folding uses
     * the pooled median before omitting the central draw of each odd-length chain.
     */
    static double[] splitRhat(List<Draw> draws) throws IOException {
        if (draws.isEmpty()) throw new IOException("No draws for R-hat");
        var groups = new TreeMap<Integer,List<Draw>>();
        for (var draw : draws) {
            var chain = groups.computeIfAbsent(draw.chain(), k -> new ArrayList<>());
            if (draw.draw() != chain.size()+1)
                throw new IOException("Supply consecutive draw numbers starting at one within each chain");
            chain.add(draw);
        }
        int n = groups.firstEntry().getValue().size(), half = n/2;
        for (var chain : groups.values()) if (chain.size() != n)
            throw new IOException("Use equal-length chains for R-hat");
        double[] values = new double[5];
        if (half < 2) {
            Arrays.fill(values,Double.NaN);
            return values;
        }
        double[] all = new double[draws.size()];
        double[] split = new double[2*half*groups.size()];
        for (int k = 0; k < values.length; k++) {
            int count = 0;
            for (var chain : groups.values()) for (Draw d : chain)
                all[count++] = k == 4 ? d.sigma2() : d.pi()[k];
            double[] sorted = all.clone();
            Arrays.sort(sorted);
            double median = sorted[(count-1)/2]*0.5 + sorted[count/2]*0.5;
            count = 0;
            for (int i = 0; i < all.length; i++)
                if (n%2 == 0 || i%n != half) split[count++] = all[i];
            double bulk = rankRhat(split,half);
            for (int i = 0; i < split.length; i++) split[i] = Math.abs(split[i]-median);
            values[k] = Math.max(bulk,rankRhat(split,half));
        }
        return values;
    }

    private static double rankRhat(double[] split, int n) {
        double[] z = new org.apache.commons.math3.stat.ranking.NaturalRanking().rank(split);
        var normal = new NormalDistribution();
        for (int i = 0; i < z.length; i++)
            z[i] = normal.inverseCumulativeProbability((z[i]-0.375)/(z.length+0.25));
        int m = z.length/n;
        double within = 0, between = 0, center = 0;
        for (int c = 0; c < m; c++) {
            double mean = 0;
            for (int j = 0; j < n; j++) {
                double x = z[c*n+j], delta = x-mean;
                mean += delta/(j+1);
                within += delta*(x-mean);
            }
            double delta = mean-center;
            center += delta/(c+1);
            between += delta*(mean-center);
        }
        within /= m*(n-1.0);
        if (!(within > 0)) return Double.NaN;
        return Math.sqrt((n-1.0)/n + (between/(m-1))/within);
    }
}

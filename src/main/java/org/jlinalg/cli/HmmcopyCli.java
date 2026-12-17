/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.special.Gamma;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Integer copy number from a single human cell's pre-corrected 500 kb bins. */
final class HmmcopyCli {
    private HmmcopyCli() {}

    private static final String HELP = """
            hmmcopy fit --input CORRECTED.tsv --out NEW
              Supply one cell with cell_id, chr, start, end, cor_gc and ideal.
              Use consecutive 500 kb bins, one-based inclusive coordinates, chromosomes
              1-22, X or Y, and TRUE/FALSE ideal flags. Include at least 201 ideal bins.
              Fits the single-cell 12-state HMM at each of six ploidy multipliers.
              SKIP3. Restore the input file. FAIL2. Check bins, calibration and numerical
              warnings. See docs/literature/hmmcopy.md. Research use only.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("fit")) throw new IllegalArgumentException("Choose fit");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","out"));
            return VariantScoreAnalysis.execute("hmmcopy","fit",opts,out,err,(dir,m,w) -> {
                var file = input(opts,"input");
                var bins = read(file.path());
                file.check();
                m.put("input_sha256",file.sha256());
                m.put("bins",bins.size());
                m.put("cell",bins.get(0).cell);
                m.put("ideal_bins",bins.stream().filter(Bin::ideal).count());
                m.put("model","HMMcopy 1.32.0 with single_cell_pipeline f0e6a6f defaults");
                fit(bins,dir,m,w);
                file.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See hmmcopy --help.");
            return 2;
        }
    }

    private static final int K = 12, WIDTH = 500000;
    private static final double NU = 2.1, ETA = 50000, STAY = 0.999999;
    private static final double[] INITIAL = {100,100,700,100,25,25,25,25,25,25,25,25};
    private static final double PRIOR_SUM = Arrays.stream(INITIAL).sum();
    private static final double T_CONSTANT = Gamma.gamma((NU+1)/2)/Gamma.gamma(NU/2)/Math.sqrt(Math.PI*NU);

    private record Bin(String cell, String chr, int start, int end, double value, boolean ideal) {
        boolean autosome() { return !chr.equals("X") && !chr.equals("Y"); }
    }

    private static List<Bin> read(Path path) throws IOException {
        var bins = new ArrayList<Bin>();
        int good = 0, autosomal = 0;
        try (var rows = open(path,"cell_id","chr","start","end","cor_gc","ideal")) {
            for (var r : rows) {
                String id = field(r,"cell_id"), chr = field(r,"chr");
                if (!bins.isEmpty() && !bins.get(0).cell.equals(id))
                    throw new IOException("Supply only one cell per fit");
                if (!chr.matches("[1-9]|1[0-9]|2[0-2]|X|Y"))
                    throw new IOException("Use chromosomes 1-22, X or Y without a prefix");
                int start = positive(field(r,"start"),"start"), end = positive(field(r,"end"),"end");
                if ((start-1)%WIDTH != 0 || end < start || end-start >= WIDTH)
                    throw new IOException("Use one-based, inclusive 500 kb genomic bins");
                boolean ideal = switch (field(r,"ideal")) {
                    case "TRUE" -> true;
                    case "FALSE" -> false;
                    default -> throw new IOException("Set ideal to TRUE or FALSE");
                };
                String text = field(r,"cor_gc");
                double value = !ideal && text.equals("NA") ? Double.NaN : number(text,"cor_gc");
                if (value < 0) throw new IOException("Use nonnegative corrected coverage");
                var bin = new Bin(id,chr,start,end,value,ideal);
                if (ideal) {
                    good++;
                    if (bin.autosome()) autosomal++;
                }
                bins.add(bin);
            }
        }
        // fread infers a numeric chromosome column when only autosomes are present.
        Comparator<Bin> chromosomes = bins.stream().allMatch(Bin::autosome)
                ? Comparator.comparingInt(b -> Integer.parseInt(b.chr))
                : Comparator.comparing(Bin::chr);
        bins.sort(chromosomes.thenComparingInt(Bin::start));
        for (int i=1; i<bins.size(); i++) {
            Bin a = bins.get(i-1), b = bins.get(i);
            if (a.chr.equals(b.chr) && a.end+1 != b.start)
                throw new IOException("Duplicate, overlapping or missing bins on chromosome " + a.chr);
        }
        for (int i=0; i<bins.size(); i++) {
            String chr = bins.get(i).chr;
            if ((i == 0 || !chr.equals(bins.get(i-1).chr))
                    && (i+1 == bins.size() || !chr.equals(bins.get(i+1).chr)))
                throw new IOException("Supply at least two consecutive bins for chromosome " + chr);
        }
        if (good <= 200 || autosomal < 2)
            throw new IOException("Calibration requires >200 ideal bins and usable autosomal observations");
        return bins;
    }

    private static double square(double x) { return x*x; }
    private static double normalize(double[] row) throws IOException {
        double total = 0;
        for (double v : row) total += v;
        if (!(total > 0 && Double.isFinite(total)))
            throw new IOException("Unstable HMM probabilities. Check the corrected coverage scale");
        for (int j=0; j<row.length; j++) row[j] /= total;
        return total;
    }

    private static double prior(int from, int to) {
        return from == to ? STAY : (1-STAY)/(K-1);
    }

    private record Fit(int[] state, double likelihood, boolean converged) {}

    private static final class Model {
        private final List<Bin> bins;
        private final int n;
        private final double[] y;
        private final double[][] emission, posterior;
        private final double[][] a = new double[K][K];
        private final double[] mu = new double[K], precision = new double[K], pi = INITIAL.clone();

        Model(List<Bin> bins, double multiplier, boolean mask) {
            this.bins = bins;
            n = bins.size();
            y = new double[n];
            emission = new double[n][K];
            posterior = new double[n][K];
            for (int i=0; i<n; i++) {
                Bin b = bins.get(i);
                y[i] = mask && !b.ideal ? Double.NaN : b.value * multiplier;
            }
            for (int j=0; j<K; j++) {
                mu[j] = j;
                precision[j] = 20;
                for (int k=0; k<K; k++) a[j][k] = prior(j,k);
            }
            updateEmissions();
        }

        private void updateEmissions() {
            for (int k=0; k<K; k++) {
                double c = T_CONSTANT * Math.sqrt(precision[k]);
                for (int i=0; i<n; i++)
                    emission[i][k] = Double.isNaN(y[i]) ? 1 : c *
                            Math.pow(1 + precision[k]*square(y[i]-mu[k])/NU,-(NU+1)/2);
            }
        }

        private boolean first(int i) {
            return i == 0 || !bins.get(i-1).chr.equals(bins.get(i).chr);
        }

        private boolean last(int i) {
            return i+1 == n || first(i+1);
        }

        private double expectation(double[][] counts) throws IOException {
            double logLikelihood = 0;
            for (int i=0; i<n; i++) {
                boolean start = first(i);
                for (int k=0; k<K; k++) {
                    double s = start ? pi[k] : 0;
                    if (!start)
                        for (int j=0; j<K; j++) s += posterior[i-1][j] * a[j][k];
                    posterior[i][k] = s * emission[i][k];
                }
                logLikelihood += Math.log(normalize(posterior[i]));
            }
            // Fold the backward pass into the stored forward rows. Accumulate xi
            // directly rather than keeping a bins-by-states-by-states tensor.
            double[] beta = new double[K], b = new double[K], xi = new double[K*K];
            for (int i=n-1; i>=0; i--) {
                if (last(i)) {
                    Arrays.fill(beta,1);
                    continue;
                }
                for (int k=0; k<K; k++) b[k] = beta[k]*emission[i+1][k];
                for (int j=0; j<K; j++) {
                    double sum = 0;
                    for (int k=0; k<K; k++) {
                        sum += a[j][k]*b[k];
                        xi[k*K+j] = a[j][k]*(posterior[i][j]*b[k]);
                    }
                    beta[j] = sum;
                }
                normalize(beta);
                normalize(xi);
                for (int j=0; j<K; j++) {
                    posterior[i][j] *= beta[j];
                    for (int k=0; k<K; k++) counts[j][k] += xi[k*K+j];
                }
                normalize(posterior[i]);
            }
            return logLikelihood;
        }

        private double maximize(double[][] counts) throws IOException {
            int autosomes = 0;
            for (Bin b : bins) if (b.autosome()) autosomes++;
            double[] weights = new double[n];
            double penalty = 0;
            for (int k=0; k<K; k++) {
                double mass = 0, weighted = 0, total = 0;
                for (int i=0; i<n; i++) {
                    if (!bins.get(i).autosome()) continue;
                    // Missing entries still contribute their posterior to mass.
                    mass += posterior[i][k];
                    if (Double.isNaN(y[i])) continue;
                    double u = (1+NU)/(NU+precision[k]*square(y[i]-mu[k]));
                    weights[i] = posterior[i][k]*u;
                    total += weights[i];
                    weighted += weights[i]*y[i];
                }
                mu[k] = (weighted + ETA*k)/(total+ETA);
                double residual = 0;
                for (int i=0; i<n; i++)
                    if (bins.get(i).autosome() && !Double.isNaN(y[i]))
                        residual += weights[i]*square(y[i]-mu[k]);
                precision[k] = (mass+4)/(residual+ETA*square(mu[k]-k)+1);
                // The upstream denominator includes +K, so pi need not sum to one.
                pi[k] = (mass+INITIAL[k]-1)/(autosomes+PRIOR_SUM+K);
                for (int j=0; j<K; j++) a[k][j] = counts[k][j]+1000*prior(k,j);
                normalize(a[k]);
                // log Dirichlet density at the prior row, with fitted concentrations.
                for (int j=0; j<K; j++)
                    penalty += (a[k][j]-1)*Math.log(prior(k,j))-Gamma.logGamma(a[k][j]);
                penalty -= 0.5*(Math.log(2*Math.PI)+square(mu[k]-k));
            }
            updateEmissions();
            return penalty;
        }

        private int[] decode() {
            int[] states = new int[n];
            byte[][] back = new byte[n][K];
            for (int j=0; j<K; j++)
                for (int k=0; k<K; k++) a[j][k] = Math.log(a[j][k]);
            for (int i=0; i<n; i++) {
                boolean start = first(i);
                for (int k=0; k<K; k++) {
                    double best = start ? Math.log(pi[k]) : Double.NEGATIVE_INFINITY;
                    if (!start) {
                        for (int j=0; j<K; j++) {
                            double candidate = posterior[i-1][j] + a[j][k];
                            if (candidate > best) {
                                back[i][k] = (byte)j;
                                best = candidate;
                            }
                        }
                    }
                    posterior[i][k] = best + Math.log(emission[i][k]);
                }
            }
            for (int i=n-1; i>=0; i--) {
                if (last(i)) {
                    for (int k=1; k<K; k++)
                        if (posterior[i][k] > posterior[i][states[i]]) states[i] = k;
                } else states[i] = back[i+1][states[i+1]];
            }
            return states;
        }

        Fit infer() throws IOException {
            double previous = Double.NEGATIVE_INFINITY;
            for (int iteration=2; iteration<=200; iteration++) {
                double[][] counts = new double[K][K];
                double score = expectation(counts) + maximize(counts);
                if (!Double.isFinite(score)) throw new IOException("Nonfinite HMM objective. Check corrected coverage");
                // The original reports the previous score but decodes with current parameters.
                if (score < previous || Math.abs(score-previous) < .1)
                    return new Fit(decode(),previous,true);
                previous = score;
            }
            return new Fit(decode(),previous,false);
        }
    }

    private static double median(double[] values, int n) {
        if (n == 0) return Double.NaN;
        Arrays.sort(values,0,n);
        return .5*(values[(n-1)/2] + values[n/2]);
    }

    private static double calibrate(List<Bin> bins, int[] states, int multiplier) throws IOException {
        double sum = 0;
        int groups = 0;
        double[] values = new double[bins.size()];
        for (int k=0; k<K; k++) {
            int size = 0;
            for (int i=0; i<bins.size(); i++) {
                Bin b = bins.get(i);
                if (b.ideal && states[i] == k) values[size++] = b.value * multiplier;
            }
            if (size <= 200) continue;
            double ratio = k / median(values,size);
            if (!Double.isNaN(ratio)) {
                groups++;
                sum += ratio;
            }
        }
        double result = multiplier*sum/groups;
        if (!Double.isFinite(result))
            throw new IOException("Undefined calibration at multiplier " + multiplier
                    + ". Each initial fit needs a state with >200 ideal bins and a usable median");
        return result;
    }

    private record Segment(String chr, int start, int end, int state, double median) {}
    private record Candidate(int multiplier, double scale, Fit fit, List<Segment> segments, double penalty) {}

    private static Candidate evaluate(List<Bin> bins, int multiplier, List<String> warnings) throws IOException {
        Fit initial = new Model(bins,multiplier,true).infer();
        double scale = calibrate(bins,initial.state,multiplier);
        // run_hmmcopy reapplies cor_gc to all bins, without repeating the initial ideal mask.
        Fit result = new Model(bins,scale,false).infer();
        if (!initial.converged || !result.converged)
            warnings.add("Multiplier " + multiplier + " reached the 200-iteration limit. Review segmentation.");
        if (scale == 0)
            warnings.add("Multiplier " + multiplier + " calibrated to zero. Check the coverage distribution.");
        var segments = new ArrayList<Segment>();
        double penalty = 0;
        int ones = 0, ideal = 0;
        double[] scratch = new double[bins.size()];
        for (int start=0; start<bins.size();) {
            Bin b = bins.get(start);
            int k = result.state[start];
            int count = 0, used = 0, end = start;
            while (end < bins.size() && result.state[end] == k && bins.get(end).chr.equals(b.chr)) {
                Bin item = bins.get(end++);
                if (!Double.isNaN(item.value)) scratch[count++] = item.value*scale;
                if (item.ideal) used++;
            }
            double med = median(scratch,count);
            segments.add(new Segment(b.chr,b.start,bins.get(end-1).end,k,med));
            if (used > 0) {
                double error = Math.min(.499,Math.abs(med-k));
                penalty += used*(-Math.log(.5-error)/Math.log(2)-1)/(k+1);
                ideal += used;
                if (k == 1) ones += used;
            }
            start = end;
        }
        if ((double)ones/ideal > .7) penalty = Double.POSITIVE_INFINITY;
        return new Candidate(multiplier,scale,result,segments,penalty);
    }

    private static void fit(List<Bin> bins, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var candidates = new ArrayList<Candidate>();
        for (int i=1; i<=6; i++) candidates.add(evaluate(bins,i,warnings));
        Candidate pick = Collections.min(candidates,Comparator.comparingDouble(Candidate::penalty));
        if (!Double.isFinite(pick.penalty)) throw new IOException("No finite candidate penalty. Review the profile");
        if (candidates.stream().filter(c -> c.penalty == pick.penalty).count() > 1)
            warnings.add("Tied minimum penalty. Used the first multiplier. Review alternative ploidies.");
        manifest.put("multiplier",pick.multiplier);
        manifest.put("true_multiplier",pick.scale);
        manifest.put("segments",pick.segments.size());
        try (var summary = output(dir,"candidates.tsv","multiplier","true_multiplier","log_likelihood",
                "scaled_halfiness","segments","selected");
             var reads = output(dir,"bins.tsv","cell_id","chr","start","end","ideal","copy","state");
             var segments = output(dir,"segments.tsv","cell_id","chr","start","end","state","median")) {
            for (Candidate c : candidates)
                summary.printRecord(c.multiplier,c.scale,c.fit.likelihood,c.penalty,c.segments.size(),c == pick);
            for (int i=0; i<bins.size(); i++) {
                Bin b = bins.get(i);
                reads.printRecord(b.cell,b.chr,b.start,b.end,b.ideal,format(b.value*pick.scale),pick.fit.state[i]);
            }
            for (Segment s : pick.segments)
                segments.printRecord(bins.get(0).cell,s.chr,s.start,s.end,s.state,format(s.median));
        }
    }

    private static Object format(double value) {
        return Double.isNaN(value) ? "NA" : value;
    }
}

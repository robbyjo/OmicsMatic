/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;

/** Numerical exports of PSMC fitted intervals and one-population scrm histories. */
final class PsmcTrajectory {
    private PsmcTrajectory() {}
    static final String HELP = """
            psmc trajectory --input FIT.psmc --out NEW [--iteration 20|best-ri] [--min-iteration 5]
                [--bin-size 100] [--include-last-group true|false] [--false-negative 0]
            psmc history --input FIT.psmc|PARAMETERS.par --out NEW [--iteration 20] [--bin-size 100]
            psmc scrm-history --input ONE_COMMAND.txt --out NEW [--sample-age-years 0]
            All three accept --mu MUTATIONS_PER_BASE_PER_GENERATION and --generation-years YEARS.
            Defaults are 2.5e-8 and 25. For the P025 study use 1.45e-8 and 29.
            trajectory.tsv retains every fitted RS interval; plot.tsv applies psmc_plot.pl visibility.
            history uses PA parameters for grouped history.txt and history.tsv; scrm-history reads
            the single-population size changes in a scrm command and exports history.tsv.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String op = args[0];
            Set<String> allowed = switch (op) {
                case "trajectory" -> Set.of("input","out","mu","generation-years","bin-size","iteration","min-iteration",
                        "include-last-group","false-negative");
                case "history" -> Set.of("input","out","mu","generation-years","bin-size","iteration");
                case "scrm-history" -> Set.of("input","out","mu","generation-years","sample-age-years");
                default -> throw new IOException("Unknown PSMC operation " + op);
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("PSMC", op, options, out, err, (work, manifest, warnings) -> {
                Path file = Path.of(FollowupSupport.required(options, "input"));
                double mu = PsmcFit.number(options.getOrDefault("mu", "2.5e-8"), "mutation rate", true);
                double years = PsmcFit.number(options.getOrDefault("generation-years", "25"), "generation length", true);
                manifest.put("mutation_rate_per_base_per_generation", mu);
                manifest.put("generation_years", years);
                if (op.equals("scrm-history")) {
                    double age = PsmcFit.number(options.getOrDefault("sample-age-years", "0"), "sample age", false);
                    PsmcScrmHistory.write(file, work, mu, years, age, manifest);
                    return;
                }
                boolean trajectory = op.equals("trajectory");
                boolean best = trajectory && ("best-ri".equals(options.get("iteration")) || "0".equals(options.get("iteration")));
                if (!best && options.containsKey("min-iteration")) throw new IOException("Use --min-iteration with --iteration best-ri");
                int iteration = best ? -1 : FollowupSupport.integer(options,"iteration",20,trajectory ? 1 : 0,Integer.MAX_VALUE);
                int min = FollowupSupport.integer(options,"min-iteration",5,0,Integer.MAX_VALUE);
                int bin = FollowupSupport.integer(options,"bin-size",100,1,Integer.MAX_VALUE);
                PsmcFit.Round fit = PsmcFit.read(file, iteration, min, trajectory);
                var p = fit.parameters;
                long effectiveBin = (long) fit.skip * bin;
                double theta = trajectory ? fit.theta : Double.parseDouble(p.theta());
                double rho = trajectory ? fit.rho : Double.parseDouble(p.rho());
                double fnr = PsmcFit.number(options.getOrDefault("false-negative","0"),"false-negative rate",false);
                if (fnr >= 1) throw new IOException("False-negative rate must be less than one");
                double reference = referenceSize(theta / effectiveBin, mu) / (1 - fnr);
                if (!Double.isFinite(reference)) throw new IOException("Non-finite corrected population size");
                manifest.put("bin_size_bp", bin);
                manifest.put("psmc_skip", fit.skip);
                manifest.put("effective_bin_bp", effectiveBin);
                manifest.put("iteration", fit.index < 0 ? "standalone parameter line" : fit.index);
                manifest.put("pattern", p.pattern());
                manifest.put("theta_per_bin", theta);
                manifest.put("rho_per_bin", rho);
                manifest.put("reference_diploid_population_size", reference);
                try (var summary = writer(work,"summary.tsv")) {
                    row(summary,"iteration","pattern","atomic_intervals","parameter_groups","skip","bin_size",
                            "effective_bin","theta_per_bin","rho_per_bin","theta_per_base","rho_per_base","theta_over_rho","n0");
                    row(summary,fit.index < 0 ? "NA" : fit.index,p.pattern(),p.states(),p.widths().length,fit.skip,bin,effectiveBin,
                            theta,rho,theta/effectiveBin,rho/effectiveBin,theta/rho,reference);
                }
                if (trajectory) {
                    manifest.put("selection", best ? "minimum finite RI" : "explicit round");
                    manifest.put("round_ri", fit.ri);
                    manifest.put("false_negative_rate", fnr);
                    boolean last = FollowupSupport.bool(options,"include-last-group",false);
                    writeTrajectory(work, fit, reference, years, last);
                    manifest.put("include_last_group_in_plot", last);
                } else {
                    if (fit.index < 0) warnings.add("Standalone PA input has no MM skip or RD iteration. Its effective bin size is --bin-size.");
                    writeHistory(work, p, reference, years);
                }
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See psmc " + args[0] + " --help.");
            return 2;
        }
    }

    static double referenceSize(double thetaPerBase, double mu) throws IOException {
        double n = thetaPerBase / (4 * mu);
        if (!Double.isFinite(n) || n <= 0) throw new IOException("Theta and mutation rate must imply a positive, finite reference size");
        return n;
    }

    static BufferedWriter writer(Path dir, String file) throws IOException {
        return Files.newBufferedWriter(dir.resolve(file));
    }

    static void row(BufferedWriter w, Object... values) throws IOException {
        for (int j = 0; j < values.length; j++) {
            if (j > 0) w.write('\t');
            Object item = values[j];
            w.write(item instanceof Double d && d == Double.POSITIVE_INFINITY ? "Inf" : String.valueOf(item));
        }
        w.write('\n');
    }

    private static void writeTrajectory(Path dir, PsmcFit.Round fit, double n0, double years,
                                        boolean includeLast) throws IOException {
        var p = fit.parameters;
        int visible = includeLast ? p.states() : p.states() - p.widths()[p.widths().length - 1];
        try (var all = writer(dir,"trajectory.tsv"); var plot = writer(dir,"plot.tsv")) {
            row(all,"interval","group","left_2n0","right_2n0","divergence_2n0","relative_size","left_generations",
                    "right_generations","left_years","right_years","ne","included_in_plot");
            row(plot,"left_years","ne_10000","expected_recombinations","sigma","posterior_sigma");
            int k = 0;
            for (int g = 0; g < p.widths().length; g++) {
                for (int member = 0; member < p.widths()[g]; member++, k++) {
                    var state = fit.states.get(k);
                    double right = k + 1 < fit.states.size() ? fit.states.get(k + 1).time() : Double.POSITIVE_INFINITY;
                    double leftGen = 2 * n0 * (state.time() + fit.dt);
                    double rightGen = 2 * n0 * (right + fit.dt);
                    double ne = state.size() * n0;
                    row(all,k,g,state.time(),right,fit.dt,state.size(),leftGen,rightGen,leftGen*years,rightGen*years,ne,k<visible);
                    if (k < visible) row(plot,leftGen*years,ne/10000,state.recombinations(),state.sigma(),state.posteriorSigma());
                }
            }
        }
    }

    private static void writeHistory(Path dir, PsmcFit.Parameters p, double n0, double years) throws IOException {
        if (p.maximumTime() <= 0) throw new IOException("PA group reconstruction requires the positive maximum time used by psmc2history.pl; use trajectory for custom RS grids");
        double step = Math.log(1 + p.maximumTime()/0.1) / (p.states()-1);
        try (var text = writer(dir,"history.txt"); var tsv = writer(dir,"history.tsv")) {
            text.write("T " + p.theta() + "\nR " + p.rho() + "\nN " + p.widths().length + "\n");
            row(tsv,"group","first_atomic_interval","atomic_width","left_2n0","right_2n0","relative_size",
                    "left_generations","right_generations","left_years","right_years","ne");
            int start = 0;
            for (int i = 0; i < p.widths().length; i++) {
                int end = start + p.widths()[i];
                double left = .1 * (Math.exp(step*start)-1);
                double right = end < p.states() ? .1 * (Math.exp(step*end)-1) : Double.POSITIVE_INFINITY;
                double leftGen = 2*n0*left;
                double rightGen = 2*n0*right;
                text.write("H " + left + "\t" + p.sizes()[i] + "\n");
                row(tsv,i,start,p.widths()[i],left,right,p.sizes()[i],leftGen,rightGen,leftGen*years,rightGen*years,n0*p.sizes()[i]);
                start = end;
            }
        }
    }
}

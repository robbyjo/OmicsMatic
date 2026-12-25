/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Cox-style quantitative reconstruction from already identified peptide species. */
final class MaxLfqCli {
    private MaxLfqCli() {}

    private static final String HELP = """
            maxlfq quantify --input measurements.tsv --out NEW
            maxlfq evidence --input evidence.txt --peptides peptides.txt --out NEW
              [--normalization delayed|none] [--min-ratios 2] [--stabilize no|yes]
              [--msms optional|required] [--duplicates reject|sum]
            quantify TSV columns: protein, feature, run, sample, intensity, msms (1 or 0).
            Use linear intensities, zero for absence. Multiple runs per sample are summed fractions.
            evidence accepts unique-group exports. Duplicate positive intensities within a run are
            summed by default on evidence and rejected by default on quantify.
            Quantify and evidence skip feature matching. See maxlfq match for that step.
            SKIP3. Restore permitted inputs. FAIL2. Check the design, labels and intensities.
            NO_RESULT. Check overlaps. Never compare separate components as one profile.
            Inspect WARNINGS.md, analysis-status.json and docs/literature/maxlfq.md.
            """;

    private static boolean choice(Map<String,String> opts, String key, String def, String yes, String no)
            throws IOException {
        String s = opts.getOrDefault(key,def);
        if (s.equals(yes)) return true;
        if (s.equals(no)) return false;
        throw new IOException("Use --"+key+" "+yes+" or "+no);
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            out.print(MatchRunCli.HELP);
            return 0;
        }
        try {
            String mode = args[0];
            if (mode.equals("match")) {
                var opts=options(Arrays.copyOfRange(args,1,args.length),MatchRunCli.OPTIONS);
                return VariantScoreAnalysis.execute("maxlfq",mode,Map.of("out",required(opts,"out")),out,err,
                        (dir,meta,warnings)->MatchRunCli.run(opts,dir,meta,warnings));
            }
            if (!mode.equals("quantify") && !mode.equals("evidence")) throw new IOException("Choose quantify, evidence or match");
            boolean export = mode.equals("evidence");
            Set<String> keys = new HashSet<>(List.of("input","out","normalization","min-ratios",
                    "stabilize","duplicates","msms"));
            if (export) keys.add("peptides");
            var opts = options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("maxlfq",mode,Map.of("out",required(opts,"out")),out,err,
                    (dir,meta,warnings) -> {
                boolean normalize = choice(opts,"normalization","delayed","delayed","none");
                boolean stabilize = choice(opts,"stabilize","no","yes","no");
                boolean msms = choice(opts,"msms","optional","required","optional");
                boolean combine = choice(opts,"duplicates",export ? "sum" : "reject","sum","reject");
                int minimum = positive(opts.getOrDefault("min-ratios","2"),"--min-ratios");
                Pin data = input(opts,"input");
                Pin peptides = export ? input(opts,"peptides") : null;
                meta.put("input_sha256",data.sha256());
                if (export) meta.put("peptides_sha256",peptides.sha256());
                meta.put("minimum_ratios",minimum);
                meta.put("stabilize",stabilize);
                meta.put("require_tandem",msms);
                meta.put("sum_duplicates",combine);
                meta.put("normalization",normalize ? "delayed" : "none");
                var table = MaxLfqInputs.parse(data.path(),export ? peptides.path() : null,combine,meta,warnings);
                double[] factors = normalization(dir,table,normalize,meta,warnings);
                profiles(dir,table,factors,minimum,stabilize,msms,meta,warnings);
                data.check();
                if (export) peptides.check();
                warnings.add("Keep data private. Quantification uses supplied identifications. "
                        + "Search, match-between-runs, FDR estimation and differential testing are skipped.");
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See maxlfq --help. Use a new output directory.");
            return 2;
        }
    }

    private static double[] normalization(Path dir, MaxLfqInputs.Table t, boolean normalize,
                                          Map<String,Object> meta, List<String> warnings) throws IOException {
        double[] factors;
        if (normalize) {
            var fit = MaxLfqNormalization.fit(t.species(),t.sampleOfRun());
            factors = fit.factors();
            meta.put("initial_objective",fit.initialObjective());
            meta.put("final_objective",fit.objective());
            meta.put("iterations",fit.iterations());
            meta.put("normalization_ratios",fit.ratios());
            warnings.add("Delayed normalization assumes most features are stable across samples. Check normalization.tsv.");
            if (t.runs().size() != t.samples().size())
                warnings.add("Fractionated samples use a local nonlinear fit with summed fractions. Check identifiability.");
        } else {
            factors = new double[t.runs().size()];
            Arrays.fill(factors,1);
            warnings.add("Normalization disabled. Supply comparable linear intensities.");
        }
        try (var w = output(dir,"normalization.tsv","run","sample","factor")) {
            for (int r=0;r<factors.length;r++)
                w.printRecord(t.runs().get(r),t.samples().get(t.sampleOfRun()[r]),factors[r]);
        }
        return factors;
    }

    private static void profiles(Path dir, MaxLfqInputs.Table t, double[] factors, int minimum, boolean stabilize,
                                 boolean msms, Map<String,Object> meta, List<String> warnings) throws IOException {
        long disconnected = 0, noRatio = 0, isolated = 0, stabilized = 0, inferred = 0;
        int n = t.samples().size();
        try (var values = output(dir,"profiles.tsv","protein","sample","component","raw_sum","lfq");
             var pairs = output(dir,"edges.tsv","protein","left","right","shared","median_log2","weight","log2_ratio");
             var stats = output(dir,"proteins.tsv","protein","features","edges","components","isolated","rms_log2")) {
            for (var entry : t.groups().entrySet()) {
                String protein = entry.getKey();
                double[] totals = new double[n];
                var matrix = new ArrayList<double[]>();
                var confirmed = new ArrayList<boolean[]>();
                for (var signal : entry.getValue()) {
                    double[] sums = new double[n];
                    boolean[] flags = new boolean[n];
                    for (int r=0;r<factors.length;r++) {
                        double raw = signal.values()[r];
                        if (raw == 0) continue;
                        int k = t.sampleOfRun()[r];
                        double adjusted = raw * factors[r];
                        sums[k] += adjusted;
                        totals[k] += raw;
                        if (!(adjusted > 0) || !Double.isFinite(sums[k]) || !Double.isFinite(totals[k]))
                            throw new IOException("Feature intensity outside representable range. Rescale inputs");
                        flags[k] |= signal.tandem()[r];
                    }
                    matrix.add(sums);
                    confirmed.add(flags);
                }
                var result = MaxLfqProfile.fit(matrix,totals,minimum,stabilize,msms ? confirmed : null);
                int components = 0, zero = 0;
                for (int k=0;k<n;k++) {
                    int id = result.component()[k];
                    if (id == 0) zero++;
                    components = Math.max(components,id);
                    values.printRecord(protein,t.samples().get(k),id,totals[k],result.intensities()[k]);
                }
                for (var edge : result.edges()) {
                    pairs.printRecord(protein,t.samples().get(edge.left()),t.samples().get(edge.right()),
                            edge.shared(),edge.medianLog2(),edge.weight(),edge.log2Ratio());
                    if (edge.weight() > 0) stabilized++;
                }
                stats.printRecord(protein,matrix.size(),result.edges().size(),components,zero,result.residual());
                if (components > 1) disconnected++;
                if (components == 0) noRatio++;
                isolated += zero;
                inferred += n-zero;
            }
        }
        meta.put("quantified_values",inferred);
        meta.put("zero_values",isolated);
        meta.put("disconnected_groups",disconnected);
        meta.put("groups_without_ratios",noRatio);
        meta.put("stabilized_edges",stabilized);
        if (inferred == 0) warnings.add(0,"NO_RESULT. No supported sample pair. Review feature overlap, "
                + "the minimum ratio count and MS/MS requirement.");
        if (isolated > 0) warnings.add(isolated+" sample-group values have component 0. "
                +"These zeros indicate no valid ratio. Do not interpret them as measured absence.");
        if (disconnected > 0) warnings.add(disconnected+" proteins have separate components. "
                +"Compare samples only within the same positive component of each protein.");
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.IntStream;
import org.jlinalg.expression.GeNorm;

/** Reference-gene stability and fixed normalization with explicit assay calibration. */
final class GeNormAnalysis {
    private static final GeNorm.Scale LOG = GeNorm.Scale.LOG2_QUANTITY;
    static final String HELP = """
            genorm rank --input SAMPLES.tsv --scale quantity|log2-quantity|cq --out NEW [--references IDS.txt]
            genorm normalize --input SAMPLES.tsv --scale quantity|log2-quantity|cq --references IDS.txt --out NEW
                [--calibrators SAMPLE_IDS.txt] [--control-mean geometric|arithmetic]
            Input header: sample_id then assay names. Lists contain one unique ID per line, without a header.
            For cq supply --efficiencies FACTORS.tsv (gene, efficiency) and --calibrators SAMPLE_IDS.txt.
            Efficiency is the amplification factor per cycle (2 for doubling). Each calibrating assay uses
            the mean Cq of the selected samples. For normalization these samples also define the
            target fold denominator. Its default is the geometric mean.
            Outputs: ranking.tsv, stability.tsv and variation.tsv for rank, or factors.tsv and normalized.tsv
            for normalize. With no explicitly selected controls the fold columns contain NA.
            """;
    private GeNormAnalysis() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        String op = args[0];
        try {
            if (!Set.of("rank","normalize").contains(op)) throw new IOException("Unknown geNorm operation " + op);
            Set<String> allowed = new HashSet<>(List.of("input","out","scale","references","efficiencies","calibrators"));
            boolean rank = op.equals("rank");
            if (!rank) allowed.add("control-mean");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("geNorm",op,options,out,err,(dir,manifest,warnings)->{
                String scale = FollowupSupport.required(options,"scale");
                if (!Set.of("quantity","log2-quantity","cq").contains(scale)) throw new IOException("Unknown assay scale " + scale);
                var data = GeNormAssays.read(Path.of(FollowupSupport.required(options,"input")),scale);
                int[] calibrators = new int[0];
                if (options.containsKey("calibrators")) {
                    var samples = GeNormAssays.names(auxiliary(options,"calibrators",manifest));
                    calibrators = GeNormAssays.lookup(samples,data.samples());
                    manifest.put("calibrator_sample_ids",samples);
                }
                if ("cq".equals(scale)) {
                    if (calibrators.length==0) throw new IOException("For Cq supply the calibrator sample IDs");
                    manifest.put("amplification_factors_per_cycle",
                            GeNormAssays.cqToLog2(data,auxiliary(options,"efficiencies",manifest),calibrators));
                } else if (options.containsKey("efficiencies") || (rank && calibrators.length>0)) {
                    throw new IOException("Efficiencies and rank calibrators apply to Cq conversion");
                }
                List<String> genes = options.containsKey("references") || !rank
                        ? GeNormAssays.names(auxiliary(options,"references",manifest)) : data.genes();
                int[] indices = GeNormAssays.lookup(genes,data.genes());
                if (indices.length<2) throw new IOException("Supply at least two distinct reference assays");
                manifest.put("sample_count",data.samples().size());
                manifest.put("reference_assays",genes);
                manifest.put("input_scale",scale);
                if (rank) {
                    writeRanking(dir,genes,GeNorm.select(GeNormAssays.columns(data,indices),LOG));
                } else {
                    String mean = options.getOrDefault("control-mean","geometric");
                    if (!Set.of("geometric","arithmetic").contains(mean) || (options.containsKey("control-mean") && calibrators.length==0))
                        throw new IOException("Use --control-mean arithmetic or geometric together with --calibrators");
                    manifest.put("fold_denominator",calibrators.length>0 ? mean : "unavailable");
                    writeNormalized(dir,data,indices,calibrators,mean,warnings);
                }
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See genorm " + op + " --help."); return 2;
        }
    }

    private static Path auxiliary(Map<String,String> options,String key,Map<String,Object> manifest) throws IOException {
        Path path = Path.of(FollowupSupport.required(options,key));
        manifest.put(key+"_sha256",FollowupSupport.hash(path));
        return path;
    }

    private static void writeRanking(Path dir,List<String> genes,GeNorm.Result result) throws IOException {
        try (var ranking=writer(dir,"ranking.tsv"); var m=writer(dir,"stability.tsv"); var v=writer(dir,"variation.tsv")) {
            row(ranking,"gene","rank","final_pair");
            int[] order = result.order();
            for (int j=0;j<order.length;j++) row(ranking,genes.get(order[j]),j<2 ? 1 : j+1,j<2);
            row(m,"remaining","gene","M","mean_M","removed");
            row(v,"n","n_plus_1","V");
            for (var s:result.steps()) {
                int[] active = s.columns();
                double[] stability = s.stabilityM();
                for(int j=0;j<active.length;j++) row(m,active.length,genes.get(active[j]),stability[j],
                        s.meanM(),active[j]==s.removedColumn());
                if (active.length>2) row(v,active.length-1,active.length,s.variationToNext());
            }
        }
    }

    private static void writeNormalized(Path dir,GeNormAssays.Matrix data,int[] indices,int[] controls,
                                        String mean,List<String> warnings) throws IOException {
        double[] nf = GeNorm.log2Factors(data.values(),LOG,indices);
        Set<Integer> refs = new HashSet<>();
        for (int j:indices) refs.add(j);
        int[] targets = IntStream.range(0,data.genes().size()).filter(j->!refs.contains(j)).toArray();
        double[][] values = targets.length==0 ? null : GeNorm.normalizeLog2(GeNormAssays.columns(data,targets),LOG,nf);
        double[] baseline = new double[targets.length];
        if (controls.length>0) for(int t=0;t<targets.length;t++) baseline[t]=controlMean(values,t,controls,mean);
        boolean outOfRange = false;
        try (var factors=writer(dir,"factors.tsv"); var norm=writer(dir,"normalized.tsv")) {
            row(factors,"sample_id","log2_factor","factor");
            row(norm,"sample_id","target","log2_normalized","normalized","log2_fold","fold");
            for(int s=0;s<data.samples().size();s++) {
                String sample = data.samples().get(s);
                String linearFactor = linear(nf[s]);
                outOfRange |= linearFactor.equals("NA");
                row(factors,sample,nf[s],linearFactor);
                for(int t=0;t<targets.length;t++) {
                    double q = values[s][t];
                    String qty = linear(q), fold = "NA", lf = "NA";
                    if (controls.length>0) {
                        double change = q-baseline[t];
                        if (!Double.isFinite(change)) throw new IOException("Nonfinite log2 fold calculation");
                        lf=Double.toString(change); fold=linear(change);
                        outOfRange |= fold.equals("NA");
                    }
                    outOfRange |= qty.equals("NA");
                    row(norm,sample,data.genes().get(targets[t]),q,qty,lf,fold);
                }
            }
        }
        if (outOfRange) warnings.add("A positive linear quantity was outside double precision; its finite log2 value is retained and its linear field is NA.");
        if (targets.length==0) warnings.add("All assays were designated as references. Per-sample factors are available. The target table has no rows.");
    }

    private static double controlMean(double[][] values,int col,int[] ids,String rule) {
        if (rule.equals("geometric")) {
            double mean=0;
            for(int s:ids) mean+=values[s][col]/ids.length;
            return mean;
        }
        double max=Double.NEGATIVE_INFINITY;
        for(int s:ids) max=Math.max(max,values[s][col]);
        double total=0;
        for(int s:ids) total+=Math.pow(2,values[s][col]-max);
        return max+Math.log(total/ids.length)/Math.log(2);
    }

    private static String linear(double x) {
        double y=Math.pow(2,x);
        return Double.isFinite(y) && y>0 ? Double.toString(y) : "NA";
    }

    private static BufferedWriter writer(Path d,String f) throws IOException { return Files.newBufferedWriter(d.resolve(f)); }

    private static void row(BufferedWriter w,Object... fields) throws IOException {
        for (int i=0;i<fields.length;i++) {
            if (i>0) w.write('\t');
            w.write(String.valueOf(fields[i]));
        }
        w.write('\n');
    }
}

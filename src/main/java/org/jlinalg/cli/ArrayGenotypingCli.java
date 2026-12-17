/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Diploid genotype scoring from supplied human array posterior clusters and allele summaries. */
final class ArrayGenotypingCli {
    private ArrayGenotypingCli() {}

    static final String HELP = """
            array-genotyping call --input intensities.tsv --models posteriors.tsv --out NEW
              [--max-error 0.15] [--min-call-rate 0.95] [--ocean 0.00001]
              [--weights strength|equal] [--inflate 0]
              Supply sample_id, probeset_id, a, b in sample blocks with each modeled probe once.
              Use linear allele summaries or paired NA. Supply id, BB, AB and AA fitted clusters
              with meanX,varX,k,v,meanY,varY,covarXY or expanded Cluster_AA_* etc. fields.
              Autosomal diploid biallelic scoring only. No raw array processing or cluster fitting.
            array-genotyping dqc --input controls.tsv --minimum FRACTION --out NEW
              Supply sample_id, channel (AT or GC), contrast for prepared nonpolymorphic controls.
            """;

    private static final List<String> LABELS = List.of("AA","AB","BB","NC");
    private static final String[] MODEL = {"Mean","Variance","MeanStrength","VarianceStrength","YM","YSS","YXSS"};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean calls = switch (args[0]) {
                case "call" -> true;
                case "dqc" -> false;
                default -> throw new IllegalArgumentException("Choose call or dqc");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),calls ?
                    Set.of("input","out","models","weights","ocean","inflate","max-error","min-call-rate") :
                    Set.of("input","out","minimum"));
            return VariantScoreAnalysis.execute("array-genotyping",args[0],opts,out,err,
                    (dir,manifest,warnings) -> {
                        if (calls) call(opts,dir,manifest,warnings);
                        else dish(opts,dir,manifest,warnings);
                    });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See array-genotyping --help.");
            return 2;
        }
    }

    private static BigDecimal fraction(String value, String name) throws IOException {
        try {
            var x = new BigDecimal(value);
            if (x.signum()>=0 && x.compareTo(BigDecimal.ONE)<=0) return x;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Use a fraction in [0,1] for --" + name);
    }

    private static boolean passes(int n, int total, BigDecimal cut) {
        return BigDecimal.valueOf(n).compareTo(cut.multiply(BigDecimal.valueOf(total)))>=0;
    }

    private static final class Dish {
        final ArrayList<Double> at = new ArrayList<>();
        int n;
        double mean, m2;
        void add(double contrast) throws IOException {
            // APT accumulates GC observations after conversion to single precision.
            float x = (float)contrast;
            if (!Float.isFinite(x)) throw new IOException("Check GC contrast scale");
            double delta = x-mean;
            mean += delta/++n;
            m2 += delta*(x-mean);
        }
    }

    private static void dish(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var input = input(options,"input");
        var minimum = fraction(FollowupSupport.required(options,"minimum"),"minimum");
        Map<String,Dish> samples = new LinkedHashMap<>();
        try (var table = open(input.path(),"sample_id","channel","contrast")) {
            for (var row : table) {
                var s = samples.computeIfAbsent(field(row,"sample_id"),k -> new Dish());
                double x = number(field(row,"contrast"),"contrast");
                switch (field(row,"channel")) {
                    case "AT" -> s.at.add(x);
                    case "GC" -> s.add(x);
                    default -> throw new IOException("Control channel must be AT or GC");
                }
            }
        }
        if (samples.isEmpty()) throw new IOException("Supply numeric AT and GC contrast controls");
        int failed = 0;
        try (var out = VariantScoreAnalysis.output(dir,"dish.tsv","sample_id","n_AT","n_GC","gc_mean","gc_sd",
                "threshold","n_below","dqc","pass")) {
            for (var entry : samples.entrySet()) {
                Dish s = entry.getValue();
                if (s.at.isEmpty() || s.n<2) throw new IOException("Supply at least one AT and two GC controls per sample");
                float mean = (float)s.mean, sd = (float)Math.sqrt(s.m2/(s.n-1));
                float threshold = mean + 2*sd;
                if (!Float.isFinite(threshold)) throw new IOException("Nonfinite DQC threshold. Check control contrasts");
                int below = 0;
                for (double x : s.at) if (x<threshold) below++;
                boolean pass = passes(s.at.size()-below,s.at.size(),minimum);
                if (!pass) failed++;
                out.printRecord(entry.getKey(),s.at.size(),s.n,(double)mean,(double)sd,(double)threshold,below,
                        1-below/(double)s.at.size(),pass);
            }
        }
        if (failed>0) warnings.add(failed + " samples fall below --minimum. Review dish.tsv before genotyping.");
        input.check();
        manifest.put("controls_sha256",input.sha256());
        manifest.put("samples",samples.size());
    }

    private record Cluster(double x, double y, double scaleX, double scaleY, double rho, double logDensity) {
        double logAt(double a, double b) {
            double dx = (a-x)/scaleX;
            double dy = (b-y)/scaleY;
            double residual = dy-rho*dx;
            return logDensity-0.5*(dx*dx+residual*residual/(1-rho*rho));
        }
    }

    private static final class Probe {
        final Cluster[] clusters = new Cluster[3];
        final int index;
        final int[] counts = new int[4];

        Probe(CSVRecord row, boolean compact, boolean strength, double inflate, int index) throws IOException {
            this.index = index;
            double[][] params = new double[3][7];
            double sum = 0;
            for (int i=0;i<3;i++) {
                String label = LABELS.get(i);
                String[] values = compact ? field(row,label).split(",",-1) : null;
                if (compact && values.length!=7) throw new IOException("Supply seven values per 2D cluster in " + label);
                for (int j=0;j<7;j++) {
                    String key = "Cluster_" + label + "_" + MODEL[j];
                    double d = number(compact ? values[j] : field(row,key),key);
                    params[i][j] = compact ? (float)d : d;
                    if (!Double.isFinite(params[i][j])) throw new IOException("Check numeric range for " + key);
                }
                sum += params[i][2];
            }
            for (int i=0;i<3;i++) {
                double[] p = params[i];
                if (p[1]<=0 || p[2]<=0 || p[3]<0 || p[5]<=0)
                    throw new IOException("Require positive variances and mean strengths and nonnegative variance strengths");
                double factor = Math.sqrt(1+inflate/p[2]);
                double sx = Math.sqrt(p[1]), sy = Math.sqrt(p[5]);
                double rho = (p[6]/sx)/sy;
                if (!(Math.abs(rho)<1) || !Double.isFinite(sx*factor + sy*factor + sum))
                    throw new IOException("Check positive-definite cluster covariance and parameter scale for " + field(row,"id"));
                double log = -Math.log(6.28318531)-Math.log(sx*factor)-Math.log(sy*factor)-0.5*Math.log1p(-rho*rho);
                if (strength) log += Math.log(p[2])-Math.log(sum);
                clusters[i] = new Cluster(p[0],p[4],sx*factor,sy*factor,rho,log);
            }
        }
    }

    private static Map<String,Probe> models(Path file, boolean strength, double inflate) throws IOException {
        Map<String,Probe> result = new LinkedHashMap<>();
        try (var table = CSVFormat.TDF.builder().setCommentMarker('#').setHeader().setSkipHeaderRecord(true)
                .get().parse(FollowupSupport.textReader(file))) {
            var h = table.getHeaderNames();
            if (h.contains("") || !h.contains("id") || new HashSet<>(h).size()!=h.size())
                throw new IOException("Use unique model headers including id");
            boolean compact = h.containsAll(List.of("AA","AB","BB"));
            for (var row : table) {
                String id = field(row,"id");
                if (result.put(id,new Probe(row,compact,strength,inflate,result.size()))!=null)
                    throw new IOException("Remove duplicate model id " + id);
            }
        }
        if (result.isEmpty()) throw new IOException("Supply fitted two-dimensional posterior clusters");
        return result;
    }

    private static int score(CSVRecord row, Probe probe, double background, double cutoff,
                             VariantScoreAnalysis.TableWriter output, long[] flags) throws IOException {
        String sample = field(row,"sample_id"), id = field(row,"probeset_id");
        String a = field(row,"a"), b = field(row,"b");
        if (a.equals("NA") && b.equals("NA")) {
            flags[0]++;
            output.printRecord(sample,id,"NA","NA","NA","NA","NA","NA","NA","NA","NC");
            return 3;
        }
        double av = number(a,"a"), bv = number(b,"b");
        if (av<0 || bv<0) throw new IOException("Supply nonnegative linear allele summaries or paired NA");
        if (av==0 || bv==0) flags[1]++;
        double la = Math.log(av==0 ? 0.001 : av)/Math.log(2);
        double lb = Math.log(bv==0 ? 0.001 : bv)/Math.log(2);
        double x = la-lb, y = (la+lb)/2;
        double[] probs = new double[4];
        probs[3] = background;
        for (int i=0;i<3;i++) probs[i] = probe.clusters[i].logAt(x,y);
        double peak = Math.max(Math.max(probs[0],probs[1]),Math.max(probs[2],probs[3]));
        if (!Double.isFinite(peak)) throw new IOException("Ill-scaled model or summaries at " + id);
        double total = 0;
        for (int i=0;i<4;i++) {
            probs[i] = Math.exp(probs[i]-peak);
            total += probs[i];
        }
        for (int i=0;i<4;i++) probs[i] /= total;
        int best = 2; // An exact tie prefers BB, then AB, then AA.
        for (int i=1;i>=0;i--) if (probs[i]>probs[best]) best=i;
        double error = 1-probs[best];
        int call = error<=cutoff ? best : 3;
        output.printRecord(sample,id,x,y,probs[0],probs[1],probs[2],probs[3],error,LABELS.get(best),LABELS.get(call));
        return call;
    }

    private static boolean sample(VariantScoreAnalysis.TableWriter out, String id, int[] counts, int n,
                                  BigDecimal cut) throws IOException {
        int called = counts[0]+counts[1]+counts[2];
        if (called+counts[3]!=n)
            throw new IOException("Supply each modeled probe exactly once for " + id + ". Mark missing measurements NA in both columns");
        boolean pass = passes(called,n,cut);
        out.printRecord(id,counts[0],counts[1],counts[2],counts[3],called/(double)n,
                called==0 ? "NA" : counts[1]/(double)called,pass);
        return pass;
    }

    private static void call(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var input = input(options,"input");
        var modelFile = input(options,"models");
        BigDecimal minimum = fraction(options.getOrDefault("min-call-rate","0.95"),"min-call-rate");
        double maxError = fraction(options.getOrDefault("max-error","0.15"),"max-error").doubleValue();
        double ocean = fraction(options.getOrDefault("ocean","0.00001"),"ocean").doubleValue();
        double inflate = number(options.getOrDefault("inflate","0"),"inflate");
        if (inflate<0) throw new IOException("Choose a nonnegative --inflate");
        boolean strength = switch (options.getOrDefault("weights","strength")) {
            case "strength" -> true;
            case "equal" -> false;
            default -> throw new IOException("Choose --weights strength or equal");
        };
        var models = models(modelFile.path(),strength,inflate);
        var samples = new HashSet<String>();
        var seen = new BitSet(models.size());
        var counts = new int[4];
        long[] flags = new long[2];
        int failed = 0;
        String previous = null;
        try (var table = open(input.path(),"sample_id","probeset_id","a","b");
             var calls = VariantScoreAnalysis.output(dir,"calls.tsv","sample_id","probeset_id","contrast","size",
                     "p_AA","p_AB","p_BB","p_background","error","forced_call","call");
             var qc = VariantScoreAnalysis.output(dir,"samples.tsv","sample_id","n_AA","n_AB","n_BB","n_NC",
                     "call_rate","heterozygosity","pass")) {
            for (var row : table) {
                String sample = field(row,"sample_id"), id = field(row,"probeset_id");
                if (!sample.equals(previous)) {
                    if (!samples.add(sample)) throw new IOException("Group all rows of each sample in one block");
                    if (previous!=null && !sample(qc,previous,counts,models.size(),minimum)) failed++;
                    previous=sample;
                    Arrays.fill(counts,0);
                    seen.clear();
                }
                Probe probe = models.get(id);
                if (probe==null) throw new VariantScoreAnalysis.Unavailable("Supply a fitted posterior for probe " + id);
                if (seen.get(probe.index)) throw new IOException("Remove duplicate sample/probe pair " + sample + " " + id);
                seen.set(probe.index);
                int gt = score(row,probe,Math.log(ocean),maxError,calls,flags);
                counts[gt]++;
                probe.counts[gt]++;
            }
            if (previous==null) throw new IOException("Supply at least one complete sample block");
            if (!sample(qc,previous,counts,models.size(),minimum)) failed++;
        }
        try (var probes = VariantScoreAnalysis.output(dir,"probesets.tsv","probeset_id","n_AA","n_AB","n_BB",
                "n_NC","call_rate","maf")) {
            for (var entry : models.entrySet()) {
                int[] c = entry.getValue().counts;
                int called = samples.size()-c[3];
                double minor = Math.min(c[0],c[2])+c[1]/2.0;
                probes.printRecord(entry.getKey(),c[0],c[1],c[2],c[3],called/(double)samples.size(),
                        called==0 ? "NA" : minor/called);
            }
        }
        if (failed>0) warnings.add(failed + " samples failed --min-call-rate. Review samples.tsv. Probeset totals include all samples.");
        if (flags[0]>0) warnings.add(flags[0] + " missing measurement pairs count as NC. Check for incomplete input.");
        if (flags[1]>0) warnings.add(flags[1] + " pairs contained zero intensities. MvA replaces exact zeros with 0.001.");
        input.check();
        modelFile.check();
        manifest.put("input_sha256",input.sha256());
        manifest.put("models_sha256",modelFile.sha256());
        manifest.put("samples",samples.size());
        manifest.put("probesets",models.size());
        manifest.put("failed_samples",failed);
        manifest.put("weights",strength ? "strength" : "equal");
        manifest.put("ocean",ocean);
        manifest.put("inflate",inflate);
        manifest.put("max_error",maxError);
        manifest.put("min_call_rate",minimum.toString());
    }
}

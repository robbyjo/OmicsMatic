/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.apache.commons.math3.special.Gamma;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P056 retrospective numerical review for previously summarized observations. */
final class PiscesCli {
    private PiscesCli() {}

    private static final String HELP = """
            pisces score --input counts.tsv[.gz] [--profile counts-by-category.tsv[.gz]] --out NEW
            pisces summarize --input fractions.tsv[.gz] --out NEW
              summarize groups cohort, sample, fraction rows for the P056 Figure 3c mean.
              Review anonymous counts and existing labels with Pisces 5.2.10.49 arithmetic.
              Required fields: id, category, support, depth, noise_q, label, lod
              Labels: hom-ref, hom-alt, het, no-call. lod is a supplied fraction in (0,1].
              Optional basic recalibration profile: category, count, possible (12 rows).
              Reports both somatic and threshold-diploid quality for the supplied label.
              No sequences, genotype inference, clinical interpretation or original workflow.
              SKIP3 missing file. FAIL2 inconsistent counts or labels. Review WARNINGS.md
              and analysis-status.json. See docs/literature/pisces.md for assumptions.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean score = args[0].equals("score");
            require(score || args[0].equals("summarize"), "Choose score or summarize");
            var opt = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),score ? Set.of("input","profile","out") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("pisces",args[0],opt,out,err,(dir,m,w) -> {
                Pin counts = input(opt,"input");
                m.put("input_sha256",counts.sha256());
                m.put("study","P056");
                m.put("pisces_version","5.2.10.49");
                if (!score) {
                    summarize(counts.path(),dir);
                    counts.check();
                    return;
                }
                m.put("quality_cap",100);
                m.put("basic_recalibration",opt.containsKey("profile"));
                Map<String,Integer> rates = Map.of();
                if (opt.containsKey("profile")) {
                    Pin profile = input(opt,"profile");
                    m.put("profile_sha256",profile.sha256());
                    rates = calibrate(profile.path(),dir,w);
                    profile.check();
                }
                review(counts.path(),dir,rates,w);
                counts.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See pisces --help.");
            return 2;
        }
    }

    private static void require(boolean ok, String error) {
        if (!ok) throw new IllegalArgumentException(error);
    }

    private static int count(CSVRecord row, String key) throws IOException {
        String s = field(row,key);
        try {
            int n = Integer.parseInt(s);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected nonnegative integer "+key+" at row "+row.getRecordNumber());
    }

    private static String key(CSVRecord row, String column) throws IOException {
        String s = field(row,column);
        require(!s.equals("NA") && s.matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,127}"),
                "Use a nonmissing opaque "+column+" at row "+row.getRecordNumber());
        return s;
    }

    private record Group(String cohort, String sample) {}

    private static void summarize(Path path, Path dir) throws IOException {
        var groups = new LinkedHashMap<Group,DoubleSummaryStatistics>();
        try (var table = open(path,"cohort","sample","fraction")) {
            for (var row : table) {
                Group g = new Group(key(row,"cohort"),key(row,"sample"));
                double f = number(field(row,"fraction"),"fraction");
                require(f >= 0 && f <= 1,"Supply fractions from 0 to 1 at row "+row.getRecordNumber());
                groups.computeIfAbsent(g,k->new DoubleSummaryStatistics()).accept(f);
            }
        }
        require(!groups.isEmpty(),"Supply at least one fraction");
        try (var out = output(dir,"summarize.tsv","cohort","sample","n","mean_fraction")) {
            for (var entry : groups.entrySet()) {
                Group g = entry.getKey();
                var stats = entry.getValue();
                out.printRecord(g.cohort,g.sample,stats.getCount(),stats.getAverage());
            }
        }
    }

    // Pisces basic quality recalibration. Dropping extremes affects the threshold only.
    private static Map<String,Integer> calibrate(Path path, Path dir, List<String> warnings) throws IOException {
        var counts = new LinkedHashMap<String,Integer>();
        int possible = 0;
        long total = 0;
        try (var table = open(path,"category","count","possible")) {
            for (var row : table) {
                String cat = key(row,"category");
                int n = count(row,"count"), denom = count(row,"possible");
                require(denom > 0 && (possible == 0 || possible == denom),
                        "Supply one common positive possible total");
                possible = denom;
                total += n;
                require(counts.putIfAbsent(cat,n) == null,"Duplicate profile category "+cat);
            }
        }
        require(counts.size() == 12 && total <= possible,
                "Supply all 12 disjoint category counts with sum at most possible");
        int[] sorted = counts.values().stream().mapToInt(i->i).sorted().toArray();
        double mean = 0, variance = 0;
        for (int i=2; i<10; i++) mean += sorted[i]/8.0;
        for (int i=2; i<10; i++) {
            double d = mean - sorted[i];
            variance += d*d/8;
        }
        double cutoff = mean + 2*Math.sqrt(variance);
        var rates = new HashMap<String,Integer>();
        try (var out = output(dir,"calibration.tsv","category","count","possible","trimmed_mean",
                "trimmed_sd","cutoff","updated","noise_q")) {
            for (var entry : counts.entrySet()) {
                int n = entry.getValue();
                boolean changed = n > cutoff;
                int q = changed ? (int)phred(0.01 + (double)n/possible) : -1;
                rates.put(entry.getKey(),q);
                out.printRecord(entry.getKey(),n,possible,mean,Math.sqrt(variance),cutoff,changed,changed ? q : "NA");
            }
        }
        if (rates.values().stream().noneMatch(q -> q >= 0))
            warnings.add("No profile category exceeds the cutoff. Original scores are retained.");
        return rates;
    }

    private static void review(Path path, Path dir, Map<String,Integer> rates, List<String> warnings)
            throws IOException {
        var ids = new HashSet<String>();
        int changed = 0, low = 0, empty = 0, noCall = 0;
        try (var table = open(path,"id","category","support","depth","noise_q","label","lod");
             var out = output(dir,"score.tsv","id","category","support","depth","label","noise_q",
                     "quality","somatic_gq","diploid_gq","updated","effective_noise_q","final_quality",
                     "final_somatic_gq","final_diploid_gq","new_low_q")) {
            for (var row : table) {
                String id = key(row,"id"), cat = key(row,"category"), label = field(row,"label");
                require(ids.add(id),"Duplicate id "+id);
                require(rates.isEmpty() || rates.containsKey(cat),"Unknown profile category "+cat);
                require(Set.of("hom-ref","hom-alt","het","no-call").contains(label),"Invalid label for "+id);
                int depth = count(row,"depth"), support = count(row,"support"), noise = count(row,"noise_q");
                require(support <= depth && depth <= 1_000_000 && noise <= 100,
                        "Check support <= depth <= 1000000 and noise_q <= 100 for "+id);
                float lod = Float.parseFloat(field(row,"lod"));
                require(lod > 0 && lod <= 1,"Specify lod in (0,1] for "+id);
                int q = quality(support,depth,noise);
                int som = somatic(support,depth,label,lod,q);
                int dip = diploid(support,depth,label);
                int revised = rates.getOrDefault(cat,-1);
                boolean update = revised >= 0;
                int finalQ = update ? quality(support,depth,revised) : q;
                boolean newLow = update && finalQ < 30;
                // Pisces VQR overwrites the GQ field with the new quality, without refitting either model.
                out.printRecord(id,cat,support,depth,label,noise,q,som,dip,update,update ? revised : noise,
                        finalQ,update ? finalQ : som,update ? finalQ : dip,newLow);
                if (update) changed++;
                if (newLow) low++;
                if (depth == 0) empty++;
                if (label.equals("no-call")) noCall++;
            }
        }
        require(!ids.isEmpty(),"Supply at least one count row");
        if (empty > 0) warnings.add(empty+" zero-depth rows received score zero. Check the count summaries.");
        if (noCall > 0) warnings.add(noCall+" no-call labels. Recalibration may replace a quality field but cannot assign a label.");
        if (low > 0) warnings.add(low+" updated rows have quality below 30. Review new_low_q.");
        try (var out = output(dir,"summary.tsv","rows","updated","new_low_q","no_call","zero_depth")) {
            out.printRecord(ids.size(),changed,low,noCall,empty);
        }
    }

    private static double phred(double p) { return -10*Math.log10(p); }
    private static int rounded(double q) { return (int)Math.rint(Math.max(0,Math.min(100,q))); }

    static int quality(int k, int n, int noise) {
        if (k <= 0 || n <= 0) return 0;
        double lambda = n*Math.pow(10.0,-noise/10.0);
        // The original computes 1 - CDF and switches to a log-mass correction at cancellation.
        double tail = 1.0 - Gamma.regularizedGammaQ(k,lambda);
        if (tail > 0) return rounded(phred(tail));
        double correction = (k-lambda)/k;
        double q = -10*(logPoisson(k-1,lambda) - Math.log(2*correction))/Math.log(10);
        return rounded(q);
    }

    private static double logPoisson(int k,double lambda) {
        return k*Math.log(lambda)-lambda-Gamma.logGamma(k+1.0);
    }

    private static double logBinomial(int k,int n,double p) {
        return Gamma.logGamma(n+1.0)-Gamma.logGamma(k+1.0)-Gamma.logGamma(n-k+1.0)
                + k*Math.log(p)+(n-k)*Math.log(1-p);
    }

    private static int somatic(int k,int n,String label,float lod,int q) {
        if (n == 0 || label.equals("no-call")) return 0;
        if (label.equals("het")) return q;
        float other = (1f-(float)k/n)*n;
        float expected = lod*n;
        if (other >= expected) return 0;
        double p = legacyCdf((int)other+1,expected);
        return rounded(phred(Math.pow(10.0,-q/10.0) + p));
    }

    // For shape >= 700 Pisces changes the normalizer from log Gamma(a) to
    // the leading Stirling expression for log Gamma(a+1), even on the upper tail.
    private static double legacyCdf(int a,double x) {
        double norm = a < 700 ? Gamma.logGamma(a)
                : (a+0.5)*Math.log(a)-a+0.5*Math.log(2*Math.PI);
        if (x >= a+1.0) return Gamma.regularizedGammaQ(a,x)*Math.exp(Gamma.logGamma(a)-norm);
        double term = 1.0/a, sum = term;
        for (int i=1; i<=300; i++) {
            term *= x/(a+i);
            sum += term;
            if (term < sum*1e-20) return 1 - sum*Math.exp(a*Math.log(x)-x-norm);
        }
        throw new IllegalArgumentException("Legacy somatic CDF did not converge. Review high counts separately");
    }

    private static int diploid(int k,int n,String label) {
        if (n == 0 || label.equals("no-call")) return 0;
        double delta;
        switch (label) {
            case "hom-ref" -> delta = logPoisson(n-k,0.05f*n) - logBinomial(n-k,n,0.40f);
            case "hom-alt" -> delta = logPoisson(n-k,0.075f*n) - logBinomial(k,n,0.40f);
            case "het" -> {
                float fraction = (float)k/n;
                int effective = (int)(n*fraction);
                delta = logBinomial(effective,n,0.40f) - logBinomial(effective,n,
                        fraction >= 0.5f ? 1f-0.10f : 0.10f);
            }
            default -> throw new IllegalArgumentException("Unknown supplied class");
        }
        return (int)Math.max(0,Math.min(100,Math.floor(10*Math.log10(Math.E)*delta)));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** P103 cohort-level calculations on aggregate human gene statistics. */
final class CohortBurdenCli {
    private CohortBurdenCli() {}
    private static final double CUTOFF = .05 / 18395;
    private static final BigDecimal SCORE = new BigDecimal("-5.056");
    private static final String BACKGROUND = "BACKGROUND";

    static final String HELP = """
            cohort-burden collapse --input TSV --null TSV --method exact|simulate [--draws 10000] [--seed 1] --out NEW
              Supply gene, s_obs (nonpositive total), n_exp (expected count) per cohort summary.
              Weighted null histograms need gene, score (nonpositive), weight with BACKGROUND for the pooled null.
              P103 equation 21 uses the product of two conditional lower tails at each Poisson count.
              Use exact for small discrete supports or simulate for independently sampled paths.
            cohort-burden review --input TSV --missing published|unknown [--p-values collapse.tsv] --out NEW
              Apply P103 Table 6 criteria to gene, min_score, collapse_pvalue, ukbb_flag, pathogenic_flag,
              constraint_flag and known. Omit collapse_pvalue if --p-values supplies all matched tests.
              Choose published for missing scores and p values treated as no hit, or unknown for incomplete data.
              Use NA for missing values. Review decisions.tsv, summary.tsv and WARNINGS.md.
              Human cohort statistics only. No individual-level prediction, model training or clinical interpretation.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean review = args[0].equals("review");
            if (!review && !args[0].equals("collapse")) throw new IllegalArgumentException("Use review or collapse");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), review
                    ? Set.of("input","missing","p-values","out")
                    : Set.of("input","null","method","draws","seed","out"));
            return VariantScoreAnalysis.execute("cohort-burden",args[0],opts,out,err,(dir,m,w) -> {
                var source = input(opts,"input");
                m.put("input_sha256",source.sha256());
                m.put("n_tests",18395);
                m.put("alpha",.05);
                if (review) review(source,opts,dir,m,w);
                else collapse(source,opts,dir,m,w);
                source.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See cohort-burden --help.");
            return 2;
        }
    }

    private static String gene(CSVRecord row) throws IOException {
        String k = field(row,"gene");
        if (k.equals("NA") || k.indexOf('"')>=0 || k.chars().anyMatch(Character::isISOControl) || !k.equals(k.strip()))
            throw new IOException("Supply one nonmissing group identifier per row");
        return k;
    }

    private static BigDecimal decimal(String text, String label) throws IOException {
        try {
            BigDecimal x = new BigDecimal(text);
            if (!Double.isFinite(x.doubleValue()) || (x.signum()!=0 && x.doubleValue()==0))
                throw new NumberFormatException();
            return x;
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid numeric " + label);
        }
    }

    private static double probability(String text) throws IOException {
        BigDecimal v = decimal(text,"collapse_pvalue");
        if (v.signum()<0 || v.compareTo(BigDecimal.ONE)>0) throw new IOException("P value must be in [0,1]");
        return v.doubleValue();
    }

    private enum Flag {
        YES, NO, NA;
        static Flag of(boolean yes) { return yes ? YES : NO; }
        Flag or(Flag b) { return this==YES || b==YES ? YES : this==NA || b==NA ? NA : NO; }
        Flag except(Flag b) { return this==NO || b==YES ? NO : this==NA || b==NA ? NA : YES; }
    }

    private static Flag flag(CSVRecord row,String name) throws IOException {
        return switch (field(row,name).toUpperCase(Locale.ROOT)) {
            case "TRUE", "1", "YES" -> Flag.YES;
            case "FALSE", "0", "NO" -> Flag.NO;
            case "NA" -> Flag.NA;
            default -> throw new IOException("Check flag "+name);
        };
    }

    private static void review(Pin source, Map<String,String> opts, Path dir, Map<String,Object> m,
                               List<String> warnings) throws IOException {
        String policy = FollowupSupport.required(opts,"missing");
        if (!Set.of("published","unknown").contains(policy)) throw new IOException("Choose --missing published or unknown");
        Flag absent = policy.equals("published") ? Flag.NO : Flag.NA;
        var scores = new HashMap<String,Double>();
        boolean joined = opts.containsKey("p-values");
        if (joined) {
            var pin = input(opts,"p-values");
            try (var rows = open(pin.path(),"gene","collapse_pvalue")) {
                for (var r : rows)
                    if (scores.put(gene(r),probability(field(r,"collapse_pvalue")))!=null)
                        throw new IOException("Duplicate gene in --p-values");
            }
            pin.check();
            m.put("p_values_sha256",pin.sha256());
        }
        var seen = new HashSet<String>();
        var names = List.of("threshold_hit","collapse_hit","either","flagged","included","included_without_known");
        int[][] counts = new int[names.size()][Flag.values().length];
        int missing = 0, unresolved = 0;
        try (var rows = open(source.path(),"gene","min_score","ukbb_flag","pathogenic_flag","constraint_flag","known");
             var w = Files.newBufferedWriter(dir.resolve("decisions.tsv"))) {
            if (rows.getHeaderNames().contains("collapse_pvalue")==joined)
                throw new IOException("Supply one source of p values, either the input column or --p-values");
            w.write("gene\t"+String.join("\t",names)+"\n");
            for (var r : rows) {
                String key = gene(r);
                if (!seen.add(key)) throw new IOException("Repeated gene in review");
                String raw = field(r,"min_score");
                Flag single = raw.equals("NA") ? absent : Flag.of(decimal(raw,"min_score").compareTo(SCORE)<=0);
                Double p = joined ? scores.remove(key) : null;
                if (joined && p==null) throw new IOException("Missing matched p value for "+key);
                if (!joined && !field(r,"collapse_pvalue").equals("NA")) p = probability(field(r,"collapse_pvalue"));
                if (raw.equals("NA") || p==null) missing++;
                Flag burden = p==null ? absent : Flag.of(p<CUTOFF);
                Flag any = single.or(burden);
                Flag excluded = flag(r,"ukbb_flag").or(flag(r,"pathogenic_flag")).or(flag(r,"constraint_flag"));
                Flag include = any.except(excluded);
                Flag[] flags = {single,burden,any,excluded,include,include.except(flag(r,"known"))};
                if (include==Flag.NA) unresolved++;
                w.write(key);
                for (int i=0;i<flags.length;i++) {
                    counts[i][flags[i].ordinal()]++;
                    w.write("\t"+flags[i]);
                }
                w.write("\n");
            }
        }
        if (seen.isEmpty() || !scores.isEmpty()) throw new IOException("Check for empty review or unmatched p values");
        try (var w = Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
            w.write("criterion\tyes\tno\tunknown\n");
            for (int i=0;i<names.size();i++)
                w.write(names.get(i)+"\t"+counts[i][0]+"\t"+counts[i][1]+"\t"+counts[i][2]+"\n");
        }
        m.put("genes",seen.size());
        m.put("missing",policy);
        m.put("score_cutoff",SCORE.doubleValue());
        if (missing!=0) warnings.add(missing+" rows have unavailable numerical evidence. Review --missing "+policy+".");
        if (unresolved!=0) warnings.add("Check unresolved inputs for "+unresolved+" undetermined inclusion decisions.");
        warnings.add("Review exclusion flags before interpretation. Absence of a known label does not establish novelty.");
    }

    private record Summary(BigDecimal target, double mean) {}
    private record Histogram(long[] score, double[] probability, double[] cdf) {}
    private record Result(double p, int counts, double bound) {}

    // Represent reported nonpositive burdens by magnitudes in a common decimal
    // unit. Reaching the observed total is absorbing, including an exact tie.
    private static BigDecimal magnitude(CSVRecord row, String key) throws IOException {
        BigDecimal v = decimal(field(row,key),key);
        if (v.signum()>0) throw new IOException("Require nonpositive "+key+" for the lower tail");
        return v.negate().stripTrailingZeros();
    }

    private static long units(BigDecimal value, int scale) throws IOException {
        try { return value.scaleByPowerOfTen(scale).longValueExact(); }
        catch (ArithmeticException ex) {
            throw new IOException("The reported scores exceed the exact 64-bit decimal grid. Check their units and precision.");
        }
    }

    private static Histogram histogram(SortedMap<BigDecimal,Double> bins,int scale) throws IOException {
        int n = bins.size();
        long[] values = new long[n];
        double[] probs = new double[n], cdf = new double[n];
        double total = bins.values().stream().mapToDouble(Double::doubleValue).sum();
        if (!Double.isFinite(total)) throw new IOException("Rescale null weights to avoid overflow");
        int i = 0;
        double sum = 0;
        for (var b : bins.entrySet()) {
            values[i] = units(b.getKey(),scale);
            probs[i] = b.getValue()/total;
            double next = sum + probs[i];
            if (next<=sum || (i<n-1 && next>=1)) throw new IOException("Null weights exceed floating-point precision");
            cdf[i++] = next;
            sum = next;
        }
        cdf[n-1] = 1;
        return new Histogram(values,probs,cdf);
    }

    private interface Tail { double next(); }

    private static long advance(long current,long increment,long target) {
        return increment >= target-current ? target : current+increment;
    }

    private static Tail convolution(Histogram h,long target) {
        return new Tail() {
            Map<Long,Double> mass = Map.of(0L,1.0);
            public double next() {
                if ((long)mass.size()*h.score.length > 25_000_000L)
                    throw new IllegalArgumentException("Large exact convolution. Use --method simulate for dense supports");
                var next = new HashMap<Long,Double>();
                for (var e : mass.entrySet()) {
                    if (e.getKey()==target) {
                        next.merge(target,e.getValue(),Double::sum);
                        continue;
                    }
                    for (int j=0;j<h.score.length;j++) {
                        next.merge(advance(e.getKey(),h.score[j],target),e.getValue()*h.probability[j],Double::sum);
                        if (next.size()>1_000_000)
                            throw new IllegalArgumentException("Large exact support. Use --method simulate");
                    }
                }
                mass = next;
                return Math.min(1,mass.getOrDefault(target,0.0));
            }
        };
    }

    private static Tail sampling(Histogram h,long target,int draws,SplittableRandom rng) {
        return new Tail() {
            final long[] totals = new long[draws];
            public double next() {
                int hits = 0;
                for (int i=0;i<draws;i++) {
                    if (totals[i]<target) {
                        double u = rng.nextDouble();
                        int lo=0, hi=h.cdf.length-1;
                        while (lo<hi) {
                            int mid = (lo+hi)>>>1;
                            if (u<h.cdf[mid]) hi=mid;
                            else lo=mid+1;
                        }
                        totals[i] = advance(totals[i],h.score[lo],target);
                    }
                    if (totals[i]==target) hits++;
                }
                return (double)hits/draws;
            }
        };
    }

    // Start relative Poisson masses at the mode so exp(-mean) need not be
    // representable. Bound the remaining upper tail by a geometric series.
    private static Result mixture(double mean,Tail group,Tail pool) {
        if (mean==0) return new Result(0,0,0);
        int mode = (int)mean;
        double[] mass = new double[mode+1];
        mass[mode]=1;
        for (int n=mode;n>0;n--) mass[n-1]=mass[n]*n/mean;
        double z=mass[0], p=0, weight=mass[0];
        double bound;
        int n=0;
        do {
            n++;
            weight = n<=mode ? mass[n] : weight*(mean/n);
            z += weight;
            p += weight*group.next()*pool.next();
            bound = n<mode ? 1 : weight*(mean/(n+1))/(1-mean/(n+2))/z;
        } while (bound>1e-14);
        return new Result(Math.min(1,p/z),n,bound);
    }

    private static void collapse(Pin file,Map<String,String> opts,Path dir,Map<String,Object> m,
                                 List<String> warnings) throws IOException {
        String method = FollowupSupport.required(opts,"method");
        boolean simulate = method.equals("simulate");
        if (!simulate && (!method.equals("exact") || opts.containsKey("draws") || opts.containsKey("seed")))
            throw new IOException("Use exact or simulate. Only simulate accepts --draws and --seed");
        int draws = positive(opts.getOrDefault("draws","10000"),"draws");
        if (draws>10_000_000) throw new IOException("Use at most 10000000 draws per seed");
        long seed = Long.parseLong(opts.getOrDefault("seed","1"));
        var nulls = input(opts,"null");
        var genes = new TreeMap<String,Summary>();
        int scale = 0;
        try (var rows = open(file.path(),"gene","s_obs","n_exp")) {
            for (var r : rows) {
                String key = gene(r);
                BigDecimal score = magnitude(r,"s_obs");
                double mean = decimal(field(r,"n_exp"),"n_exp").doubleValue();
                if (mean<0 || mean>1_000_000) throw new IOException("Use a per-gene n_exp between 0 and 1000000");
                if (key.equals(BACKGROUND) || genes.put(key,new Summary(score,mean))!=null)
                    throw new IOException("Duplicate or reserved gene in cohort data");
                scale = Math.max(scale,score.scale());
            }
        }
        if (genes.isEmpty()) throw new IOException("No cohort data");
        var spectra = new HashMap<String,SortedMap<BigDecimal,Double>>();
        try (var rows = open(nulls.path(),"gene","score","weight")) {
            for (var r : rows) {
                String key = gene(r);
                if (!genes.containsKey(key) && !key.equals(BACKGROUND)) throw new IOException("Unmatched histogram "+key);
                var score = magnitude(r,"score");
                scale = Math.max(scale,score.scale());
                double weight = decimal(field(r,"weight"),"weight").doubleValue();
                if (weight<=0 || spectra.computeIfAbsent(key,k -> new TreeMap<>()).put(score,weight)!=null)
                    throw new IOException("Use one positive weight per distinct score per histogram");
            }
        }
        nulls.check();
        if (!spectra.containsKey(BACKGROUND) || !spectra.keySet().containsAll(genes.keySet()))
            throw new IOException("Include one histogram per gene and a BACKGROUND histogram");
        Histogram pool = histogram(spectra.get(BACKGROUND),scale);
        int zero = 0, borderline = 0;
        try (var w = Files.newBufferedWriter(dir.resolve("collapse.tsv"))) {
            w.write("gene\tcollapse_pvalue\tlast_count\tpoisson_tail_bound\tmethod\n");
            for (var e : genes.entrySet()) {
                String key = e.getKey();
                Summary g = e.getValue();
                long target = units(g.target,scale);
                Histogram group = histogram(spectra.get(key),scale);
                long state = seed;
                for (int i=0;i<key.length();i++) state = 0x100000001b3L*(state^key.charAt(i));
                var random = new SplittableRandom(state);
                Result r = target==0 ? new Result(1,0,0) : mixture(g.mean,
                        simulate ? sampling(group,target,draws,random.split()) : convolution(group,target),
                        simulate ? sampling(pool,target,draws,random.split()) : convolution(pool,target));
                if (r.p==0) zero++;
                if (Math.abs(r.p-CUTOFF)<=r.bound) borderline++;
                w.write(key+"\t"+r.p+"\t"+r.counts+"\t"+r.bound+"\t"+method+"\n");
            }
        }
        if (zero!=0) warnings.add(zero+" numerical zeros. Review null support, truncation and simulation resolution.");
        if (borderline!=0) warnings.add(borderline+" tests lie within the Poisson truncation bound of the cutoff.");
        if (simulate) {
            m.put("seed",seed);
            m.put("draws",draws);
            warnings.add("The Poisson bound excludes Monte Carlo error. Repeat with independent seeds or use exact on small supports.");
        }
        m.put("method",method);
        m.put("genes",genes.size());
        m.put("null_sha256",nulls.sha256());
        m.put("decimal_scale",scale);
    }
}

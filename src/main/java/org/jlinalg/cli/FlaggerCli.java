/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Flagger v0.1 statistical model for prepared human summary histograms. */
final class FlaggerCli {
    private FlaggerCli() {}

    private static final String HELP = """
            flagger fit --input histogram.tsv[.gz] [--start NUMBER] --out NEW
              Supply ordered coverage and frequency counts from bin 0, including empty bins.
              Uses the v0.1 mixture and convergence rule. Inspect warnings before using the fit.
            flagger regions --input tracks.tsv [--regions regions.tsv] --out NEW
              Summarize existing April 2022 HPRC assembly calls, export flagged rows and audit regions.
              Tracks require subject and bed. Regions require region, contig, start and end (half-open).
            flagger cohort --input people.tsv --excluded excluded.tsv --out NEW
              Check P235 human cohort totals and exact joins for recorded exclusions.
              A failed join leaves the verified remaining count unavailable.
            SKIP3 missing file. FAIL2 invalid table or degenerate fit. See WARNINGS.md,
            analysis-status.json and docs/literature/flagger.md. Summary tables only.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            Set<String> allowed = switch (op) {
                case "fit" -> Set.of("input","start","out");
                case "regions" -> Set.of("input","regions","out");
                case "cohort" -> Set.of("input","excluded","out");
                default -> throw new IllegalArgumentException("Choose fit, regions or cohort");
            };
            var opt = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("flagger",op,opt,out,err,(dir,m,warnings)->{
                var source = input(opt,"input");
                m.put("input_sha256",source.sha256());
                m.put("study","P235");
                var summary = new LinkedHashMap<String,Object>();
                if (op.equals("fit")) {
                    m.put("comparison_version","Flagger v0.1 fit_gmm");
                    Double start = opt.containsKey("start") ? number(opt.get("start"),"start") : null;
                    fit(source.path(),dir,start,summary,warnings);
                } else if (op.equals("regions")) {
                    FlaggerRegions.run(source.path(),opt,dir,m,summary,warnings);
                } else {
                    var excluded = input(opt,"excluded");
                    m.put("excluded_sha256",excluded.sha256());
                    cohort(source.path(),excluded.path(),dir,summary,warnings);
                    excluded.check();
                }
                try (var f = output(dir,"summary.tsv","metric","value")) {
                    for (var e : summary.entrySet()) f.printRecord(e.getKey(),e.getValue());
                }
                source.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See flagger --help.");
            return 2;
        }
    }

    private static void check(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static long[] histogram(Path path) throws IOException {
        var counts = new ArrayList<Long>();
        try (var in = new BufferedReader(FollowupSupport.textReader(path))) {
            int line = 0;
            for (String s; (s=in.readLine())!=null;) {
                line++;
                var terms = s.strip().split("\\s+");
                if (line==1 && Arrays.equals(terms,new String[]{"coverage","frequency"})) continue;
                check(terms.length==2 && terms[0].equals(Integer.toString(counts.size()))
                        && terms[1].matches("[0-9]+"),
                        "Expected consecutive bin " + counts.size() + " and a nonnegative integer at line " + line);
                counts.add(Long.parseLong(terms[1]));
            }
        }
        check(!counts.isEmpty(),"Supply a complete histogram beginning at zero");
        return counts.stream().mapToLong(Long::longValue).toArray();
    }

    // The historical estimator uses the last bin above the threshold after the first increase.
    private static double initialMean(long[] counts) {
        long peak = 0;
        for (int i=1;i<counts.length;i++) peak = Math.max(peak,counts[i]);
        boolean increased = false;
        int chosen = 0;
        for (int i=1;i<counts.length;i++) {
            increased |= counts[i] > counts[i-1];
            if (increased && counts[i] > 0.75*peak) chosen=i;
        }
        check(chosen>0,"No starting peak. Check bin order or supply a positive --start");
        return chosen;
    }

    // Components are indexed as duplicated (0), erroneous (1), haploid (2), then collapsed.
    private static double factor(int index) { return index==0 ? 0.5 : index-1; }

    private static Model seed(double mean, long[] counts, long total) {
        int max = counts.length-1;
        int copies = Math.max(1,(int)(max/mean));
        while (copies*mean - 3*Math.sqrt(copies*mean) < max) {
            check(copies < 2_000_000,"Too many components. Check --start and the histogram range");
            copies++;
        }
        check((copies+2L)*counts.length <= 2_000_000,"Histogram exceeds two million bin-component pairs");
        double[] w = new double[copies+2];
        Arrays.fill(w,1.0);
        int first = (int)(mean/4), second = (int)((mean/2+mean)/2);
        int j=2;
        for (int i=0;i<counts.length;i++) {
            if (i<first) w[1]+=counts[i];
            else if (i<second) w[0]+=counts[i];
            else {
                while (j<w.length-1 && i >= (int)((factor(j)+0.5)*mean)) j++;
                w[j]+=counts[i];
            }
        }
        // Upstream excludes the duplicated pseudocount from the denominator.
        for (int i=0;i<w.length;i++) w[i]/=(total+copies+1.0);
        return new Model(mean,mean,1,w);
    }

    private record Model(double mean, double variance, double rate, double[] weights) {
        // Store posterior probabilities by component, returning the unscaled fitted density.
        double[] evaluate(double[][] post) {
            double[] density = new double[post.length];
            double pmf = Math.exp(-rate);
            for (int i=0;i<post.length;i++) {
                if (i>0) pmf *= rate/i;
                double[] row = post[i];
                for (int c=0;c<weights.length;c++) {
                    double value = pmf;
                    if (c!=1) {
                        double f=factor(c), sigma=Math.sqrt(f*variance), z=(i-f*mean)/sigma;
                        value = Math.exp(-0.5*z*z)/(sigma*Math.sqrt(2*Math.PI));
                    }
                    row[c] = weights[c]*value;
                    density[i] += row[c];
                }
                check(Double.isFinite(density[i]),"Nonfinite density. Inspect the histogram and start value");
                if (density[i] > 0) {
                    for (int c=0;c<row.length;c++) row[c]/=density[i];
                }
            }
            return density;
        }

        Model update(long[] n,long total,double[][] post) {
            double[] next = new double[weights.length];
            double errors = 0, sumErrors = 0;
            // v0.1 fixes both Poisson estimates before visiting the eleventh bin.
            for (int i=0;i<Math.min(10,n.length);i++) {
                double mass = n[i]*post[i][1];
                errors += mass;
                sumErrors += mass*i;
            }
            next[1]=errors/total;
            double numer=0, denom=0;
            for (int c=0;c<weights.length;c++) {
                if (c==1) continue;
                double mass = 0;
                for (int i=0;i<n.length;i++) {
                    double m=n[i]*post[i][c];
                    numer+=m*i;
                    denom+=m*factor(c);
                    mass+=m;
                }
                next[c]=mass/total;
            }
            // The authors' estimator includes the half-mean component twice only in this update.
            for (int i=0;i<n.length;i++) {
                double m=n[i]*post[i][0];
                numer+=m*i;
                denom+=m*0.5;
            }
            double mu=numer/denom;
            check(Double.isFinite(mu) && mu>0,"No positive fitted mean. Inspect the histogram");
            double residual=0, observations=0;
            for (int i=0;i<n.length;i++) {
                for (int c=0;c<weights.length;c++) {
                    if (c==1) continue;
                    double m=n[i]*post[i][c], diff=i-factor(c)*mu;
                    residual+=m*diff*diff/factor(c);
                    observations+=m;
                }
            }
            double var=residual/observations;
            check(Double.isFinite(var) && var>0,"No positive fitted variance. Inspect the histogram");
            return new Model(mu,var,errors==0 ? 0 : sumErrors/errors,next);
        }

        private static boolean close(double oldValue, double newValue) {
            return newValue==0 || Math.abs(oldValue/newValue-1)<=1e-4;
        }

        boolean converged(Model next) {
            if (!close(mean,next.mean) || !close(variance/2,next.variance/2)
                    || Math.abs(Math.sqrt(variance/next.variance)-1)>1e-4 || !close(rate,next.rate))
                return false;
            for (int c=0;c<Math.min(weights.length,4);c++)
                if (!close(weights[c],next.weights[c])) return false;
            return true;
        }
    }

    private static void fit(Path input, Path dir, Double start, Map<String,Object> stats, List<String> warnings)
            throws IOException {
        if (start!=null) check(start>0,"Supply a positive starting mean");
        long[] n = histogram(input);
        long total = 0;
        int mode = 0;
        for (int i=0;i<n.length;i++) {
            total = Math.addExact(total,n[i]);
            if (n[i]>n[mode]) mode=i;
        }
        check(total<=9_007_199_254_740_991L,"Use frequencies with total below 2^53");
        stats.put("bins",n.length);
        stats.put("observations",total);
        try (var f = output(dir,"probabilities.tsv","coverage","frequency","fit","error","duplicated","haploid","collapsed")) {
            if (total==0) {
                stats.put("iterations",0);
                stats.put("converged","NA");
                for (int i=0;i<n.length;i++) f.printRecord(i,0,0,0,0,0,0);
                warnings.add("All frequencies are zero. The historical zero table is returned without a fit.");
                return;
            }
            double initial = start==null ? initialMean(n) : start;
            Model model = seed(initial,n,total);
            double[][] posterior = new double[n.length][model.weights.length];
            boolean converged = false;
            int iteration = 0;
            while (!converged && iteration<500) {
                iteration++;
                model.evaluate(posterior);
                var next = model.update(n,total,posterior);
                converged = model.converged(next);
                model = next;
            }
            if (!converged) warnings.add("The source limit of 500 iterations was reached. Treat this fit as unconverged.");
            stats.put("initial_mean",initial);
            stats.put("iterations",iteration);
            stats.put("converged",converged);
            stats.put("mean",model.mean);
            stats.put("variance",model.variance);
            stats.put("poisson_rate",model.rate);
            stats.put("weight_sum",Arrays.stream(model.weights).sum());
            try (var components = output(dir,"components.tsv","component","class","weight")) {
                for (int c=0;c<model.weights.length;c++)
                    components.printRecord(c-1,switch (c) {
                        case 0 -> "duplicated";
                        case 1 -> "error";
                        case 2 -> "haploid";
                        default -> "collapsed";
                    },model.weights[c]);
            }
            double[] density = model.evaluate(posterior);
            double scale = n[mode]/density[mode];
            check(Double.isFinite(scale),"No fitted mass at the observed mode. Check the histogram and start value");
            stats.put("scale_bin",mode);
            int empty=0;
            for (int i=0;i<n.length;i++) {
                double[] row=posterior[i];
                double fit=density[i]*scale;
                check(Double.isFinite(fit),"Fitted count overflow at bin " + i);
                if (density[i]==0) empty++;
                f.printRecord(i,n[i],fit,row[1],row[0],row[2],1-row[0]-row[1]-row[2]);
            }
            stats.put("zero_density_bins",empty);
            if (empty>0) warnings.add(empty + " bins have zero fitted density. Their collapsed residual of 1 is "
                    + "a calculation artifact. Exclude these bins from interpretation.");
        }
    }

    private static String key(CSVRecord r,String column) throws IOException {
        String s=field(r,column);
        check(s.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*") && !s.equals("NA"),
                "Supply a complete anonymous " + column + " at row " + r.getRecordNumber());
        return s;
    }

    private static void cohort(Path input, Path excluded, Path dir, Map<String,Object> stats, List<String> warnings)
            throws IOException {
        var subjects = new HashSet<String>();
        var groups = new TreeMap<String,Long>();
        try (var rows = open(input,"subject","cohort")) {
            for (var row : rows) {
                check(subjects.add(key(row,"subject")),"Duplicate subject in cohort");
                groups.merge(key(row,"cohort"),1L,Long::sum);
            }
        }
        check(!subjects.isEmpty(),"Supply one row per person");
        long total=subjects.size()*2L, removed=0, unresolved=0;
        var seen = new HashSet<String>();
        try (var rows=open(excluded,"subject","excluded");
             var audit=output(dir,"exclusions.tsv","subject","excluded","matched")) {
            for (var row : rows) {
                String id=key(row,"subject");
                check(seen.add(id),"Duplicate subject in exclusions");
                int count=positive(field(row,"excluded"),"excluded");
                check(count<=2,"Exclude one or two observations per person");
                boolean found=subjects.contains(id);
                removed+=count;
                if (!found) unresolved+=count;
                audit.printRecord(id,count,found);
            }
        }
        check(removed<=total,"Exclusion count exceeds the cohort total");
        stats.put("people",subjects.size());
        stats.put("observations",total);
        stats.put("reported_exclusions",removed);
        stats.put("unmatched_exclusions",unresolved);
        stats.put("reported_remaining",total-removed);
        stats.put("reported_fraction",(total-removed)/(double)total);
        stats.put("verified_remaining",unresolved==0 ? total-removed : "NA");
        if (unresolved>0)
            warnings.add("Unmatched exclusions. Inspect exclusions.tsv and resolve identifiers with the source. "
                    + "The verified remaining total is unavailable.");
        try (var f=output(dir,"cohorts.tsv","cohort","people","observations")) {
            for (var entry : groups.entrySet())
                f.printRecord(entry.getKey(),entry.getValue(),entry.getValue()*2);
        }
    }
}

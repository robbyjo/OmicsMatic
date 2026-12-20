/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static org.jlinalg.cli.ColocPriorMath.*;

/** Batch decision sensitivity on fixed, scalar-prior coloc summaries. No R expression evaluation. */
final class ColocPriorCli {
    private ColocPriorCli() {}

    static final String HELP="""

        coloc-signals sensitivity --summary TSV --mode sensitivity|p212|p219|recombine --out NEW
          --rule "H4 > 0.5"   Required for sensitivity and recombine. H0..H4, arithmetic, comparisons, & and |.
          --points 100        Log-spaced shared priors for sensitivity. Requires p1 <= p2.
          --grid TSV          Recombine only. Supply ordered p1, p2, p12 columns.
          --detail tsv|gzip|summary   Default tsv. --plot-row N draws the one-based comparison (default 1).
        Summary columns: comparison nsnps h0 h1 h2 h3 h4 p1 p2 p12. Append lead_r2 for p212.
        The native ABF summary.tsv also supplies priors. For signals.tsv and R nsnps PP.H0.abf ...
        PP.H4.abf summaries supply effective --p1, --p2 and --p12. Use literal tabs and full precision.
        p212 checks 100 shared priors with H4 >= 0.7. p219 changes all priors with H4 > 0.8.
        Read WARNINGS.md first. SOURCE_ONLY results contain invalid probabilities and are for audit only.
        SKIP3 restore inputs. FAIL2 check files, priors and rule. Retry in a fresh directory.
        See docs/literature/coloc-prior-diagnostics.md.
        """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            if (args.length==1 && Set.of("--help","-h").contains(args[0])) {
                out.print(HELP);
                return 0;
            }
            var options=FollowupSupport.options(args,Set.of("summary","mode","out","rule","grid",
                    "points","detail","plot-row","p1","p2","p12"));
            return VariantScoreAnalysis.execute("coloc-signals","sensitivity",options,out,err,
                    (dir,m,w)->analyze(options,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See coloc-signals sensitivity --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        String mode=opts.getOrDefault("mode","sensitivity"), detail=opts.getOrDefault("detail","tsv");
        boolean muscle=mode.equals("p212"), skin=mode.equals("p219"), custom=mode.equals("recombine");
        boolean source=muscle || mode.equals("sensitivity");
        if (!source && !skin && !custom) throw new IOException("Choose sensitivity, p212, p219 or recombine");
        if (!Set.of("tsv","gzip","summary").contains(detail)) throw new IOException("Choose tsv, gzip or summary");
        if (opts.containsKey("points") && !mode.equals("sensitivity")) throw new IOException("--points requires sensitivity");
        if (custom!=opts.containsKey("grid")) throw new IOException("Supply --grid only and always for recombine");
        if ((muscle || skin) && opts.containsKey("rule")) throw new IOException("Use the fixed paper rule or choose a general mode");
        String ruleText=muscle ? "H4 >= 0.7" : skin ? "H4 > 0.8" : FollowupSupport.required(opts,"rule");
        ColocPriorRule rule=ColocPriorRule.parse(ruleText);
        var file=AnalysisFileSupport.input(opts,"summary");
        var rows=ColocPriorInput.read(file.path(),opts);
        file.check();
        m.put("summary_sha256",file.sha256());
        List<Priors> grid=null;
        if (custom) {
            var table=AnalysisFileSupport.input(opts,"grid");
            grid=ColocPriorInput.grid(table.path());
            table.check();
            m.put("grid_sha256",table.sha256());
        } else if (skin) grid=p219();
        int steps=source ? FollowupSupport.integer(opts,"points",100,2,10000) : grid.size();
        int plot=FollowupSupport.integer(opts,"plot-row",1,1,rows.size());
        if ((long)steps*rows.size()>10_000_000) throw new IOException("Split into batches of at most ten million grid points");
        m.put("mode",mode);
        m.put("rule",ruleText);
        m.put("points",steps);
        m.put("comparisons",rows.size());
        m.put("plot_row",plot);
        m.put("calculation",source ? "coloc sensitivity prior.adjust" : "fixed evidence scalar combine.abf ratios");
        int flagged=0, invalid=0, zeros=0, baseline=0, rounded=0;
        try (var summary=Files.newBufferedWriter(dir.resolve("decisions.tsv"));
             var points=writer(dir,detail)) {
            summary.write("comparison\tnsnps\tp1\tp2\tp12\th4\tbase_pass\tlead_r2\tp212_call\tpoints\tsource_pass_count"
                    +"\tsource_pass_fraction\tvalid_points\tvalid_pass_count\tnegative_prior_points\tinvalid_posterior_points\tstatus\n");
            points.write("comparison\tpoint\tp1\tp2\tp12\tprior_h0\tprior_h1\tprior_h2\tprior_h3\tprior_h4"
                    +"\th0\th1\th2\th3\th4\tpass\tstatus\n");
            int index=0;
            for (var row:rows) {
                ++index;
                try {
                    if (muscle && (row.r2()==null || !row.original().equals(new Priors(1e-4,1e-4,1e-5))))
                        throw new IllegalArgumentException("p212 requires lead_r2 and the reconstructed 1e-4, 1e-4, 1e-5 baseline");
                    if (!muscle && row.r2()!=null) throw new IllegalArgumentException("lead_r2 is specific to p212");
                    if (Arrays.stream(row.pp()).anyMatch(h->h==0)) ++zeros;
                    var settings=source ? sensitivity(row.original(),steps) : grid;
                    if (source && (Math.pow(10,Math.log10(settings.get(0).p12()))<settings.get(0).p12()
                            || Math.pow(10,Math.log10(settings.get(steps-1).p12()))>settings.get(steps-1).p12())) ++rounded;
                    if (source && row.original().hypotheses(row.n())[0]<0) ++baseline;
                    var count=calculate(row,settings,rule,source,muscle,summary,detail.equals("summary") ? null : points,
                            index==plot ? dir.resolve("sensitivity.svg") : null,ruleText);
                    if (count.valid()<steps) ++flagged;
                    invalid+=count.invalidPost();
                } catch (IllegalArgumentException ex) {
                    throw new IOException("Comparison "+index+" ("+row.id()+"). "+ex.getMessage(),ex);
                }
            }
        }
        m.put("source_only_rows",flagged);
        m.put("negative_baseline_priors",baseline);
        m.put("invalid_posterior_points",invalid);
        if (flagged>0) w.add("SOURCE_ONLY. "+flagged+" comparisons contain invalid probabilities. "+baseline+
                " negative baseline H0 priors and "+invalid+" invalid posterior points. Preserve the source calculation for audit. "+
                "Do not interpret these fractions as valid evidence. Review locus size and priors, then refit if justified.");
        if (rounded>0) w.add("ENDPOINT ROUNDING. "+rounded+" rows use exact endpoint priors. The original R "+
                "logarithmic sequence may fall outside its bounds by roundoff and fail. Verify endpoint values.");
        if (zeros>0) w.add(zeros+" rows contain zero posteriors. Original evidence lost to rounding or underflow cannot be recovered.");
        if (muscle) w.add("P212 uses a reconstructed prior grid. The call also requires lead r-squared >= 0.5. "+
                "Agreement with reported sensitivity does not uniquely identify the authors' grid.");
        if (skin) w.add("P219 holds eQTL and mQTL marginals fixed. Check that trait 1 is expression. "+
                "The 75% choice was based on a comparison across pairs. No individual pair selects this value.");
        w.add("Review decisions.tsv and the selected comparison in sensitivity.svg. A pass fraction describes grid points, "+
                "not the probability of colocalization. Use complete scalar-prior summaries and keep signal membership fixed.");
    }

    private record Counts(int valid,int invalidPost) {}

    private static Counts calculate(ColocPriorInput.Row row,List<Priors> grid,ColocPriorRule rule,
            boolean source,boolean muscle,BufferedWriter summary,BufferedWriter points,Path plot,String ruleText)
            throws IOException {
        int n=grid.size(), valid=0, validPass=0, passCount=0, negative=0, bad=0;
        var base=row.original();
        boolean initial=rule.test(row.pp());
        double[] x=plot==null ? null : new double[n];
        double[][] pri=plot==null || !source ? null : new double[n][];
        double[][] pp=plot==null ? null : new double[n][];
        boolean[] passes=plot==null ? null : new boolean[n];
        double previous=0;
        for (int i=0;i<n;i++) {
            Priors p=grid.get(i);
            if (p.p12()<=previous) throw new IllegalArgumentException("Grid p12 must be strictly increasing");
            previous=p.p12();
            var val=evaluate(row,p,source,rule);
            if (val.pass()) ++passCount;
            if (source && val.prior()[0]<0) ++negative;
            if (val.status().equals("INVALID_POSTERIOR")) ++bad;
            if (val.status().equals("OK")) {
                ++valid;
                if (val.pass()) ++validPass;
            }
            if (points!=null) {
                points.write(row.id()+"\t"+(i+1)+"\t"+p.p1()+"\t"+p.p2()+"\t"+p.p12());
                if (source) for (double v:val.prior()) points.write("\t"+v);
                else points.write("\tNA\tNA\tNA\tNA\tNA");
                for (double v:val.posterior()) points.write("\t"+v);
                points.write("\t"+val.pass()+"\t"+val.status()+"\n");
            }
            if (plot!=null) {
                x[i]=p.p12();
                if (source) pri[i]=val.prior();
                pp[i]=val.posterior();
                passes[i]=val.pass();
            }
        }
        String call=muscle ? (initial && row.r2()>=.5 ? "Yes" : "No") : "NA";
        summary.write(row.id()+"\t"+row.n()+"\t"+base.p1()+"\t"+base.p2()+"\t"+base.p12()+"\t"+row.pp()[4]+"\t"
                +initial+"\t"+(muscle ? row.r2() : "NA")+"\t"+call+"\t"+n+"\t"+passCount+"\t"+(passCount/(double)n)
                +"\t"+valid+"\t"+validPass+"\t"+negative+"\t"+bad+"\t"+(valid==n ? "OK" : "SOURCE_ONLY")+"\n");
        if (plot!=null) ColocPriorPlot.write(plot,row.id(),ruleText,base.p12(),x,pri,pp,passes);
        return new Counts(valid,bad);
    }

    private static BufferedWriter writer(Path dir,String detail) throws IOException {
        if (detail.equals("summary")) return new BufferedWriter(Writer.nullWriter());
        if (detail.equals("tsv")) return Files.newBufferedWriter(dir.resolve("sensitivity.tsv"));
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(
                Files.newOutputStream(dir.resolve("sensitivity.tsv.gz"))),StandardCharsets.UTF_8));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.special.Erf;

/** Standalone Java diagnostics. No fitting, automatic exclusion or allele recoding. */
final class SusieRssDiagnostic {
    private SusieRssDiagnostic() {}

    static final String HELP = """
            susie-tools rss-diagnostic --variants TSV --ld MATRIX --sample-size N|not-provided --out NEW
              --operation diagnose (default) | estimate | regularize
              --ld-format tsv (default) | plink2 (signed .unphased.vcor1.bin and .bin.vars)
              --method null-mle (default) | null-partialmle | null-pseudomle
              --s NUMBER instead of --method for fixed-s diagnosis. --r-tol 1e-8
              --missing-z error (default) | zero to explicitly replace NA z with 0
              --alpha 0.05 --test-count NUMBER (default locus size) --max-iterations 1000
            Use ordered variant_id,z or variant_id,beta,standard_error and signed r on the same alleles.
            Estimate reports only s. Regularize writes one null-MLE-adjusted matrix and re-estimates s.
            Check WARNINGS.md and diagnostic.tsv. Flags require review and do not prove allele reversal.
            SKIP3 restore missing inputs. FAIL2 check inputs or numerical fit. Retry in a new directory.
            See docs/literature/susie-rss-diagnostics.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            String[] flags=Arrays.stream(args).filter(a -> !a.equals("--no-log") && !a.equals("--no-config"))
                    .toArray(String[]::new);
            if (flags.length==1 && Set.of("--help","-h").contains(flags[0])) {
                out.print(HELP);
                return 0;
            }
            var opts=FollowupSupport.options(flags, Set.of("variants","ld","ld-format","sample-size","out",
                    "operation","method","s","r-tol","missing-z","max-iterations","alpha","test-count"));
            return VariantScoreAnalysis.execute("susie-tools","rss-diagnostic",opts,out,err,
                    (dir,manifest,warnings)->diagnose(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See susie-tools rss-diagnostic --help.");
            return 2;
        }
    }

    private static void diagnose(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w)
            throws IOException {
        String mode=opts.getOrDefault("operation","diagnose");
        if (!Set.of("estimate","diagnose","regularize").contains(mode))
            throw new IOException("Choose --operation estimate, diagnose or regularize");
        boolean diagnostic=mode.equals("diagnose");
        boolean regularize=mode.equals("regularize");
        String size=FollowupSupport.required(opts,"sample-size");
        double n=size.equals("not-provided") ? Double.POSITIVE_INFINITY : FollowupSupport.number(opts,"sample-size",0);
        if (n<=1) throw new IOException("--sample-size must exceed 1");
        double tol=FollowupSupport.number(opts,"r-tol",1e-8);
        if (!(tol>0 && tol<1)) throw new IOException("Use 0 < --r-tol < 1");
        if (!diagnostic && !Collections.disjoint(opts.keySet(),Set.of("max-iterations","s","alpha","test-count")))
            throw new IOException("--s, --alpha, --test-count and --max-iterations require --operation diagnose");
        double fixed=FollowupSupport.number(opts,"s",0);
        if (fixed<0 || opts.containsKey("s") && opts.containsKey("method"))
            throw new IOException("Use nonnegative --s or --method separately");
        String method=opts.containsKey("s") ? "fixed" : opts.getOrDefault("method","null-mle");
        if (opts.containsKey("method") && !Set.of("null-mle","null-partialmle","null-pseudomle").contains(method))
            throw new IOException("Choose null-mle, null-partialmle or null-pseudomle");
        if (regularize && !method.equals("null-mle"))
            throw new IOException("One-pass regularization requires null-mle");
        int iterations=FollowupSupport.integer(opts,"max-iterations",1000,1,100000);
        double alpha=FollowupSupport.number(opts,"alpha",0.05);
        if (!(alpha>0 && alpha<1)) throw new IOException("Use 0 < --alpha < 1");
        var input=SusieRssInput.read(opts,m,w);
        int p=input.ids().size();
        int tests=FollowupSupport.integer(opts,"test-count",p,p,Integer.MAX_VALUE);
        if (alpha/tests==0) throw new IOException("Bonferroni threshold underflows. Check --alpha and --test-count");
        var fit=SusieRssMath.fit(input,n,tol,method,fixed,iterations,!diagnostic,w);
        m.put("algorithm","Java RSS diagnostics based on susieR 0.14.2");
        m.put("operation",mode);
        m.put("sample_size",size);
        m.put("method",method);
        m.put("variant_count",p);
        m.put("r_tol",tol);
        m.put("s",fit.s());
        String second="NA";
        if (regularize) {
            second=Double.toString(regularize(input,n,tol,fit.s(),dir,w));
            m.put("s_after_one_pass",Double.valueOf(second));
        }
        if (diagnostic) {
            m.put("s_used",fit.used());
            report(input,fit,alpha,tests,dir,m,w);
        }
        try (var file=Files.newBufferedWriter(dir.resolve("diagnostic.tsv"))) {
            file.write("method\tvariants\tsample_size\trank\tminimum_eigenvalue\ts\ts_used\ts_after_one_pass\n");
            row(file,method,p,size,fit.rank(),fit.smallest(),fit.s(),diagnostic ? fit.used() : "NA",second);
        }
        w.add("Verify genome build, ancestry, sample size, variant order and signed effect alleles. "+
                "These diagnostics do not fit a credible set or alter any summary statistics.");
    }

    private static double regularize(SusieRssInput input,double n,double tol,double s,Path dir,List<String> w)
            throws IOException {
        double[][] ld=input.ld();
        try (var file=Files.newBufferedWriter(dir.resolve("regularized.tsv"))) {
            file.write("variant_id\t"+String.join("\t",input.ids())+"\n");
            for (int i=0;i<ld.length;i++) {
                file.write(input.ids().get(i));
                for (int j=0;j<ld.length;j++) {
                    ld[i][j]=i==j ? 1 : (1-s)*ld[i][j];
                    file.write("\t"+ld[i][j]);
                }
                file.newLine();
            }
        }
        var check=new ArrayList<String>();
        var fit=SusieRssMath.fit(input,n,tol,"null-mle",0,0,true,check);
        for (String warning : check) w.add("After one pass. "+warning);
        if (fit.smallest() < -tol) throw new IOException("The regularized LD matrix is still indefinite. Check the panel");
        w.add("regularized.tsv applies (1-s)R + sI once to the submitted LD. "+
                "s_after_one_pass is a check only. Review the reference and do not apply a second correction.");
        return fit.s();
    }

    private static void report(SusieRssInput input,SusieRssMath.Fit fit,double alpha,int tests,
                               Path dir,Map<String,Object> m,List<String> w) throws IOException {
        int p=input.ids().size(), flips=0, outliers=0;
        boolean[] possible=new boolean[p], significant=new boolean[p];
        try (var file=Files.newBufferedWriter(dir.resolve("variants.tsv"))) {
            file.write("variant_id\tinput_z\tz\tcondmean\tcondvar\tz_std_diff\tlogLR\tpossible_switch"+
                    "\ttwo_sided_p\tbonferroni_p\tbonferroni_outlier\n");
            for (int i=0;i<p;i++) {
                possible[i]=fit.logLR()[i]>2 && Math.abs(fit.z()[i])>2;
                double raw=Erf.erfc(Math.abs(fit.residual()[i])/Math.sqrt(2));
                significant[i]=raw<alpha/tests;
                if (possible[i]) ++flips;
                if (significant[i]) ++outliers;
                row(file,input.ids().get(i),input.missing()[i] ? "NA" : input.z()[i],fit.z()[i],fit.mean()[i],
                        fit.variance()[i],fit.residual()[i],fit.logLR()[i],possible[i],raw,Math.min(1,tests*raw),significant[i]);
            }
        }
        var mixture=fit.mixture();
        try (var file=Files.newBufferedWriter(dir.resolve("mixture.tsv"))) {
            file.write("scale\tweight\n");
            for (int i=0;i<fit.grid().length;i++) row(file,fit.grid()[i],mixture.weights()[i]);
        }
        SusieRssPlot.write(dir.resolve("diagnostic.svg"),input.ids(),fit.z(),fit.mean(),possible,significant);
        m.put("alpha",alpha);
        m.put("test_count",tests);
        m.put("possible_switches",flips);
        m.put("bonferroni_outliers",outliers);
        m.put("mixture_iterations",mixture.iterations());
        m.put("mixture_likelihood_rank",mixture.likelihoodRank());
        m.put("mixture_dual_residual",mixture.residual());
        w.add("REVIEW. "+flips+" possible switches and "+outliers+" two-sided normal outliers at alpha="+
                alpha+" across "+tests+" tests. Inspect variants.tsv and diagnostic.svg. "+
                "The criteria differ. Confirm the testing family and original alleles before any exclusion or sign change.");
    }

    private static void row(BufferedWriter out,Object... values) throws IOException {
        for (int i=0;i<values.length;i++) {
            if (i>0) out.write('\t');
            out.write(values[i].toString());
        }
        out.newLine();
    }
}

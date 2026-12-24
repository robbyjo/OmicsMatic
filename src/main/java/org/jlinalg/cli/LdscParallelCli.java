/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.LdscParallel;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

final class LdscParallelCli {
    private LdscParallelCli() {}

    static final String HELP = """
        genomicsem-tools parallel --covariance S.tsv (--sampling V.tsv | --observed-only true) --out NEW
          [--profile current|p150] [--replicates 500] [--seed 1] [--percentile 0.95]
          [--diagonal true|false] [--rscript PATH [--fa true] [--timeout 3600]]
        Use matching labelled S,V or S_Stand,V_Stand from genomicsem-tools ldsc.
        V order is A:A A:B ... B:B ... including the diagonal. Use 2 to 24 traits.
        Native Java PCA and KMO. Diagonal mode adds a second, independent null run.
        P150 requires standardized matrices and defaults to 1000 draws and diagonal mode.
        To include the study's MINRES analysis add --fa true --rscript PATH.
        Rscript uses MASS for simulation and Matrix and psych for optional factor analyses.
        Check scree.svg, retention.tsv, source-counts.tsv, draws.tsv and WARNINGS.md.
        Missing requirements skip (3). Correct bad inputs (2). Retry in a new directory.
        See docs/literature/genomicsem-parallel.md for interpretation and study limits.

        """;

    record Plan(int r, int seed, double percentile, boolean diagonal, boolean fa, boolean p150) {}

    private static Plan plan(Map<String,String> opts) throws IOException {
        boolean p150=switch (opts.getOrDefault("profile","current")) {
            case "p150" -> true;
            case "current" -> false;
            default -> throw new IOException("Specify --profile current or p150");
        };
        boolean observed=FollowupSupport.bool(opts,"observed-only",false);
        if (observed==opts.containsKey("sampling"))
            throw new IOException("Supply --sampling or explicitly choose --observed-only true");
        if (observed && !Collections.disjoint(opts.keySet(),List.of("replicates","seed","percentile","diagonal")))
            throw new IOException("Omit simulation settings with --observed-only true");
        boolean fa=FollowupSupport.bool(opts,"fa",false);
        if (observed && !fa && opts.containsKey("rscript"))
            throw new IOException("Omit --rscript for observed PCA alone");
        if (!opts.containsKey("rscript") && opts.containsKey("timeout"))
            throw new IOException("Use --timeout only with --rscript");
        double percentile=FollowupSupport.number(opts,"percentile",.95);
        if (!(percentile>=0 && percentile<=1)) throw new IOException("Use a percentile fraction in [0,1]");
        int seed=FollowupSupport.integer(opts,"seed",1,-2147483647,2147483647);
        int r=observed ? 0 : FollowupSupport.integer(opts,"replicates",p150 ? 1000 : 500,1,100000);
        boolean diagonal=!observed && FollowupSupport.bool(opts,"diagonal",p150);
        return new Plan(r,seed,percentile,diagonal,fa,p150);
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.equals(args,new String[]{"--help"})) {
            out.print(HELP);
            return 0;
        }
        Map<String,String> opts;
        try {
            opts=FollowupSupport.options(args,Set.of("covariance","sampling","out","profile","seed",
                    "replicates","percentile","diagonal","fa","observed-only","rscript","timeout"));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See genomicsem-tools parallel --help.");
            return 2;
        }
        return execute("genomicsem-tools","parallel",opts,out,err,(dir,manifest,warnings)->{
            Plan p=plan(opts);
            var hashes=new LinkedHashMap<String,String>();
            var matrix=GeneticConditionalCli.read(path(opts,"covariance"),null,hashes);
            var labels=matrix.labels();
            var s=matrix.values();
            double[] observed=LdscParallel.values(s,p.p150);
            if (observed[s.length-1]<=0)
                warnings.add("Nonpositive eigenvalue in S. PCA retains it. Review trait correlations and LDSC QC.");
            double[][] v=null;
            if (p.r!=0) {
                v=GeneticConditionalCli.read(path(opts,"sampling"),GenomicsemData.pairs(labels),hashes).values();
                double min=LdscParallel.minimum(v,s.length,false);
                manifest.put("minimum_sampling_eigenvalue",min);
                if (p.diagonal) min=Math.min(min,LdscParallel.minimum(v,s.length,true));
                if (min<0) warnings.add("Small negative eigenvalues within MASS tolerance were truncated to zero only for sampling.");
                if (p.r<100) warnings.add("Few replications. Increase --replicates and check stability across seeds.");
                manifest.put("percentile",p.percentile);
                manifest.put("seed",p.seed);
                manifest.put("additional_diagonal_run",p.diagonal);
                warnings.add("Verify trait order and matching S and V scales. Inspect the rank thresholds and repeat across seeds before selecting a model.");
            } else warnings.add("Observed values only. Supply matched sampling covariance for null thresholds and retention counts.");
            if (p.fa && !opts.containsKey("rscript"))
                throw new Unavailable("For MINRES supply --rscript PATH with Matrix and psych, and MASS for simulation");
            if (p.fa && s.length<3) throw new IOException("Use at least three traits for one-factor MINRES");
            manifest.put("matrix_inputs_sha256",hashes);
            manifest.put("profile",p.p150 ? "p150" : "current");
            manifest.put("replicates",p.r);
            manifest.put("minres",p.fa);
            var draws=new LinkedHashMap<String,double[][]>();
            double[] factors=null;
            if (opts.containsKey("rscript")) {
                factors=LdscParallelR.calculate(dir,opts,manifest,warnings,s,v,p,draws);
                if (p.fa) warnings.add("FA uses nearPD with a unit diagonal and one-factor MINRES. Review the FA modes separately from PCA.");
            } else if (v!=null) {
                draws.putAll(LdscParallel.simulate(s,v,p.p150,p.seed,p.r,p.diagonal));
                warnings.add("Native draws use R-compatible normals. Eigenvector signs and bases can vary across LAPACK builds. For R draws supply --rscript PATH.");
            }
            if (p.p150 && !p.fa) warnings.add("PCA only. P150 reported FA. Supply --fa true --rscript PATH to include MINRES.");
            writeObserved(dir,labels,LdscParallel.kmo(s),observed,factors,warnings);
            if (v!=null) writeResults(dir,p,observed,factors,draws,warnings);
            for (var entry:hashes.entrySet())
                if (!entry.getValue().equals(FollowupSupport.hash(Path.of(entry.getKey()))))
                    throw new IOException("Input changed during analysis. Restore "+entry.getKey());
        });
    }

    private static Path path(Map<String,String> opts,String name) {
        return Path.of(FollowupSupport.required(opts,name)).toAbsolutePath().normalize();
    }

    private static void writeObserved(Path dir,List<String> labels,LdscParallel.Adequacy kmo,
                                      double[] observed,double[] factors,List<String> warnings) throws IOException {
        try (var obs=output(dir,"observed.tsv","rank","pca","fa");
             var msa=output(dir,"kmo.tsv","trait","msa","overall")) {
            boolean missing=false;
            for (int i=0;i<observed.length;i++) {
                obs.printRecord(i+1,observed[i],factors==null ? "NA" : factors[i]);
                double x=kmo.perTrait()[i];
                missing |= !Double.isFinite(x);
                msa.printRecord(labels.get(i),Double.isFinite(x) ? x : "NA",
                        Double.isFinite(kmo.overall()) ? kmo.overall() : "NA");
            }
            if (missing) warnings.add("KMO is undefined for a singular or indefinite matrix or a zero denominator. Check kmo.tsv.");
        }
    }

    private static void writeResults(Path dir,Plan p,double[] observed,double[] factors,
                                     Map<String,double[][]> samples,List<String> warnings) throws IOException {
        var plots=new ArrayList<LdscParallelPlot.Row>();
        try (var ranks=output(dir,"parallel.tsv","mode","rank","observed","threshold","difference","above","below");
             var summary=output(dir,"retention.tsv","mode","before_first_below","last_above");
             var counts=output(dir,"source-counts.tsv","mode","source_count","fa_fallback");
             var draws=output(dir,"draws.tsv","mode","replicate","rank","eigenvalue")) {
            for (var entry:samples.entrySet()) {
                String mode=entry.getKey();
                double[][] data=entry.getValue();
                boolean fa=mode.startsWith("FA_");
                double[] values=fa ? factors : observed;
                var result=LdscParallel.compare(values,data,p.percentile);
                plots.add(new LdscParallelPlot.Row(mode,values,result));
                for (int i=0;i<values.length;i++) {
                    double x=values[i],q=result.thresholds()[i];
                    ranks.printRecord(mode,i+1,x,q,x-q,x>q,x<q);
                }
                int first=result.beforeFirstBelow(),last=result.lastAbove();
                boolean fallback=fa && first<0;
                summary.printRecord(mode,first<0 ? "Inf" : first,last<0 ? "NA" : last);
                counts.printRecord(mode,first>=0 ? first : fallback ? "1" : "Inf",fallback);
                if (first<0) warnings.add(mode+" has no strict crossing. "+(fa ?
                        "The original FA code falls back to one. This is not an estimated count." :
                        "The original PCA count is Inf. Do not interpret it as a finite dimension."));
                if (first!=last || last<0)
                    warnings.add(mode+" has differing or undefined retention rules. Check ties and later crossings in parallel.tsv.");
                for (int r=0;r<data.length;r++) for (int k=0;k<values.length;k++)
                    draws.printRecord(mode,r+1,k+1,data[r][k]);
            }
        }
        LdscParallelPlot.write(dir,plots,p.percentile,p.r);
    }
}

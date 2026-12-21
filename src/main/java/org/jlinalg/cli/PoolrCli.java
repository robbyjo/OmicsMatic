/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Effective numbers of correlated tests and strict significance thresholds for GWAS. */
final class PoolrCli {
    private static final String HELP = """
            poolr meff (--matrix FILE | --traits FILE | --eigen FILE) --method METHOD
              [--release 1.1-1|1.2-0] [--gao FRACTION] [--chen POWER]
              [--missing fail|complete|pairwise] [--genome P] [--suggestive P] --out NEW
            poolr threshold --count N [--genome P] [--suggestive P] --out NEW
            poolr r049 --out NEW
              Optional for every command: --hits FILE [--p COLUMN] (default p).
              METHOD is nyholt, liji, gao, galwey, chen or all. Chen needs a matrix
              or traits and release 1.2-0. Default release 1.2-0. Use a TSV header,
              row labels for a matrix, sample IDs for traits, or a single eigenvalue
              column for a spectrum. GWAS defaults are 5e-8 and 1e-6. R049 compares
              the published 18-test rule with its printed rounded threshold.
              Read WARNINGS.md and docs/literature/poolr.md before interpreting results.
            """;

    private PoolrCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            var keys=new HashSet<>(Set.of("hits","p","out"));
            switch (op) {
                case "meff" -> keys.addAll(Set.of("matrix","traits","eigen","method","missing","release",
                        "gao","chen","genome","suggestive"));
                case "threshold" -> keys.addAll(Set.of("count","genome","suggestive"));
                case "r049" -> { }
                default -> throw new IllegalArgumentException("Unknown poolr operation "+op);
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("poolr",op,opts,out,err,
                    (dir,m,w)->analyze(op,opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See poolr --help.");
            return 2;
        }
    }

    private static double probability(String text,String key) throws IOException {
        double value=number(text,key);
        if (!(value>0 && value<=1)) throw new IOException("Use a probability in (0,1] for --"+key);
        return value;
    }

    private static void analyze(String op,Map<String,String> opts,Path dir,Map<String,Object> m,
                                List<String> warnings) throws Exception {
        if (opts.containsKey("p") && !opts.containsKey("hits")) throw new IOException("--p requires --hits");
        double genome=probability(opts.getOrDefault("genome","5e-8"),"genome");
        double suggestive=probability(opts.getOrDefault("suggestive","1e-6"),"suggestive");
        m.put("genome",genome);
        m.put("suggestive",suggestive);
        m.put("comparison","strict less than");
        List<PoolrEffective.Estimate> estimates=new ArrayList<>();
        PoolrInputs.Data input=null;
        double[] eigen=null;
        if (op.equals("meff")) {
            String version=opts.getOrDefault("release","1.2-0");
            if (!Set.of("1.1-1","1.2-0").contains(version))
                throw new IOException("Use --release 1.1-1 or 1.2-0");
            String selection=required(opts,"method");
            var methods=new ArrayList<>(List.of("nyholt","liji","gao","galwey"));
            if (version.equals("1.2-0") && !opts.containsKey("eigen")) methods.add("chen");
            if (!selection.equals("all")) {
                if (selection.equals("chen") && !methods.contains("chen"))
                    throw new IOException("Chen requires --release 1.2-0 and --matrix or --traits");
                if (!methods.contains(selection)) throw new IOException("Select nyholt, liji, gao, galwey, chen or all");
                methods.retainAll(List.of(selection));
            } else {
                warnings.add("Comparing estimators for sensitivity. Prespecify the method before using a cutoff."
                        +(methods.contains("chen")?"":" This input or release supports only the four eigenvalue methods."));
            }
            for (String name:List.of("gao","chen"))
                if (opts.containsKey(name) && !methods.contains(name))
                    throw new IOException("--"+name+" requires the corresponding estimator");
            input=PoolrInputs.read(opts,m,warnings);
            m.put("poolr_release",version);
            m.put("methods",methods);
            double[][] matrix=input.matrix();
            if (!selection.equals("chen")) {
                eigen=matrix==null ? input.eigenvalues() : PoolrEffective.spectrum(matrix);
                long negative=Arrays.stream(eigen).filter(v->v<0).count();
                m.put("negative_eigenvalues",negative);
                if (negative>0) warnings.add("Found "+negative+" negative eigenvalues. Inspect the matrix and missingness. "
                        +"No positive-definite repair was applied. Each method uses its own sign rule.");
            }
            for (String method:methods) {
                Double parameter=opts.containsKey(method)?number(opts.get(method),method):null;
                estimates.add(PoolrEffective.estimate(method,eigen,matrix,parameter,warnings));
            }
        } else if (op.equals("r049")) {
            warnings.add("R049 uses the reported count of 18. The paper enumerates 36 traits and describes a "
                    +"38-trait matrix. Obtain the original matrix, estimator and missing-data policy before "
                    +"claiming a recalculation. Compare the unrounded and printed cutoffs separately.");
            estimates.add(new PoolrEffective.Estimate("reported",18,18,null));
            m.put("paper","https://pmc.ncbi.nlm.nih.gov/articles/PMC13087407/");
        } else {
            int count=positive(required(opts,"count"),"count");
            estimates.add(new PoolrEffective.Estimate("supplied",count,count,null));
            warnings.add("Using a supplied test count. Verify it against the study design and correction method.");
        }

        var thresholds=new LinkedHashMap<String,Double>();
        for (var estimate:estimates) {
            double n=estimate.count();
            if (n<1 || genome/n==0) {
                warnings.add("No usable threshold for "+estimate.method()+". Review the spectrum and effective count.");
                continue;
            }
            if (input!=null && n>(input.matrix()==null?input.eigenvalues().length:input.matrix().length))
                warnings.add(estimate.method()+" exceeds the input dimension. Review negative eigenvalues and the estimator.");
            thresholds.put(estimate.method(),genome/n);
        }
        if (op.equals("r049")) thresholds.put("printed",2.8e-9);
        if (opts.containsKey("hits")) {
            if (thresholds.isEmpty()) throw new IOException("No valid study threshold. Check the effective count");
            PoolrHits.run(opts,dir,m,warnings,thresholds);
        }
        try (var out=output(dir,"effective-tests.tsv","method","parameter","raw_estimate","effective_tests",
                "genome","study_threshold","printed_threshold")) {
            for (var e:estimates) {
                Double p=thresholds.get(e.method());
                out.printRecord(e.method(),e.parameter()==null?"NA":e.parameter(),e.raw(),e.count(),
                        genome,p==null?"NA":p,op.equals("r049")?thresholds.get("printed"):"NA");
            }
        }
        if (eigen!=null) {
            try (var out=output(dir,"spectrum.tsv","index","eigenvalue")) {
                for (int i=0;i<eigen.length;i++) out.printRecord(i+1,eigen[i]);
            }
        }
        if (input!=null && input.observations()!=null) {
            var header=new ArrayList<>(input.names());
            String label="trait";
            while (header.contains(label)) label="_"+label;
            header.add(0,label);
            try (var r=output(dir,"correlations.tsv",header.toArray(String[]::new));
                 var n=output(dir,"observations.tsv",header.toArray(String[]::new))) {
                for (int i=0;i<input.names().size();i++) {
                    Object[] x=new Object[header.size()], k=new Object[header.size()];
                    x[0]=k[0]=input.names().get(i);
                    for (int j=1;j<header.size();j++) {
                        x[j]=input.matrix()[i][j-1];
                        k[j]=input.observations()[i][j-1];
                    }
                    r.printRecord(x);
                    n.printRecord(k);
                }
            }
        }
    }
}

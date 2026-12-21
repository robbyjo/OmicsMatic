/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Univariate GENESIS effect-size mixture. Separate from the relatedness package. */
final class GenesisM2Cli {
    private GenesisM2Cli() {}

    private static final String HELP = """
            genesis-m2 fit --stats FILE --reference FILE --markers M --out NEW [--filter true|false]
            genesis-m2 r051 --stats FILE --reference FILE --panel X --n-nonpar N --n-par N --out NEW
            genesis-m2 r051 --stats FILE --reference FILE --panel autosome --n-autosome N --out NEW
            For an explicitly labelled sensitivity run, replace regional counts with --sensitivity-n N.
            Optional for both modes: --max-iterations 3000 --save-snps true|false
            Supply TSV (optionally .gz), with SNP, Z, N for fit or SNP, CHR, BP, BETA, SE for r051.
            Supply the corresponding LD panel with SNP, CHR, BP, Nstar, LD.score.correct,
            TaggingSNPs, HM3. M is the panel denominator. Filtering defaults off except for r051.
            See docs/literature/genesism2.md for reference export, interpretation and limitations.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            var valid=new HashSet<>(Set.of("stats","reference","out","max-iterations","save-snps"));
            switch (op) {
                case "fit" -> valid.addAll(List.of("markers","filter"));
                case "r051" -> valid.addAll(List.of("panel","sensitivity-n","n-nonpar","n-par","n-autosome"));
                default -> throw new IllegalArgumentException("Choose fit or r051");
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),valid);
            return execute("genesis-m2",op,opts,out,err,(dir,m,w)->analyze(op,opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See genesis-m2 --help.");
            return 2;
        }
    }

    private static boolean flag(Map<String,String> opts,String name) {
        return switch (opts.getOrDefault(name,"false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IllegalArgumentException("Set --"+name+" to true or false");
        };
    }

    private static int count(Map<String,String> opts,String name) throws IOException {
        return positive(FollowupSupport.required(opts,name),"--"+name);
    }

    private static GenesisM2Input.Settings settings(String op,Map<String,String> opts,List<String> warnings)
            throws IOException {
        if (op.equals("fit"))
            return new GenesisM2Input.Settings("",flag(opts,"filter"),count(opts,"markers"),0,0,0,false);
        String panel=FollowupSupport.required(opts,"panel");
        if (!panel.equals("X") && !panel.equals("autosome"))
            throw new IOException("Choose --panel X or autosome");
        boolean x=panel.equals("X"), sensitivity=opts.containsKey("sensitivity-n");
        boolean hasX=opts.containsKey("n-nonpar") || opts.containsKey("n-par");
        boolean hasAuto=opts.containsKey("n-autosome");
        if (sensitivity && (hasX || hasAuto) || x && hasAuto || !x && hasX)
            throw new IOException("Use only the selected panel's regional counts or --sensitivity-n");
        int n=sensitivity ? count(opts,"sensitivity-n") : 0;
        if (sensitivity) warnings.add("SENSITIVITY ONLY. Used N="+n+" throughout "+panel+
                ". For replication, intersect trait inclusions with each regional sample file and rerun with regional counts.");
        return new GenesisM2Input.Settings(panel,true,x?38231:1070777,
                x ? (sensitivity?n:count(opts,"n-nonpar")) : 0,
                x ? (sensitivity?n:count(opts,"n-par")) : 0,
                x ? 0 : (sensitivity?n:count(opts,"n-autosome")),sensitivity);
    }

    private static void analyze(String op,Map<String,String> opts,Path dir,Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        var s=settings(op,opts,warnings);
        int limit=positive(opts.getOrDefault("max-iterations","3000"),"--max-iterations");
        boolean save=flag(opts,"save-snps");
        Pin stats=input(opts,"stats"), panel=input(opts,"reference");
        manifest.put("stats_sha256",stats.sha256());
        manifest.put("reference_sha256",panel.sha256());
        manifest.put("sensitivity",s.sensitivity());
        var d=GenesisM2Input.prepare(stats,panel,s,warnings);
        var r=GenesisM2.fit(d.z(),d.n(),d.ld(),d.nstar(),d.tags(),s.m(),limit,warnings);
        try (var t=output(dir,"estimates.tsv","M","K","pi","pi_se","sigma2","sigma2_se","a","a_se",
                "h2","h2_se","n_causal","n_causal_se","llk","ds","bic","c0","converged","iterations","aic")) {
            t.printRecord(s.m(),d.z().length,r.pi(),r.sePi(),r.sigma2(),r.seSigma2(),r.a(),r.seA(),
                    r.h2(),r.seH2(),r.causal(),r.seCausal(),r.llk(),r.ds(),r.bic(),r.c0(),r.converged(),
                    r.iterations(),r.aic());
        }
        try (var t=output(dir,"matrices.tsv","matrix","row","pi","sigma2","a")) {
            for (String name:List.of("information","J","covariance")) {
                var matrix=switch(name) {
                    case "information" -> r.information();
                    case "J" -> r.j();
                    default -> r.covariance();
                };
                for (int i=0;i<3;i++) t.printRecord(name,i+1,matrix[i][0],matrix[i][1],matrix[i][2]);
            }
        }
        try (var t=output(dir,"qc.tsv","panel","sensitivity","n_nonpar","n_par","n_autosome","filter",
                "n_cutoff","records","unmatched","low_n","outside_hm3","extreme","K","repeated_ids",
                "missing_tags","self_tags","start_pi","start_sigma2","start_a","max_iterations")) {
            t.printRecord(s.study()?s.panel():"custom",s.sensitivity(),s.x()?s.nonPar():"",s.x()?s.par():"",
                    s.autosome()>0?s.autosome():"",s.filter(),d.cutoff(),d.records(),d.unmatched(),d.lowN(),
                    d.outsideHm3(),d.extreme(),d.z().length,d.repeated(),d.missedTags(),d.selfTags(),
                    r.start()[0],r.start()[1],r.start()[2],limit);
        }
        if (save) Files.write(dir.resolve("snps.txt"),Arrays.asList(d.snps()));
        stats.check();
        panel.check();
    }
}

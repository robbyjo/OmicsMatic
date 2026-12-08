/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.xwas.LatentCausalVariable;

final class LcvCli {
    private LcvCli() {}
    static final String HELP="""
        lcv harmonize --trait1 GWAS.tsv[.gz] --trait2 GWAS.tsv[.gz] --ld LD.tsv[.gz] --out NEW
          GWAS: SNP A1 A2 Z (optional CHR and BP). LD: CHR BP SNP L2 (optional WEIGHT).
          Align trait 2 to trait 1, sort by CHR/BP, inspect decisions.tsv. Default drops A/T and C/G.
          --palindromic same-strand requires independently verified strand. --exclude-region CHR:START-END
          removes that inclusive interval in the supplied build. Use ancestry-matched data and LD.
        lcv fit --input ALIGNED.tsv[.gz] --out NEW [--blocks 100]
          Input must already be aligned and position-sorted: CHR BP SNP L2 Z1 Z2, optional WEIGHT.
          --trait-intercept estimated|fixed --cross-intercept estimated|fixed (defaults estimated)
          --n1 N --n2 N fix sampling variances to 1/N when trait intercepts are fixed (default N=1).
          --overlap-intercept X fixes sampling covariance when cross intercept is fixed (default 0).
          --sig-threshold X only filters intercept estimation (default 2147483647).
          Positive GCP means trait 1 toward trait 2. Check rho, h2 Z scores, and WARNINGS.md.
        """+LcvOriginal.HELP;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Set.of("-h","--help","help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];var rest=Arrays.copyOfRange(args,1,args.length);
        if(op.equals("original"))return LcvOriginal.run(rest,out,err);
        if(rest.length==1 && rest[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            var keys=switch(op) {
                case "fit" -> Set.of("input","out","blocks","trait-intercept","cross-intercept","n1","n2","overlap-intercept","sig-threshold");
                case "harmonize" -> Set.of("trait1","trait2","ld","out","palindromic","exclude-region");
                default -> throw new IllegalArgumentException("Unknown LCV command "+op);
            };
            var o=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("LCV",op,o,out,err,(dir,m,warnings)-> {
                if(op.equals("harmonize"))LcvHarmonize.run(o,dir,m,warnings);
                else fit(o,dir,m,warnings);
            });
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See lcv --help.");return 2;}
    }
    private static boolean estimated(Map<String,String> o,String name) {
        return switch(o.getOrDefault(name,"estimated")) {
            case "estimated" -> true; case "fixed" -> false;
            default -> throw new IllegalArgumentException("--"+name+" requires estimated or fixed");
        };
    }
    private static double number(Map<String,String> o,String key,double fallback) {
        return o.containsKey(key)?Double.parseDouble(o.get(key)):fallback;
    }
    private static void fit(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
        var settings=new LatentCausalVariable.Options(Integer.parseInt(o.getOrDefault("blocks","100")),
                estimated(o,"trait-intercept"),estimated(o,"cross-intercept"),number(o,"n1",1),number(o,"n2",1),
                number(o,"overlap-intercept",0),number(o,"sig-threshold",Integer.MAX_VALUE));
        var panel=LcvInput.read(SpageCli.input(o,"input",m));
        var result=LatentCausalVariable.fit(panel.ld,panel.first,panel.second,panel.weights,settings);
        try(var writer=VariantScoreAnalysis.output(dir,"result.tsv","zscore","p_gcp_zero","gcp","gcp_se","rho",
                "rho_se","p_gcp_plus1","p_gcp_minus1","h2_z1","h2_z2")) {
            writer.printRecord(result.zscore(),result.pGcpZero(),result.gcp(),result.gcpSe(),result.rho(),
                    result.rhoSe(),result.pPlusOne(),result.pMinusOne(),result.h2Z1(),result.h2Z2());
        }
        try(var writer=VariantScoreAnalysis.output(dir,"jackknife.tsv","block","first_omitted_row","last_omitted_row",
                "rho","cumulant31","cumulant13","scale1","scale2","intercept1","intercept2","intercept12")) {
            int block=0;
            for(var b:result.blocks())writer.printRecord(++block,b.firstOmitted()+1,b.endOmitted(),b.rho(),
                    b.cumulant31(),b.cumulant13(),b.scale1(),b.scale2(),b.intercept1(),b.intercept2(),b.intercept12());
        }
        try(var writer=VariantScoreAnalysis.output(dir,"posterior.tsv","gcp","statistic","likelihood","posterior_mass")) {
            for(var point:result.grid())writer.printRecord(point.gcp(),point.statistic(),point.likelihood(),point.posteriorMass());
        }
        m.put("retained_snps",panel.size);m.put("jackknife_blocks",settings.blocks());
        m.put("weights",panel.weights==null?"1/max(1,L2)":"supplied WEIGHT");
        warnings.addAll(result.warnings());
    }
}

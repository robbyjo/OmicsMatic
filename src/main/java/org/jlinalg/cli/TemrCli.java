/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class TemrCli {
    private TemrCli() {}
    static final String HELP="""
            temr fit --instruments FILE --populations TARGET[,TARGET...],AUXILIARY --convention paper|package-0.1.0 --out NEW
              [--rho FILE [--rho-decimals D]] [--pleiotropy test|none]
            Long TSV: snp population effect_allele other_allele beta_x se_x beta_y se_y.
            Each independent SNP needs a harmonized row in every population. The auxiliary population is last.
            A supplied square rho TSV must use the population labels in declared order. With no rho file, estimate it from the instrument ratios.
            paper uses the published ratio SE; package-0.1.0 uses the release's squared scale and its pleiotropy correction.
            temr fit-original --help          Original R function, optimizer, license/install requirements
            temr select-instruments --help    P177 instrument selection with target-specific LD
            See docs/literature/temr/NATIVE.md. Inspect WARNINGS.md before interpreting undefined estimates.
            """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];String[] tail=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("fit-original")) return TemrOriginal.run(op,tail,out,err);
        if (op.equals("select-instruments")) return TemrInstrumentCli.run(tail,out,err);
        if (!op.equals("fit")) {err.println("FAIL2. Choose temr fit, fit-original or select-instruments. See temr --help.");return 2;}
        if (tail.length==1 && Set.of("--help","-h","help").contains(tail[0])) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(tail,Set.of("instruments","populations","convention","rho","rho-decimals","pleiotropy","out"));
            return VariantScoreAnalysis.execute("temr",op,opts,out,err,(dir,meta,warnings)->analyze(dir,opts,meta,warnings));
        } catch (IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See temr --help.");return 2;}
    }
    private static Object number(double x) {return Double.isNaN(x) ? "NA" : x;}
    private static void analyze(Path dir,Map<String,String> opts,Map<String,Object> meta,List<String> warnings) throws Exception {
        String choice=FollowupSupport.required(opts,"convention");
        TemrModel.Convention convention=switch(choice) {
            case "paper" -> TemrModel.Convention.PAPER;
            case "package-0.1.0" -> TemrModel.Convention.PACKAGE;
            default -> throw new IOException("Choose --convention paper or package-0.1.0");
        };
        String pleio=opts.getOrDefault("pleiotropy","test");
        if (!Set.of("test","none").contains(pleio)) throw new IOException("Choose --pleiotropy test or none");
        Path input=Path.of(FollowupSupport.required(opts,"instruments"));
        Path corr=opts.containsKey("rho") ? Path.of(opts.get("rho")) : null;
        String digest=FollowupSupport.hash(input),rhoDigest=corr==null ? null : FollowupSupport.hash(corr);
        int digits=opts.containsKey("rho-decimals") ? FollowupSupport.integer(opts,"rho-decimals",9,0,15) : -1;
        var data=TemrData.read(input,FollowupSupport.required(opts,"populations"),corr,digits);
        var model=new TemrModel(data,convention,pleio.equals("test"));
        meta.put("instruments_sha256",digest);if (rhoDigest!=null) meta.put("rho_sha256",rhoDigest);
        meta.put("populations",data.populations());meta.put("instruments",data.snps().size());
        meta.put("convention",choice);meta.put("pleiotropy",pleio);meta.put("rho_source",corr==null ? "estimated" : "supplied");
        if (corr!=null) {
            meta.put("rho_min_eigenvalue",data.minRhoEigenvalue());
            if (digits>=0) {meta.put("rho_decimal_places",digits);meta.put("rho_rounding_spectral_bound",TemrData.roundingBound(data.populations().size(),digits));}
        }
        meta.put("fit","analytic conditional Gaussian mean; 1-df LR test of zero with nuisance estimates held fixed");
        try (var results=VariantScoreAnalysis.output(dir,"temr.tsv","population","beta","se","lr_chisq","signed_package_stat","p_value","log_p","status");
             var estimates=VariantScoreAnalysis.output(dir,"population-estimates.tsv","population","method","beta","se","statistic","p_value","selected_method");
             var ratios=VariantScoreAnalysis.output(dir,"ratios.tsv","snp","population","raw_wald_ratio","adjusted_ratio","delta_variance","covariance_scale");
             var correlations=VariantScoreAnalysis.output(dir,"correlations.tsv","population1","population2","rho","source");
             var moments=VariantScoreAnalysis.output(dir,"conditional.tsv","population","snp","adjusted_target_ratio","conditional_sd","auxiliary_rank")) {
            for (int j=0;j<data.populations().size();j++) {
                String name=data.populations().get(j);var m=model.populations[j];
                for (String method:List.of("IVW","Egger","Egger_intercept","Final")) {
                    var e=switch(method) {case "IVW" -> m.ivw();case "Egger" -> m.egger();case "Egger_intercept" -> m.intercept();
                        default -> switch(m.selected()) {case "EGGER" -> m.egger();case "IVW" -> m.ivw();default -> TemrModel.NA;};};
                    estimates.printRecord(name,method,number(e.beta()),number(e.se()),number(e.t()),number(e.p()),m.selected());
                }
                if (m.selected().equals("UNAVAILABLE")) warnings.add(name+" has no estimable Egger intercept test. Check exposure variation and residual degrees of freedom. Use --pleiotropy none only if the no-pleiotropy model was prespecified.");
                if (m.selected().equals("EGGER") && convention==TemrModel.Convention.PACKAGE)
                    warnings.add(name+" passed the release's Egger intercept test. Its adjusted ratio uses the fitted intercept for every SNP. Inspect ratios.tsv and compare the paper convention.");
                for (int a=0;a<data.populations().size();a++)
                    correlations.printRecord(name,data.populations().get(a),number(model.rho[j][a]),corr==null ? "estimated" : "supplied");
                for (int i=0;i<data.snps().size();i++) {
                    var row=data.rows()[i][j];var r=model.ratios[i][j];
                    ratios.printRecord(data.snps().get(i),name,number(row.y()/row.x()),number(r.value()),number(r.variance()),number(r.scale()));
                }
                if (j==model.fits.length) continue;
                var fit=model.fits[j];
                results.printRecord(name,number(fit.beta()),number(fit.se()),number(fit.lr()),number(-fit.lr()),number(fit.p()),number(fit.logP()),fit.status());
                if (fit.status().equals("OK") && fit.p()==0) warnings.add(name+" has a chi-square tail below double precision. Inspect log_p in temr.tsv before reporting the result.");
                if (!fit.status().equals("OK")) warnings.add(name+" has no regular conditional estimate ("+fit.status()+"). Inspect the instrument ratios, population regressions and correlation matrix. Restore a complete, identifiable model or supply a higher-precision independently estimated rho.");
                boolean truncated=false;
                for (int i=0;i<data.snps().size();i++) {
                    var c=model.contributions[j][i];
                    if (c==null) continue;
                    moments.printRecord(name,data.snps().get(i),number(c.adjusted()),number(c.sd()),c.rank());
                    if (c.rank()<model.populations.length-1) truncated=true;
                }
                if (truncated) warnings.add(name+" used reduced-rank auxiliary covariance under the package pseudoinverse convention. Inspect auxiliary_rank in conditional.tsv.");
            }
        }
        if (!digest.equals(FollowupSupport.hash(input)) || (corr!=null && !rhoDigest.equals(FollowupSupport.hash(corr))))
            throw new IOException("Input changed during TEMR analysis. Restore the original tables and retry.");
    }
}

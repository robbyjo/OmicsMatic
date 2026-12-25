/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.WilcoxLikelihood.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class WilcoxCli {
    private WilcoxCli() {}
    static final Set<String> OPTIONS=Set.of("input","mode","alpha","eta","rscript","timeout","out");
    static final String HELP="""
            burden-table likelihood --input counts.tsv[.gz] --out NEW
              [--mode single|full|marginal|fixed] [--alpha X --eta RATE] [--rscript PATH --timeout SEC]
              Columns: trait gene stratum n0 n1 n2 n3 c0 c1 c2 c3. Use F or M, one row per stratum.
              n counts everyone, c counts carriers. Order: controls without/with family history,
              then cases without/with family history. No family history data: use only slots 0 and 2.
              Supply the unselected gene universe for estimation. For a selected panel supply
              --alpha and --eta in single mode. Full and marginal modes refit both rates.
              Check WARNINGS.md. Restore missing files on SKIP3. Correct invalid data on FAIL2.
              See docs/literature/wilcox.md for assumptions, boundary behavior and R comparison.
            """;
    static final String[] HEADER={"trait","gene","stratum","n0","n1","n2","n3","c0","c1","c2","c3"};

    static void run(Map<String,String> opts,Path dir,Map<String,Object> meta,List<String> warnings) throws Exception {
        String mode=opts.getOrDefault("mode","single");
        boolean single=mode.equals("single"), given=opts.containsKey("alpha"), audit=opts.containsKey("rscript");
        if (!Set.of("single","full","marginal","fixed").contains(mode))
            throw new IOException("Choose --mode single, full, marginal or fixed");
        if (given!=opts.containsKey("eta") || given && (!single || audit))
            throw new IOException("Supply --alpha and --eta together for single-mode scoring without --rscript");
        if (!audit && opts.containsKey("timeout")) throw new IOException("Use --timeout with --rscript");
        Pin source=input(opts,"input");
        Pin runtime=audit ? input(opts,"rscript") : null;
        double alpha=FollowupSupport.number(opts,"alpha",0), eta=FollowupSupport.number(opts,"eta",2.4);
        if (!(alpha>=0 && alpha<=1 && eta>=.05 && eta<=50))
            throw new IOException("Use alpha in [0,1] and eta in [0.05,50]");
        Map<String,Map<String,Pair>> counts=read(source);
        if (!single && counts.size()!=2) throw new IOException("Supply exactly two traits for a joint fit");
        List<String> first=List.copyOf(counts.values().iterator().next().keySet());
        if (!single && counts.values().stream().anyMatch(m -> m.size()!=first.size() || !m.keySet().containsAll(first)))
            throw new IOException("Joint models require identical gene identifiers in both traits");
        meta.put("input_sha256",source.sha256());
        meta.put("mode",mode);
        meta.put("supplied_parameters",given);
        meta.put("traits",counts.size());
        meta.put("rate_bounds",List.of(.05,50.0));
        warnings.add(given ? "Supplied prior. Do not infer genome-wide totals from a selected panel."
                : "Estimated prior. Include all eligible genes. Do not estimate from selected hits.");
        var traits=new ArrayList<WilcoxFit>();
        var fits=new ArrayList<WilcoxFit.Single>();
        try (var table=output(dir,"single.tsv","trait","alpha","eta","logLik");
             var genes=output(dir,"genes.tsv","trait","gene","alpha","eta","logBF","posterior","Ebeta","ERR","lambda","percentFRR");
             var totals=output(dir,"summary.tsv","trait","genes","medianRR","lambda","percentFRR","prior")) {
            for (var entry:counts.entrySet()) {
                String name=entry.getKey();
                var model=new WilcoxFit(name,single ? List.copyOf(entry.getValue().keySet()) : first,entry.getValue());
                var fit=given ? model.evaluate(eta,alpha) : model.maximize();
                if (!single) { traits.add(model); fits.add(fit); }
                table.printRecord(name,fit.alpha(),fit.eta(),fit.logLik());
                if (!given && fit.alpha()==0)
                    warnings.add(name+" has zero estimated risk fraction. Eta 2.4 is an unidentified placeholder. Ignore conditional effects.");
                if (!given && (fit.alpha()==1 || boundary(fit.eta())))
                    warnings.add(name+" reached a parameter bound. Check the cohort and parameter sensitivity.");
                double lambda=1;
                int infinite=0;
                for (int i=0;i<model.models.length;i++) {
                    var m=model.models[i].moments(fit.eta());
                    double pp=posterior(fit.alpha(),m.logBF());
                    if (!Double.isFinite(m.rr())) infinite++;
                    double inc=fit.alpha()==0 ? 0 : pp*m.increment();
                    if (Double.isNaN(m.increment())) inc=Double.NaN;
                    genes.printRecord(name,model.genes.get(i),fit.alpha(),fit.eta(),m.logBF(),pp,
                            m.beta(),value(m.rr()),value(1+inc),value(percent(inc)));
                    lambda+=inc;
                }
                if (infinite>0) warnings.add(name+" has "+infinite+" divergent conditional mean risk estimates. NA means unavailable.");
                if (!Double.isFinite(lambda)) warnings.add(name+" has no finite complete FRR total. Check female counts and tail moments.");
                totals.printRecord(name,model.genes.size(),fit.alpha()==0 ? "NA" : Math.exp(Math.log(2)/fit.eta()),
                        value(lambda),value(percent(lambda-1)),given ? "supplied" : "estimated");
            }
        }
        if (!single) {
            var joint=WilcoxFit.joint(traits.get(0),traits.get(1),fits.get(0),fits.get(1),mode);
            writeJoint(dir,mode,first,joint,warnings);
        }
        if (audit) WilcoxOptim.run(runtime,counts,mode,dir,meta,positive(opts.getOrDefault("timeout","300"),"timeout"));
        source.check();
    }

    private static boolean boundary(double eta) { return eta<=.050001 || eta>=49.999; }
    private static Object value(double x) { return Double.isFinite(x) ? x : "NA"; }
    private static double percent(double increment) { return 100*Math.log1p(increment)/Math.log(2); }
    static double posterior(double alpha,double logBF) {
        if (alpha==0 || alpha==1) return alpha;
        double logit=Math.log(alpha)-Math.log1p(-alpha)+logBF;
        return logit>=0 ? 1/(1+Math.exp(-logit)) : Math.exp(logit)/(1+Math.exp(logit));
    }


    private static Map<String,Map<String,Pair>> read(Pin source) throws IOException {
        Map<String,Map<String,Pair>> traits=new LinkedHashMap<>();
        var format=org.apache.commons.csv.CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
                .setQuote(null).setIgnoreEmptyLines(false).get();
        try (var table=open(source.path(),format,HEADER)) {
            if (!table.getHeaderNames().equals(List.of(HEADER)))
                throw new IOException("Use exactly these TSV columns in order: "+String.join(" ",HEADER));
            for (var row:table) {
                String trait=field(row,"trait"), gene=field(row,"gene"), sex=field(row,"stratum");
                for (String key:List.of(trait,gene))
                    if (!key.equals(key.strip()) || key.contains("\"") || key.codePoints().anyMatch(Character::isISOControl))
                        throw new IOException("Use unpadded, unquoted identifiers at record "+row.getRecordNumber());
                if (!sex.equals("F") && !sex.equals("M")) throw new IOException("Expected stratum F or M for "+gene);
                int[] v=new int[8];
                for (int i=0;i<8;i++) {
                    String s=field(row,HEADER[i+3]);
                    if (!s.chars().allMatch(c -> c>='0' && c<='9'))
                        throw new IOException("Expected nonnegative integer "+HEADER[i+3]+" for "+gene);
                    v[i]=Integer.parseInt(s);
                }
                var c=new Counts(v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7]);
                var genes=traits.computeIfAbsent(trait,k -> new LinkedHashMap<>());
                var p=genes.getOrDefault(gene,new Pair(null,null));
                boolean f=sex.equals("F");
                if ((f ? p.female() : p.male())!=null)
                    throw new IOException("Duplicate stratum for "+trait+" "+gene+" "+sex);
                genes.put(gene,f ? new Pair(c,p.male()) : new Pair(p.female(),c));
            }
        }
        if (traits.isEmpty()) throw new IOException("Supply at least one gene");
        for (var entry:traits.entrySet()) {
            var list=entry.getValue().values();
            var p=list.iterator().next();
            for (var q:list)
                if ((p.female()==null)!=(q.female()==null) || (p.male()==null)!=(q.male()==null))
                    throw new IOException("Restore missing sex strata for "+entry.getKey());
        }
        return traits;
    }

    private static void writeJoint(Path dir,String mode,List<String> first,WilcoxFit.Joint joint,
                                   List<String> warnings) throws IOException {
        var r=joint.result();
        double[] pi=r.pi();
        try (var table=output(dir,"joint.tsv","fit","eta1","eta2","pi00","pi10","pi01","pi11","logLik",
                     "nullLogLik","statistic","p");
             var genes=output(dir,"posteriors.tsv","fit","gene","p00","p10","p01","p11","p1","p2");
             var assoc=output(dir,"association.tsv","fit","oddsRatio","p1Given2","p2Given1")) {
            table.printRecord(mode,joint.eta1(),joint.eta2(),pi[0],pi[1],pi[2],pi[3],
                    r.logLik(),r.nullLogLik(),r.statistic(),r.p());
            for (int i=0;i<first.size();i++) {
                double[] p=r.posterior()[i];
                genes.printRecord(mode,first.get(i),p[0],p[1],p[2],p[3],p[1]+p[3],p[2]+p[3]);
            }
            assoc.printRecord(mode,value(pi[3]*pi[0]/(pi[1]*pi[2])),
                    value(pi[3]/(pi[2]+pi[3])),value(pi[3]/(pi[1]+pi[3])));
        }
        warnings.add("Trait order follows single.tsv. Check independence of the trait samples before interpreting the joint model.");
        if (Arrays.stream(pi).anyMatch(x -> x<1e-8) || boundary(joint.eta1()) || boundary(joint.eta2()))
            warnings.add("Joint fit near a boundary. The nominal chi-square p-value may be unreliable. NA marks undefined ratios.");
    }
}

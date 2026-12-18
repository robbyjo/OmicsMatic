/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

/** Read the global refit, not one of the branch-site mixture components. */
final class HyPhyResult {
    private HyPhyResult() {}

    private static final String MODEL="MG94xREV with separate rates for branch sets";
    private static final String RATIO="non-synonymous/synonymous rate ratio for *test*";
    private static final String RATES="Rate Distributions";
    private static final String SRV="Synonymous site-to-site rates";

    private static void check(boolean ok,String what) throws IOException {
        if (!ok) throw new IOException("Expected BUSTED 3.1 all-branch output. Check "+what);
    }

    private static Map<?,?> object(Object value,String field) throws IOException {
        check(value instanceof Map<?,?>,field);
        return (Map<?,?>)value;
    }

    private static Map<?,?> child(Map<?,?> parent,String key) throws IOException {
        return object(parent.get(key),key);
    }

    private static BigDecimal number(Object value,String key) throws IOException {
        check(value instanceof BigDecimal,key);
        BigDecimal n=(BigDecimal)value;
        check(Double.isFinite(n.doubleValue()),key);
        return n;
    }

    private static int count(Map<?,?> obj,String key) throws IOException {
        int n=number(obj.get(key),key).intValueExact();
        check(n>0,key);
        return n;
    }

    private static void mixture(Map<?,?> rates,String label,String field) throws IOException {
        var dist=child(rates,label);
        check(dist.size()==3,label);
        double sum=0;
        for (int k=0;k<3;k++) {
            var category=child(dist,Integer.toString(k));
            check(number(category.get(field),field).signum()>=0,field);
            BigDecimal weight=number(category.get("proportion"),"proportion");
            check(weight.signum()>=0 && weight.compareTo(BigDecimal.ONE)<=0,"proportion");
            sum+=weight.doubleValue();
        }
        check(Math.abs(sum-1)<1e-7,label+" weights");
    }

    static Map<String,Long> write(Path json,Path stage,List<String> warnings,HyPhyInput.Prepared expected)
            throws IOException {
        var root=object(ScviRecipeJson.parse(Files.readString(json)),"root");
        var analysis=child(root,"analysis");
        check("3.1".equals(analysis.get("version")) && analysis.get("info") instanceof String info
                && info.startsWith("BUSTED (") && !analysis.containsKey("settings"),"analysis");
        var input=child(root,"input");
        int n=count(input,"number of sequences"), sites=count(input,"number of sites");
        check(n>=2 && count(input,"partition count")==1,"one partition with multiple sequences");
        if (expected!=null)
            check(n==expected.sequences() && sites==expected.codons(),"input dimensions");
        var tested=child(root,"tested");
        var branches=child(tested,"0");
        Object background=root.get("background");
        check((Boolean.FALSE.equals(background) || number(background,"background").signum()==0)
                && tested.size()==1 && branches.size()>=n && branches.values().stream().allMatch("test"::equals),
                "all branches in the test set");
        var fits=child(root,"fits");
        var mg=child(fits,MODEL);
        number(mg.get("Log Likelihood"),MODEL);
        var rate=child(mg,RATES);
        Object pairs=rate.get(RATIO);
        check(rate.size()==1 && pairs instanceof List<?> list && list.size()==1
                && list.get(0) instanceof List<?> pair && pair.size()==2,RATIO);
        var pair=(List<?>)((List<?>)pairs).get(0);
        BigDecimal omega=number(pair.get(0),RATIO);
        check(omega.signum()>=0 && number(pair.get(1),"weight").compareTo(BigDecimal.ONE)==0,RATIO);
        var full=child(fits,"Unconstrained model");
        number(full.get("Log Likelihood"),"Unconstrained model");
        var rates=child(full,RATES);
        check(rates.size()==2,"independent synonymous rate variation");
        mixture(rates,"Test","omega");
        mixture(rates,SRV,"rate");
        var test=child(root,"test results");
        var lrt=number(test.get("LRT"),"LRT");
        var p=number(test.get("p-value"),"p-value");
        check(lrt.signum()>=0 && p.signum()>=0 && p.compareTo(BigDecimal.ONE)<=0,"test statistics");
        if (fits.containsKey("Constrained model"))
            number(child(fits,"Constrained model").get("Log Likelihood"),"Constrained model");
        else {
            check(lrt.signum()==0 && p.compareTo(new BigDecimal("0.5"))==0,"missing constrained model");
            warnings.add("No constrained fit. BUSTED reports the zero-test result for this model.");
        }
        warnings.add("dN/dS is the global test-set MG94xREV full-codon refit. "
                +"The original family extraction script is unavailable. The LRT and p-value concern a separate hypothesis.");
        Files.writeString(stage.resolve("estimate.tsv"),
                "sequences\tcodons\tdnds\tresults_lt_0_5\tmethods_le_0_5\tlrt\tp_value\n"
                +n+"\t"+sites+"\t"+omega+"\t"+HyPhyScreen.flags(omega)+"\t"+lrt+"\t"+p+"\n",
                StandardOpenOption.CREATE_NEW);
        var totals=new LinkedHashMap<String,Long>();
        totals.put("sequences",(long)n);
        totals.put("codons",(long)sites);
        totals.put("tested_branches",(long)branches.size());
        if (expected!=null) {
            totals.put("ambiguous_codons",expected.ambiguousCodons());
            totals.put("gap_codons",expected.gapCodons());
        }
        return totals;
    }
}

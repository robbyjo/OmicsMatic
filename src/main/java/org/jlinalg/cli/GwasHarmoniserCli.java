/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class GwasHarmoniserCli {
    private GwasHarmoniserCli() {}
    static final String HELP = """
            gwas-sumstats-harmoniser consensus --sumstats FILE --reference VCF --out NEW [--threshold 0.99]
            gwas-sumstats-harmoniser harmonise --sumstats FILE --reference VCF --out NEW [--threshold 0.99]
              [--consensus-method full|two-stage] [--seed 1]
              [--palin-mode consensus|forward|reverse|drop|infer] [--af-field AF_NFE] [--infer-maf-threshold 0.42]
            gwas-sumstats-harmoniser original --help
            Use one cohort at a time. The GWAS-SSF TSV and VCF must share the same assembly, contigs,
            and one-based coordinates. For a genome-wide VCF supply a BGZF .vcf.gz with its .tbi index.
            Counts, per-row decisions, warnings and the run manifest are written to a fresh directory.
            harmonise also writes harmonised.tsv, including unresolved rows identified by hm_code.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("-h","--help","help").contains(args[0])) { out.print(HELP); return 0; }
        String op=args[0];
        String[] tail=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("original")) return GwasHarmoniserOriginal.run(tail,out,err);
        if (!Set.of("consensus","harmonise").contains(op)) { err.println("FAIL2. See gwas-sumstats-harmoniser --help."); return 2; }
        if (tail.length==1 && Set.of("-h","--help","help").contains(tail[0])) { out.print(HELP); return 0; }
        try {
            var opts=FollowupSupport.options(tail,Set.of("out","sumstats","reference","threshold","consensus-method","seed","palin-mode","af-field","infer-maf-threshold"));
            return VariantScoreAnalysis.execute("gwas-sumstats-harmoniser",op,opts,out,err,(dir,m,w)->{
                Path data=Path.of(FollowupSupport.required(opts,"sumstats"));
                Path ref=Path.of(FollowupSupport.required(opts,"reference"));
                var inputs=new LinkedHashMap<String,Path>();
                inputs.put("sumstats",data);
                inputs.put("reference",ref);
                Path tbi=Path.of(ref+".tbi");
                if (Files.isRegularFile(tbi)) inputs.put("tabix",tbi);
                for (var e:inputs.entrySet()) {
                    if (!Files.isRegularFile(e.getValue())) throw new VariantScoreAnalysis.Unavailable("Missing "+e.getKey()+" "+e.getValue());
                    m.put(e.getKey()+"_sha256",FollowupSupport.hash(e.getValue()));
                }
                var policy=new GwasHarmoniserPolicy(opts);
                try (var vcf=new GwasHarmoniserReference(ref,policy.afField)) {
                    new GwasHarmoniserTable(data,vcf,policy).run(dir,op.equals("harmonise"),m,w);
                }
                for (var e:inputs.entrySet()) if (!m.get(e.getKey()+"_sha256").equals(FollowupSupport.hash(e.getValue())))
                    throw new IOException("Input changed during analysis: "+e.getKey());
            });
        } catch (IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()+". See gwas-sumstats-harmoniser --help."); return 2; }
    }
}

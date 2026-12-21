/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;

final class DellyCli {
    static final String HELP = """
            delly somatic-filter --vcf INPUT --samples ROLES --out NEW [--svtype DEL|DUP|INV|TRA|INS]
                Native DELLY 0.7.6 somatic filter. ROLES has two columns: sample and tumor/control.
                Defaults: --svtype DEL --min-size 500 --max-size 500000000 --min-coverage 10
                --min-af 0.2 --max-control-af 0 --min-genotyped 0.75 --pass-only false
            delly p042-filter --vcf INPUT --tumor ID --normal ID --support-mode delly|dv|rv|sum --out NEW
                Choose one panel source: --panel-af-info TAG, --panel-file TSV (id, panel_af),
                or --panel-samples FILE (one joint-genotyped normal sample per line).
                Tests tumor reads >=2, matched normal reads <=1, INFO/MAPQ >=15, panel AF <=0.05.
                The paper does not specify how split and paired read support were combined.
            The two native filters write calls.vcf, evidence.tsv and summary.tsv. Input accepts VCF, VCF.gz or BCF2.2.
            """ + DellyTiles.HELP + DellyOriginal.HELP;

    private DellyCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args,1,args.length);
        if (op.equals("p042-tiles")) return DellyTiles.run(rest,out,err);
        if (Set.of("original-call","original-genotype","original-filter","original-merge").contains(op))
            return DellyOriginal.run(op,rest,out,err);
        try {
            Set<String> allowed = switch (op) {
                case "somatic-filter" -> Set.of("vcf","samples","out","svtype","min-size","max-size","min-coverage",
                        "min-af","max-control-af","min-genotyped","pass-only");
                case "p042-filter" -> Set.of("vcf","tumor","normal","support-mode","panel-af-info","panel-file","panel-samples","out");
                default -> throw new IllegalArgumentException("Unknown operation " + op);
            };
            Map<String,String> opt = FollowupSupport.options(rest, allowed);
            return VariantScoreAnalysis.execute("delly",op,opt,out,err,
                    (work,manifest,warnings) -> DellyVcf.filter(op,opt,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See delly --help.");
            return 2;
        }
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.Arrays;

final class MichiganImputationCli {
    private MichiganImputationCli() { }
    static final String HELP = """
            michigan-imputation prepare|submit-original --vcf FILE.vcf.gz --panel PANEL --build hg19|hg38 --out NEW
              Prepare a Michigan job locally. submit-original requires --send true to transmit.
              Supply your own authorized access and a supported panel for live submission.
              [--phasing eagle|beagle|no_phasing] [--population CODE] [--r2-filter MIN] [--token-env ENV]
            michigan-imputation fetch-original --job-id ID --file NAME --out NEW
              [--metadata JOB.json --result-file FILE | --token-env ENV] [--sha256 HEX]
              Retrieve one authorized result, or verify local job metadata and an archived result.
            michigan-imputation split-x --vcf X.vcf[.gz] --build hg19 --out NEW
            michigan-imputation join-x --par par.vcf[.gz] --nonpar nonpar.vcf[.gz] --build hg19 --out NEW
              Partition or reassemble sorted GRCh37 X by inclusive PAR boundaries. Keep sample order,
              chromosome labels and all fields intact. Joining requires identical headers.
            michigan-imputation filter-ukb-array --vcf FILE.vcf[.gz] --mac-source gt|ds --out NEW
              [--samples IDS.txt] [--quality-field R2]
              Subset the samples before counting minor alleles. P152 requires MAC > 5 and MACH r-squared > 0.3.
              Select hard allele counts or dosage sums explicitly. See filtered.vcf, sites.tsv and summary.tsv.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("result-qc"))
            return MichiganImputationNative.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            out.print(MichiganImputationNative.HELP);
            return 0;
        }
        String op=args[0];
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        try {
            if (op.equals("prepare") || op.equals("submit-original")) {
                var opts=FollowupSupport.options(rest,MichiganImputationOriginal.SUBMIT_OPTIONS);
                return MichiganImputationOriginal.submit(op.equals("submit-original"),opts,out,err);
            }
            if (op.equals("split-x") || op.equals("join-x")) {
                boolean join = op.equals("join-x");
                var opts = FollowupSupport.options(rest, join ? java.util.Set.of("par","nonpar","build","out")
                        : java.util.Set.of("vcf","build","out"));
                return VariantScoreAnalysis.execute("michigan-imputation", op, opts, out, err,
                        (dir,manifest,warnings) -> MichiganImputationX.run(opts,dir,manifest,warnings,join));
            }
            if (op.equals("filter-ukb-array")) {
                var opts=FollowupSupport.options(rest,MichiganImputationMac.OPTIONS);
                return VariantScoreAnalysis.execute("michigan-imputation",op,opts,out,err,
                        (dir,manifest,warnings) -> MichiganImputationMac.run(opts,dir,manifest,warnings));
            }
            if (!op.equals("fetch-original")) throw new IllegalArgumentException("Unknown operation " + op);
            var opts=FollowupSupport.options(rest,MichiganImputationOriginal.OPTIONS);
            return VariantScoreAnalysis.execute("michigan-imputation",op,opts,out,err,
                    (dir,manifest,warnings) -> MichiganImputationOriginal.run(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException | IOException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See michigan-imputation --help.");
            return 2;
        }
    }
}

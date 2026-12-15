/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.Arrays;

final class TopmedImputationCli {
    private TopmedImputationCli() {}

    private static final String HELP = """
            topmed-imputation prepare --vcf CHR.vcf.gz --panel topmed-r3 --build hg19|hg38 --population all|off --out NEW
              Builds a local request receipt. For multiple chromosomes supply --files FILELIST, one path per line.
            topmed-imputation submit-original --vcf CHR.vcf.gz --panel topmed-r3 --build hg19|hg38 --population all|off --out NEW
              Uploads your authorized BGZF VCF files to the NHLBI service using your token from TIS_TOKEN or --token-env NAME.
              Optional --mode imputation|qc_only --phasing eagle|no_phasing --r2-filter NUMBER --job-name NAME
              --aes-encryption true|false --meta true|false. Check the dashboard before retrying an uncertain submission.
            topmed-imputation fetch-original --job-id ID --file NAME --token-env NAME --out NEW
              Retrieve one result from your job. To import offline, replace --token-env with --metadata JOB.json --result-file FILE.
              Use --sha256 HEX to verify an independent expected digest.
            topmed-imputation concordance --vcf IMPUTED.vcf.gz --truth OBSERVED.vcf.gz --out NEW
              Compare shared samples and matched allele keys. Report measured dosage r2 and RMSE per site.
            topmed-imputation hardcall-p168 --vcf PREFILTERED.vcf[.gz] --out NEW
              Use site-filtered biallelic autosomes. Call DS in [0,.1], [.9,1.1] and [1.9,2].
              Keep samples with at most 10% missing. See samples.tsv and GT-only hardcalls.vcf.
            topmed-imputation audit --vcf RETURNED.vcf[.gz] --out NEW [--maf-source dosage|gt|info|info-af]
              Audit reported R2, allele frequencies, genotype and dosage missingness, and the study thresholds.
              Historical HRC and TOPMed release 2 analyses require version-matched archived outputs.
              Inspect analysis-status.json and WARNINGS.md for skipped or failed analyses.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var allowed = switch (op) {
                case "prepare", "submit-original" -> TopmedSubmission.OPTIONS;
                case "fetch-original" -> TopmedOriginal.OPTIONS;
                case "concordance" -> TopmedConcordance.OPTIONS;
                case "hardcall-p168" -> java.util.Set.of("vcf","out");
                case "audit" -> TopmedImputationAudit.OPTIONS;
                default -> throw new IOException("Unknown TOPMed operation " + op);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            if (op.equals("prepare") || op.equals("submit-original"))
                return TopmedSubmission.run(op.equals("submit-original"), opts, out, err);
            return VariantScoreAnalysis.execute("TOPMed-imputation", op, opts, out, err, (dir, manifest, warnings) -> {
                if (op.equals("hardcall-p168")) TopmedP168.run(opts, dir, manifest, warnings);
                else if (op.equals("audit")) TopmedImputationAudit.run(opts, dir, manifest, warnings);
                else if (op.equals("concordance")) TopmedConcordance.run(opts, dir, manifest, warnings);
                else TopmedOriginal.run(opts, dir, manifest, warnings);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See topmed-imputation --help.");
            return 2;
        }
    }
}

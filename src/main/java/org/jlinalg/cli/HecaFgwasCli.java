/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

/** Public HECA notebook steps and a parameterized statistical reconstruction. */
final class HecaFgwasCli {
    private HecaFgwasCli() {}
    static final String HELP = """
            HECA endometriosis GWAS (R004). Use a fresh output directory for every command.
            heca-fgwas prepare-gwas --input STUDY.tsv[.gz] --build GRCh38 --out NEW [--chunk-rows N]
              Notebook 2. Supply chromosome, base_pair_location, other_allele, effect_allele,
              beta, standard_error, effect_allele_frequency and p_value. Numeric coordinate
              sort. Preserve ties and the two hm_pos fields. No genome build conversion.
            heca-fgwas cis-evidence --input CORRECTED.tsv --tss SITES.tsv --build GRCh38
              --prior-variance W --decay-bp D --out NEW
              Supply the corrected table and unique feature, chrom, tss sites on autosomes.
              Use 1-based coordinates. The inclusive window extends 500000 bases each side.
              W is the positive log-odds effect prior variance. D is the positive exponential
              distance scale in bases. Choose both explicitly. No LD or MHC adjustment.
              Output regions.tsv and associations.tsv. See phm fit for a separate enrichment
              model with supplied expression. The original HECA wrapper is unavailable.
            heca-fgwas forest --input FOREST.tsv --out NEW
              Notebook 4. Supply reported intervals and FDR. Use the five-header legacy table
              or celltype, logOR, CI_lower95, CI_upper95, P.value and FDR. No FDR recalculation.
              Inspect forest.tsv, forest.svg and WARNINGS.md, especially for partial panels.
            SKIP3. Restore the missing input before retrying. FAIL2. Correct the reported
            option or data problem. No original HECA executable is required or invoked.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || args[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var allowed = switch (op) {
                case "prepare-gwas" -> Set.of("input", "out", "build", "chunk-rows");
                case "cis-evidence" -> Set.of("input", "out", "build", "tss", "prior-variance", "decay-bp");
                case "forest" -> Set.of("input", "out");
                default -> throw new IllegalArgumentException("Unknown HECA operation " + op);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("heca-fgwas", op, opts, out, err, (dir, manifest, warnings) -> {
                warnings.add("R004 study workflow only. The original local enrichment wrapper and complete "
                        + "analysis inputs are unavailable. Check the supplied inputs before interpreting results.");
                switch (op) {
                    case "prepare-gwas" -> HecaGwas.run(opts, dir, manifest, warnings);
                    case "cis-evidence" -> HecaCisEvidence.run(opts, dir, manifest, warnings);
                    case "forest" -> HecaForest.run(opts, dir, manifest, warnings);
                    default -> throw new IllegalArgumentException(op);
                }
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See heca-fgwas --help.");
            return 2;
        }
    }
}

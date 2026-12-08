/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class NumbatCli {
    static final String HELP="""
            numbat allele-bulk --input ALLELES.tsv[.gz] --out NEW [--min-depth 0] [--nu 1]
                Pool phased GT, AD and DP by site using CHROM, POS, snp_id, cM, REF, ALT and gene.
            numbat allele-hmm --input SITES.tsv[.gz] --out NEW [--theta 0.2] [--gamma 20]
                Infer phase probabilities and segment likelihoods from CHROM, POS, pAD, DP and p_s.
                Optional seg, snp_id, GT and site-specific theta. Sort positions within each segment.
            numbat allele-segment --input SITES.tsv[.gz] --out NEW [--theta 0.08] [--gamma 20] [--change 1e-5]
                Decode the five-state allele-only model. Outputs states per site and contiguous state runs.
            numbat joint-posterior --input LIKELIHOODS.tsv[.gz] --out NEW
                Combine seven genotype likelihoods with prior_loh, prior_amp, prior_del, prior_bamp and prior_bdel.
                Required cell, seg and l11/l20/l10/l21/l31/l22/l00 columns, or paired _x and _y likelihoods.
            numbat clone-posterior --clones TREE.tsv --expression EXPR.tsv --alleles ALLELES.tsv --out NEW
                Compute joint and modality-specific probabilities from clone, GT, compartment tree labels and
                cell, seg, cnv_state, Z_cnv, Z_n evidence. Use an empty GT for the normal genotype.
            numbat clone-composition --input COUNTS_OR_CELLS.tsv --out NEW
                Aggregate clone counts and fractions by embedding and cluster, using the adrenal study coding.
            numbat compare-calls --truth TRUTH.tsv --calls CALLS.tsv --out NEW [--gaps TSV|none] [--state all|nonneutral|STATE]
                Compare recalled and called genomic bases against matched truth using closed intervals.
            """+NumbatOriginal.HELP;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","-h","--help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("original")) return NumbatOriginal.run(op,rest,out,err);
        try {
            Set<String> keys=switch(op) {
                case "allele-bulk" -> Set.of("input","out","min-depth","nu");
                case "allele-hmm" -> Set.of("input","out","theta","gamma");
                case "allele-segment" -> Set.of("input","out","theta","gamma","change");
                case "joint-posterior","clone-composition" -> Set.of("input","out");
                case "clone-posterior" -> Set.of("clones","expression","alleles","out");
                case "compare-calls" -> Set.of("truth","calls","out","gaps","state");
                default -> throw new IllegalArgumentException("Unknown Numbat operation "+op);
            };
            var options=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("Numbat",op,options,out,err,(work,manifest,warnings)->{
                switch(op) {
                    case "allele-bulk" -> NumbatBulk.run(options,work,manifest,warnings);
                    case "allele-hmm","allele-segment" -> NumbatHmm.run(op,options,work,manifest,warnings);
                    case "joint-posterior" -> NumbatPosterior.run(options,work,manifest,warnings);
                    case "clone-posterior" -> NumbatClones.run(options,work,manifest,warnings);
                    case "clone-composition" -> NumbatComposition.run(options,work,manifest,warnings);
                    case "compare-calls" -> NumbatConcordance.run(options,work,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See numbat --help.");return 2;
        }
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Path;
import java.util.Map;

/** Actual packaged native contracts against complete original execution tables. */
public final class WhatsHapVariantProbe {
    private WhatsHapVariantProbe() { }
    public static void main(String[] args)throws Exception {
        if(args.length!=2)throw new IllegalArgumentException("Require complete original input and output VCF paths");
        var limits=new WhatsHapVariants.Limits(1000000000,2000000000,1000000,10000000,10000,1000000,100000,100000000,1000,1000,100000);
        var result=WhatsHapVariants.compareTrustedPhase(Path.of(args[0]),Path.of(args[1]),limits,()->{});
        var before=result.input();var after=result.output();
        System.out.println(NextflowJson.json(Map.of("status","PASS_COMPLETE_NATIVE_TRUSTED_PHASE_VARIANT_CONTRACT","samples",before.samples(),"variants",before.variants(),"genotype_calls",before.genotypeCalls(),"phased_heterozygotes",after.phasedHeterozygotes(),"phased_heterozygotes_without_PS",after.phasedHeterozygotesWithoutPS(),"unchanged_variant_identity_sha256",after.orderedVariantSha256(),"source_serialization_difference_rows",result.nonPhasingSerializationDifferenceRows(),"independent_phasing_or_biological_accuracy_proven",false)));
    }
}

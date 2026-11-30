/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Path;
import java.util.Map;

/** Actual packaged native contracts against complete original execution tables. */
public final class WhatsHapVariantProbe {
    private WhatsHapVariantProbe() { }
    public static void main(String[] args)throws Exception {
        if(args.length==3&&args[0].equals("--runtime-binding")) {
            var bound=WhatsHapRuntime.open(Path.of(args[1]),args[2],WhatsHapRuntime.Limits.defaults(),()->{});
            bound.verify(()->{});
            System.out.println(NextflowJson.json(Map.of("status","PASS_INDEPENDENT_COMPLETE_ORIGINAL_RUNTIME_PAYLOADS","edition",bound.edition(),"interpreter_alias_retained",bound.command("--version").get(0).equals(bound.python().toString()),"installed_entries",bound.venvTree().size(),"source_entries",bound.sourceTree().size(),"host_standard_library_and_loader_independently_sealed",false,"execution_adapter_admitted",false)));return;
        }
        if(args.length==4&&args[0].equals("--alignments")) {
            var limits=new WhatsHapAlignments.Limits(10000000,100000,100000,100000000,1000000000);
            var inspection=WhatsHapAlignments.inspect(Path.of(args[1]),Path.of(args[2]),null,null,limits,()->{});
            var result=WhatsHapAlignments.compareTagged(Path.of(args[1]),Path.of(args[3]),null,null,limits,false,()->{});
            System.out.println(NextflowJson.json(Map.of("status","PASS_COMPLETE_NATIVE_HAPLOTAG_PASSTHROUGH","records",result.records(),"mapped",result.mapped(),"unmodified_unmapped",result.unmodifiedUnmapped(),"primary_tagged",result.primaryTagged(),"reported_samples",inspection.reportedSamples(),"records_without_RG",inspection.recordsWithoutRG(),"records_without_SM",inspection.recordsWithoutSM(),"per_contig_mapped_index_populations_verified",inspection.completePerContigMappedIndexPopulationsVerified())));return;
        }
        if(args.length!=2)throw new IllegalArgumentException("Require complete original input and output VCF paths");
        var limits=new WhatsHapVariants.Limits(1000000000,2000000000,1000000,10000000,10000,1000000,100000,100000000,1000,1000,100000);
        var result=WhatsHapVariants.compareTrustedPhase(Path.of(args[0]),Path.of(args[1]),limits,()->{});
        var before=result.input();var after=result.output();
        System.out.println(NextflowJson.json(Map.of("status","PASS_COMPLETE_NATIVE_TRUSTED_PHASE_VARIANT_CONTRACT","samples",before.samples(),"variants",before.variants(),"genotype_calls",before.genotypeCalls(),"phased_heterozygotes",after.phasedHeterozygotes(),"phased_heterozygotes_without_PS",after.phasedHeterozygotesWithoutPS(),"unchanged_variant_identity_sha256",after.orderedVariantSha256(),"source_serialization_difference_rows",result.nonPhasingSerializationDifferenceRows(),"independent_phasing_or_biological_accuracy_proven",false)));
    }
}

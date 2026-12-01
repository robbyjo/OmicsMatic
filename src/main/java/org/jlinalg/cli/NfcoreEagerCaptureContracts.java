/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.jlinalg.workflow.NfcoreEagerCaptureVcf;
import static org.jlinalg.cli.NextflowFiles.*;

/** Recompute selected scientific contracts from the complete PRIVATE original engine bundle. */
final class NfcoreEagerCaptureContracts {
    private NfcoreEagerCaptureContracts(){ }
    static Map<String,Object> inspect(NfcoreEngineBundle.Verified engine,NfcoreEagerCaptureProfile.Limits limits)throws IOException {
        var files=new NfcoreScientificFiles(engine);var p=files.parameters();NfcoreEagerCaptureProfile.parameters(p);
        String workflow=files.alias("workflow");var source=NfcoreEagerCaptureProfile.sourceFiles();
        for(var entry:source.entrySet())if(!pin(files.inputMember(workflow+"/"+member(text(entry.getKey()))),1_000_000_000,()->{}).equals(fingerprint(entry.getValue(),1_000_000_000)))throw new IOException("Captured original eager2.4.4 source differs: "+entry.getKey());
        var program=files.inputMember(files.alias("gatk3_jar"));if(!pin(program,1_000_000_000,()->{}).equals(NfcoreEagerCaptureProfile.PROGRAM))throw new IOException("Captured exact private GATK3.8 provider differs");
        String designPath=text(p.get("input")),fastaPath=text(p.get("fasta"));
        if(!files.inputPath(designPath).equals(files.inputMember(files.alias("design")))||!files.inputPath(fastaPath).equals(files.inputMember(files.alias("fasta")))||!files.inputPath(text(p.get("clip_adapters_list"))).equals(files.inputMember(files.alias("adapters"))))throw new IOException("Original capture design/reference/adapters parameter aliases differ");
        var rows=NfcoreEagerCaptureProfile.design(utf8(bytes(files.inputPath(designPath),4_194_304)),limits.designRows());
        var cohort=new LinkedHashMap<String,NfcoreEagerCaptureVcf.Input>();
        for(var row:rows) {
            // Resolve every declared original FASTQ, including repeated library/lane rows, from captured bytes.
            for(String name:List.of("R1","R2"))if(!row.get(name).equals("NA"))files.inputPath(row.get(name));
            String id=row.get("Sample_Name");if(!cohort.containsKey(id))cohort.put(id,new NfcoreEagerCaptureVcf.Input(files.output("genotyping/"+id+".unifiedgenotyper.vcf.gz"),files.output("bcftools/stats/"+id+".vcf.stats")));
        }
        var audit=NfcoreEagerCaptureVcf.inspect(files.inputPath(fastaPath),cohort,limits.vcf());
        return document(audit,rows.size(),source.size());
    }
    static Map<String,Object> document(NfcoreEagerCaptureVcf.Result audit,int designRows,int sourceFiles) {
        var samples=new ArrayList<Map<String,Object>>();
        for(var sample:audit.samples()) {
            var row=new LinkedHashMap<String,Object>();row.put("id",sample.id());row.put("rows",sample.rows());row.put("snp_rows",sample.snpRows());row.put("no_alternate_rows",sample.noAlternateRows());row.put("multiallelic_rows",sample.multiallelicRows());row.put("no_call_rows",sample.noCallRows());row.put("missing_quality_rows",sample.missingQualityRows());row.put("missing_numeric_tokens",sample.missingNumericTokens());row.put("zero_ad_positive_depth_rows",sample.zeroAdPositiveDepthRows());row.put("genotypes",sample.genotypes());row.put("filters",sample.filters());row.put("original_bcftools_counts",sample.originalBcftoolsCounts());row.put("original_command_header",sample.originalCommandHeader());row.put("ordered_rows_sha256",sample.orderedRowsSha256());samples.add(row);
        }
        var result=new LinkedHashMap<String,Object>();result.put("status","PASS_ORIGINAL_CAPTURE_SELECTED_SOURCE_OUTPUT_CONTRACTS");result.put("complete_design_rows",designRows);result.put("original_source_files",sourceFiles);result.put("reference_bases",audit.referenceBases());result.put("reference_contigs",audit.referenceContigs());result.put("samples",samples);result.put("warnings",audit.warnings());result.put("independent_UG_likelihood_or_calling_equivalence",false);result.put("full_eager_workflow_admitted",false);result.put("author_recipe_reproduced",false);result.put("biological_result_admitted",false);result.put("new_tool_credit",0);return result;
    }
}

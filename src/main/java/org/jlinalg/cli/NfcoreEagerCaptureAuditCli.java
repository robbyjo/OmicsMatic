/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.workflow.NfcoreEagerCaptureVcf;
import static org.jlinalg.cli.NextflowFiles.*;

/** Native selected output contracts only; does not install, execute GATK, or admit an eager workflow. */
public final class NfcoreEagerCaptureAuditCli {
    private NfcoreEagerCaptureAuditCli() { }
    static final String ACTION="Read WARNINGS.md and FAILURE.json. This native component checks every declared sample's complete diploid SNP/all-reference EMIT_ALL_SITES VCF and original bcftools summary. It requires original GATK3.8-1 header declarations, a complete uncompressed reference FASTA and all declared original VCF/stats files. Missing files or unsupported profiles: SKIP3/exit3; skip dependent assessment and provide the exact permitted inputs. Invalid data, integrity, capacity or interruption: FAIL2/exit2; no completed component, diagnose before a NEW output. No rows, IDs, alleles, genotypes, missing calls, AD or DP are repaired or filtered. Original missing calls are not reference calls or biological absence; original AD=0 can coexist with DP>0. No program executes or installs, no independent likelihood/calling model is fitted, and no complete eager workflow, author recipe or biological result is admitted. Keep any licensed GATK program and complete original engine object trees private; this component needs neither.";
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    public static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;boolean created=false;
        try {
            if(args.length==1&&args[0].equals("--help")){out.println("java -cp omicsmatic.jar org.jlinalg.cli.NfcoreEagerCaptureAuditCli --request REQUEST.json --out NEW_DIRECTORY\n"+ACTION);return 0;}
            if(args.length!=4||!args[0].equals("--request")||!args[2].equals("--out"))throw new IOException("Require --request REQUEST.json --out NEW_DIRECTORY or --help");
            Path request=Path.of(args[1]).toAbsolutePath().normalize();owned=Path.of(args[3]).toAbsolutePath().normalize();directory(owned.getParent());Files.createDirectory(owned);created=true;
            Files.writeString(owned.resolve("WARNINGS.md"),"# Native EAGER capture warnings and required actions\n\n"+ACTION+"\n",StandardOpenOption.CREATE_NEW);
            var document=object(json(request,4_194_304));keys(document,"schema_version","reference","samples","maximum_file_bytes","limits");integer(document.get("schema_version"),1,1);
            long fileCap=integer(document.get("maximum_file_bytes"),1,Long.MAX_VALUE);var rawLimits=object(document.get("limits"));
            keys(rawLimits,"maximum_reference_bases","maximum_rows_per_sample","maximum_stats_lines","maximum_samples","maximum_line_characters","maximum_header_lines");
            var limits=new NfcoreEagerCaptureVcf.Limits(integer(rawLimits.get("maximum_reference_bases"),1,Long.MAX_VALUE),integer(rawLimits.get("maximum_rows_per_sample"),1,Long.MAX_VALUE),
                integer(rawLimits.get("maximum_stats_lines"),1,Long.MAX_VALUE),(int)integer(rawLimits.get("maximum_samples"),1,Integer.MAX_VALUE),
                (int)integer(rawLimits.get("maximum_line_characters"),128,16_777_216),(int)integer(rawLimits.get("maximum_header_lines"),1,Integer.MAX_VALUE));
            var inputs=new LinkedHashMap<String,NfcoreEagerCaptureVcf.Input>();var files=new LinkedHashSet<Path>();files.add(request);
            Path reference=path(document.get("reference"));files.add(reference);
            for(Object value:list(document.get("samples"))) {
                var sample=object(value);keys(sample,"id","vcf","original_bcftools_stats");String id=text(sample.get("id"));
                Path vcf=path(sample.get("vcf")),stats=path(sample.get("original_bcftools_stats"));
                if(inputs.putIfAbsent(id,new NfcoreEagerCaptureVcf.Input(vcf,stats))!=null)throw new IOException("Duplicate literal declared sample ID");files.add(vcf);files.add(stats);
            }
            var pins=new LinkedHashMap<Path,Pin>();
            for(Path file:files) {
                if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing original reference/VCF/stats input: "+file+"; dependent native assessment skipped");
                HicProIo.disjoint(file,owned);pins.put(file,pin(file,fileCap,()->{}));
            }
            var result=NfcoreEagerCaptureVcf.inspect(reference,inputs,limits);var rows=new ArrayList<Map<String,Object>>();
            for(var sample:result.samples()) {
                var row=new LinkedHashMap<String,Object>();row.put("id",sample.id());row.put("rows",sample.rows());row.put("snp_rows",sample.snpRows());row.put("no_alternate_rows",sample.noAlternateRows());
                row.put("multiallelic_rows",sample.multiallelicRows());row.put("no_call_rows",sample.noCallRows());row.put("missing_quality_rows",sample.missingQualityRows());row.put("missing_numeric_tokens",sample.missingNumericTokens());
                row.put("zero_ad_positive_depth_rows",sample.zeroAdPositiveDepthRows());row.put("genotypes",sample.genotypes());row.put("filters",sample.filters());
                row.put("original_bcftools_counts",sample.originalBcftoolsCounts());row.put("original_command_header",sample.originalCommandHeader());row.put("ordered_rows_sha256",sample.orderedRowsSha256());rows.add(row);
            }
            for(var entry:pins.entrySet())if(!pin(entry.getKey(),fileCap,()->{}).equals(entry.getValue()))throw new IOException("Original capture input changed during complete assessment: "+entry.getKey());
            var report=new LinkedHashMap<String,Object>();report.put("status","PASS_NATIVE_EAGER_CAPTURE_SELECTED_DATA_CONTRACTS");report.put("reference_bases",result.referenceBases());report.put("reference_contigs",result.referenceContigs());
            report.put("samples",rows);report.put("all_declared_rows_checked",true);report.put("all_reference_positions_checked_per_sample",true);report.put("warnings",result.warnings());
            var captured=new LinkedHashMap<String,Pin>();for(var entry:pins.entrySet())captured.put(entry.getKey().toString(),entry.getValue());report.put("original_input_pins",captured);
            report.put("original_runtime_executed",false);report.put("independent_UG_likelihood_or_calling_equivalence",false);report.put("full_eager_workflow_admitted",false);report.put("biological_result_admitted",false);report.put("new_tool_credit",0);
            writeJson(owned.resolve("audit.json"),report);Files.writeString(owned.resolve("WARNINGS.md"),"\n\n"+String.join("\n\n",result.warnings())+"\n",StandardOpenOption.APPEND);
            writeJson(owned.resolve("COMPONENT_COMPLETED.json"),Map.of("status","PASS_NATIVE_EAGER_CAPTURE_SELECTED_DATA_CONTRACTS","audit",pin(owned.resolve("audit.json"),67_108_864,()->{}),"full_eager_workflow_admitted",false,"biological_result_admitted",false,"new_tool_credit",0));
            out.println("Complete native capture contracts passed for "+rows.size()+" declared samples. See "+owned.resolve("WARNINGS.md"));return 0;
        }catch(Exception|LinkageError|OutOfMemoryError failure) {
            int code=failure instanceof NextflowProcess.Unavailable||failure instanceof NfcoreEagerCaptureVcf.UnsupportedProfileException?3:2;
            err.println((code==3?"SKIP3 ANALYSIS SKIPPED: ":"FAIL2 NO RESULT ADMITTED: ")+failure+"\nREQUIRED ACTION: "+ACTION);
            if(created)try{writeJson(owned.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","cause",failure.toString(),"required_action",ACTION));Files.writeString(owned.resolve("WARNINGS.md"),"\n\n"+failure+"\n",StandardOpenOption.APPEND);}catch(IOException extra){err.println("Could not retain failure diagnostics: "+extra);}
            return code;
        }
    }
    private static Path path(Object value)throws IOException {Path path=Path.of(text(value));if(!path.isAbsolute()||!path.normalize().equals(path))throw new IOException("Explicit absolute original input paths required");return path;}
}

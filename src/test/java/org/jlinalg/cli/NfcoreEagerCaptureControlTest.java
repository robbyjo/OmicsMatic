/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class NfcoreEagerCaptureControlTest {
    @TempDir Path temporary;
    Map<String,Object> mutable(Map<?,?> map)throws IOException {var result=new LinkedHashMap<String,Object>();for(var e:map.entrySet())result.put(text(e.getKey()),e.getValue());return result;}
    Path fixture(String name)throws Exception{return Path.of(getClass().getResource("/org/jlinalg/workflow/"+name).toURI());}
    Map<String,Object> original()throws Exception{return mutable(object(NextflowParameters.parse(Files.readString(fixture("eager-capture-control/original-params.json")),4_194_304,100000)));}
    Map<String,Object> symbolic()throws Exception {var p=original();for(var e:Map.of("input","design","fasta","fasta","clip_adapters_list","adapters","custom_config_base","external_configs").entrySet())p.put(e.getKey(),Map.of("$input",e.getValue()));p.put("outdir",Map.of("$output",""));return p;}
    Map<String,Object> limits(){return new LinkedHashMap<>(Map.of("maximum_reference_bases",1000000,"maximum_rows_per_sample",1000000,"maximum_stats_lines",1000000,"maximum_samples",100,"maximum_line_characters",1000000,"maximum_header_lines",10000,"maximum_design_rows",10000));}
    Map<String,Object> provider(){return new LinkedHashMap<>(Map.of("literal_version","3.8-1-0-gf15c1c3ef","usage","academic-noncommercial-research-only","redistribution",false,"default_usage_reporting_disclosed_and_accepted",true,"jar_pin",Map.of("bytes",NfcoreEagerCaptureProfile.PROGRAM.bytes(),"sha256",NfcoreEagerCaptureProfile.PROGRAM.sha256())));}
    Map<String,Object> requestDocument(){var d=new LinkedHashMap<String,Object>();d.put("schema_version",1);for(String key:List.of("engine_recipe","image_set","private_provider","container_home","nextflow_home","setup_report"))d.put(key,temporary.resolve(key).toString());d.put("executor_cpus",4);d.put("executor_memory_bytes",17179869184L);d.put("accepted_academic_noncommercial_terms",true);d.put("audit_limits",limits());return d;}
    Path jsonFile(Object value)throws IOException {Path path=temporary.resolve(UUID.randomUUID()+".json");writeJson(path,value);return path;}
    NfcoreEagerCaptureControlCli.Request request()throws IOException{return NfcoreEagerCaptureControlCli.request(jsonFile(requestDocument()));}
    Map<String,Object> recipeDocument()throws Exception {
        Path material=temporary.resolve("material");var resources=new LinkedHashMap<String,Object>();for(String name:List.of("bundle","design","fasta","adapters","external_configs","gatk3_jar","gatk3_bin"))resources.put(name,Map.of("path",name.equals("bundle")?material.toString():material.resolve(name).toString()));
        var d=new LinkedHashMap<String,Object>();d.put("schema_version",1);d.put("engine_profile",NfcoreEagerCaptureProfile.ENGINE);d.put("workflow",Map.of("path",material.resolve("workflow").toString(),"entrypoint","main.nf","configs",List.of("nextflow.config","runtime/host.config"),"profiles",List.of("singularity")));d.put("resources",resources);d.put("parameters",symbolic());d.put("required_tools",List.of(Map.of("name","singularity","path",temporary.resolve("container_home/bin/singularity").toString())));d.put("outputs",NfcoreEagerCaptureProfile.OUTPUTS.stream().map(p->Map.of("path",p,"kind","directory","allow_empty",false)).toList());d.put("require_tasks",true);d.put("limits",Map.of());return d;
    }
    void recipeCheck(Map<?,?> document)throws Exception{NfcoreEagerCaptureControlCli.validateRecipe(NextflowRecipe.read(jsonFile(document)),request());}

    @Test void completeSavedOriginalParametersAndTheirByteIdentityAreRetained()throws Exception {
        var path=fixture("eager-capture-control/original-params.json");var source=object(json(fixture("eager-capture-control/SOURCE.json"),100000));assertEquals(pin(path,100000,()->{}),fingerprint(source.get("pin"),100000));
        NfcoreEagerCaptureProfile.parameters(original());assertEquals(24,original().size());
    }
    @Test void everySelectedRequiredBranchCannotBeDisabled()throws Exception {
        for(String name:List.of("run_post_ar_trimming","preserve5p","run_bam_filtering","run_trim_bam","run_genotyping")){var p=original();p.put(name,false);assertThrows(IOException.class,()->NfcoreEagerCaptureProfile.parameters(p),name);}
    }
    @Test void selectedTrimmingMappingAndGenotypingSettingsCannotDrift()throws Exception {
        for(var e:Map.of("post_ar_trim_front",2,"post_ar_trim_tail",2,"bam_filter_minreadlength",29,"clip_min_read_quality",29,"bwaalnl",31,"bam_mapping_quality_threshold",36,"bwaalnn",0.10001,"genotyping_tool","hc","genotyping_source","trimmed","gatk_ug_out_mode","EMIT_VARIANTS_ONLY").entrySet()){var p=original();p.put(e.getKey(),e.getValue());assertThrows(IOException.class,()->NfcoreEagerCaptureProfile.parameters(p),e.getKey());}
    }
    @Test void extraScientificOptionsAndOmittedParametersDoNotSilentlySelectAnotherProfile()throws Exception {
        for(String key:List.of("skip_fastqc","mapper","gatk_ploidy","genotyping_source")){var p=original();if(key.equals("genotyping_source"))p.remove(key);else p.put(key,true);assertThrows(NextflowProcess.Unavailable.class,()->NfcoreEagerCaptureProfile.parameters(p));}
    }
    @Test void completeSymbolicRecipeCanBeValidatedWithoutExecutingOrReadingAnyRuntime()throws Exception {recipeCheck(recipeDocument());}
    @Test void missingOrEscapingResourceAliasesCannotChangeCapturedData()throws Exception {
        for(String name:List.of("design","fasta","gatk3_jar","gatk3_bin")){var d=recipeDocument();var resources=mutable(object(d.get("resources")));resources.remove(name);d.put("resources",resources);assertThrows(IOException.class,()->recipeCheck(d));}
        var d=recipeDocument();var resources=mutable(object(d.get("resources")));resources.put("fasta",Map.of("path",temporary.resolve("outside.fa").toString()));d.put("resources",resources);assertThrows(IOException.class,()->recipeCheck(d));
    }
    @Test void symbolicInputsAndOwnedPublicationCannotBeRebound()throws Exception {
        for(String name:List.of("input","fasta","clip_adapters_list","custom_config_base","outdir")){var d=recipeDocument();var p=mutable(object(d.get("parameters")));p.put(name,Map.of("$input","bundle"));d.put("parameters",p);assertThrows(IOException.class,()->recipeCheck(d),name);}
    }
    @Test void everyRequiredOriginalOutputFamilyMustRemainNonemptyAndDeclared()throws Exception {
        for(String name:NfcoreEagerCaptureProfile.OUTPUTS){var d=recipeDocument();var outputs=new ArrayList<>(list(d.get("outputs")));outputs.removeIf(v->{try{return name.equals(object(v).get("path"));}catch(IOException e){throw new UncheckedIOException(e);}});d.put("outputs",outputs);assertThrows(IOException.class,()->recipeCheck(d),name);}
        var d=recipeDocument();var outputs=new ArrayList<Object>(list(d.get("outputs")));outputs.set(0,Map.of("path","fastqc","kind","directory","allow_empty",true));d.put("outputs",outputs);assertThrows(IOException.class,()->recipeCheck(d));
    }
    @Test void engineEditionAndTaskCpuCannotBeSubstituted()throws Exception {
        var d=recipeDocument();d.put("engine_profile","linux-x86_64-nextflow-22.10.6");assertThrows(NextflowProcess.Unavailable.class,()->recipeCheck(d));
        var d2=recipeDocument();var p=mutable(object(d2.get("parameters")));p.put("max_cpus",5);d2.put("parameters",p);assertThrows(IOException.class,()->recipeCheck(d2));
    }
    @Test void researchAcceptanceVersionAndPrivateProviderIntegrityAreSeparateRequirements()throws Exception {
        NfcoreEagerCaptureProfile.provider(provider(),true);assertThrows(NextflowProcess.Unavailable.class,()->NfcoreEagerCaptureProfile.provider(provider(),false));
        for(var e:Map.of("literal_version","3.5-0-g36282e4","usage","commercial","redistribution",true,"default_usage_reporting_disclosed_and_accepted",false,"jar_pin",new Pin(1,"0".repeat(64))).entrySet()){var p=provider();p.put(e.getKey(),e.getValue());assertThrows(IOException.class,()->NfcoreEagerCaptureProfile.provider(p,true),e.getKey());}
    }
    @Test void allOriginalPeSeAndColourMetadataRowsStayLiteralIncludingRepeatedLibraries()throws Exception {
        String raw=Files.readString(fixture("eager-capture/inputs/design.tsv"));var rows=NfcoreEagerCaptureProfile.design(raw,100);assertEquals(3,rows.size());assertEquals("PE",rows.get(0).get("SeqType"));assertEquals("2",rows.get(1).get("Colour_Chemistry"));assertEquals("full",rows.get(1).get("UDG_Treatment"));assertEquals("QC_VARIANT",rows.get(2).get("Sample_Name"));
        var repeated=NfcoreEagerCaptureProfile.design(raw+raw.lines().skip(1).findFirst().orElseThrow()+"\n",100);assertEquals(4,repeated.size());assertEquals(rows.get(0),repeated.get(3));assertThrows(UnsupportedOperationException.class,()->rows.get(0).put("Lane","REPAIRED"));
    }
    @Test void quotedTsvMissingMatesAndBamSubstitutionRemainExplicitlyUnsupported()throws Exception {
        String raw=Files.readString(fixture("eager-capture/inputs/design.tsv"));assertThrows(NextflowProcess.Unavailable.class,()->NfcoreEagerCaptureProfile.design(raw.replace("JK2782\t","\"JK2782\"\t"),100));
        var lines=new ArrayList<>(raw.lines().toList());var first=lines.get(1).split("\t",-1);first[9]="NA";lines.set(1,String.join("\t",first));assertThrows(NextflowProcess.Unavailable.class,()->NfcoreEagerCaptureProfile.design(String.join("\n",lines),100));
    }
    @Test void partialDesignRowsExtraColumnsAndCapacityNeverAdmitPrefixes()throws Exception {
        String raw=Files.readString(fixture("eager-capture/inputs/design.tsv"));assertThrows(IOException.class,()->NfcoreEagerCaptureProfile.design(raw,2));assertThrows(IOException.class,()->NfcoreEagerCaptureProfile.design(raw+"\n",100));assertThrows(IOException.class,()->NfcoreEagerCaptureProfile.design(raw.replace("\tLibrary_ID","\tEXTRA\tLibrary_ID"),100));
    }
    @Test void privateLauncherAndBindingAreExplicitAndRetainEveryArgument() {
        String launcher=NfcoreEagerCaptureProfile.launcher("/captured/it's.jar");assertTrue(launcher.contains("/opt/conda/envs/nf-core-eager-2.4.4/bin/java"));assertTrue(launcher.contains("'\\''"));assertTrue(launcher.contains("\"${jvm[@]}\""));assertTrue(launcher.endsWith("\"$@\"\n"));
        var layout=org.jlinalg.workflow.NfcoreInputBindings.plan("/private/control/engine","/material");String overlay=NfcoreEagerCaptureProfile.overlay("ORIGINAL_BASE\n",layout,layout.captured("bin"));assertTrue(overlay.startsWith("ORIGINAL_BASE\n"));assertTrue(overlay.contains("--env PREPEND_PATH=/private/control/engine/workspace/resources/r0/material/bin"));
    }
    @Test void sourceLockIsTheExactCompleteOriginalProfile()throws Exception {var source=NfcoreEagerCaptureProfile.sourceFiles();assertTrue(source.containsKey("main.nf"));assertTrue(source.containsKey("nextflow.config"));assertTrue(source.containsKey("LICENSE"));assertTrue(source.size()>20);}
    @Test void requestSchemaAndAllCompletePopulationCapacitiesAreExplicit()throws Exception {
        var r=request();assertEquals(4,r.cpus());assertTrue(r.accepted());var d=requestDocument();d.put("opaque_flags","--skip_fastqc");assertThrows(IOException.class,()->NfcoreEagerCaptureControlCli.request(jsonFile(d)));
        var cap=limits();cap.put("maximum_design_rows",0);assertThrows(IOException.class,()->NfcoreEagerCaptureProfile.limits(cap));
        var bad=requestDocument();bad.put("accepted_academic_noncommercial_terms","yes");assertThrows(IOException.class,()->NfcoreEagerCaptureControlCli.request(jsonFile(bad)));
    }
    @Test void helpAndMissingRuntimeSkipAreProminentAndNeverAdmitAControl()throws Exception {
        var output=new ByteArrayOutputStream();var errors=new ByteArrayOutputStream();assertEquals(0,NfcoreEagerCaptureControlCli.run(new String[]{"--help"},new PrintStream(output),new PrintStream(errors)));assertTrue(output.toString().contains("out of GitHub"));assertTrue(output.toString().contains("not yet qualified"));
        Path request=jsonFile(requestDocument()),destination=temporary.resolve("skip");assertEquals(3,NfcoreEagerCaptureControlCli.run(new String[]{"--request",request.toString(),"--out",destination.toString()},new PrintStream(output),new PrintStream(errors)));assertTrue(errors.toString().contains("REQUIRED ACTION"));assertFalse(Files.exists(destination.resolve("CONTROL_COMPLETED.json")));assertFalse(Files.exists(destination.resolve("COMPLETED.json")));assertTrue(Files.readString(destination.resolve("FAILURE.json")).contains("SKIP3"));
        byte[] warnings=Files.readAllBytes(destination.resolve("WARNINGS.md"));assertEquals(2,NfcoreEagerCaptureControlCli.run(new String[]{"--request",request.toString(),"--out",destination.toString()},new PrintStream(output),new PrintStream(errors)));assertArrayEquals(warnings,Files.readAllBytes(destination.resolve("WARNINGS.md")));
    }
    @Test void unacceptedTermsAndMalformedRequestsProduceDifferentActionableOutcomes()throws Exception {
        var d=requestDocument();d.put("accepted_academic_noncommercial_terms",false);Path denied=temporary.resolve("terms"),request=jsonFile(d);assertEquals(3,NfcoreEagerCaptureControlCli.run(new String[]{"--request",request.toString(),"--out",denied.toString()},System.out,new PrintStream(new ByteArrayOutputStream())));
        Path failed=temporary.resolve("bad");assertEquals(2,NfcoreEagerCaptureControlCli.run(new String[]{"--request",jsonFile(Map.of()).toString(),"--out",failed.toString()},System.out,new PrintStream(new ByteArrayOutputStream())));assertTrue(Files.readString(failed.resolve("FAILURE.json")).contains("FAIL2"));
    }
    @Test void savedFailureCannotBeReplacedByAnEarlierOrForgedCompletion()throws Exception {
        Path root=Files.createDirectory(temporary.resolve("saved"));Files.writeString(root.resolve("FAILURE.json"),"{}");Files.writeString(root.resolve("CONTROL_COMPLETED.json"),"{}");assertThrows(IOException.class,()->NfcoreEagerCaptureControlCli.verify(root));
        var errors=new ByteArrayOutputStream();assertEquals(2,NfcoreEagerCaptureControlCli.run(new String[]{"--verify",root.toString()},System.out,new PrintStream(errors)));assertTrue(errors.toString().contains("Failed private capture control"));
    }
}

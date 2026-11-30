/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import org.junit.jupiter.api.Test;
import java.io.IOException;
import java.util.*;
import org.jlinalg.sequence.Strelka2Variants;
import static org.junit.jupiter.api.Assertions.*;

class Strelka2WorkflowTest {
    static final Map<String,Object> RUNTIME=Map.of("python","/private/runtime/python2/bin/python2.7","python_root","/private/runtime/python2","strelka_root","/private/runtime/strelka-2.9.10.centos6_x86_64");
    @SuppressWarnings("unchecked") static Map<String,Object> request()throws Exception {
        return (Map<String,Object>)SimpleJson.parse(NextflowFiles.utf8(Strelka2Runtime.assetBytes("request-example.json")));
    }
    static Map<String,Object> pair(String id,String normal,String tumor) {
        return Map.of("id",id,"relationship","SHARED_CONTROL","normal",Map.of("sample","CONTROL","format","CRAM","alignment",normal,"index",normal+".crai"),"tumor",Map.of("sample","TUMOR","format","CRAM","alignment",tumor,"index",tumor+".crai"));
    }
    @Test void actualExampleUsesOriginalWholeGenomeDefaultsExplicitly()throws Exception {
        var d=request();Strelka2Request.validate(d);var steps=Strelka2ToolsCli.commands(d,"/private/output",RUNTIME);
        assertEquals(2,steps.size());assertFalse(steps.get(0).argv().contains("--exome"));assertFalse(steps.get(0).argv().contains("--disableEVS"));
        assertTrue(steps.get(0).argv().contains("/private/output/bundle/inputs/pair-000001/normal.bam"));
        assertEquals(List.of("-m","local","-j","1","-g","4"),steps.get(1).argv().subList(5,11));
    }
    @Test void allSharedControlPairsAndCramFilesAreForwarded()throws Exception {
        var d=request();d.put("pairs",List.of(pair("tumor-one","/data/control.cram","/data/one.cram"),pair("tumor-two","/data/control.cram","/data/two.cram")));Strelka2Request.validate(d);
        var steps=Strelka2ToolsCli.commands(d,"/private/output",RUNTIME);assertEquals(4,steps.size());
        assertTrue(steps.get(0).argv().contains("/private/output/bundle/inputs/pair-000001/tumor.cram"));assertTrue(steps.get(2).argv().contains("/private/output/bundle/inputs/pair-000002/tumor.cram"));
        var sources=Strelka2ToolsCli.inputSources(d,"/data/request.json");assertEquals("/data/control.cram",sources.get("inputs/pair-000001/normal.cram"));assertEquals("/data/control.cram",sources.get("inputs/pair-000002/normal.cram"));
        assertEquals("/data/two.cram",sources.get("inputs/pair-000002/tumor.cram"));
    }
    @Test void pairLabelsRemainLiteralInsteadOfBecomingOutputIdentifiers()throws Exception {
        var d=request();d.put("pairs",List.of(pair("sample pair α + original", "/data/n.cram","/data/t.cram")));Strelka2Request.validate(d);
        var steps=Strelka2ToolsCli.commands(d,"/private/output",RUNTIME);assertEquals("sample pair α + original",NextflowFiles.object(NextflowFiles.list(d.get("pairs")).get(0)).get("id"));assertEquals("pair-000001-configure",steps.get(0).name());
    }
    @Test void targetedAndDisableEvsAreExplicitOriginalScienceChoices()throws Exception {
        var d=request();d.put("assay","TARGETED");d.put("disable_evs",true);Strelka2Request.validate(d);
        var args=Strelka2ToolsCli.commands(d,"/private/output",RUNTIME).get(0).argv();assertTrue(args.contains("--exome"));assertTrue(args.contains("--disableEVS"));
    }
    @Test void completeCandidateAndForcedResourcesAreForwardedSeparately()throws Exception {
        var d=request();d.put("indel_candidates",List.of(Map.of("vcf","/data/a.vcf.gz","index","/data/a.vcf.gz.tbi"),Map.of("vcf","/data/b.vcf.gz","index","/data/b.vcf.gz.tbi")));d.put("forced_genotypes",List.of(Map.of("vcf","/data/c.vcf.gz","index","/data/c.vcf.gz.tbi")));Strelka2Request.validate(d);
        var a=Strelka2ToolsCli.commands(d,"/private/output",RUNTIME).get(0).argv();assertEquals(2,a.stream().filter("--indelCandidates"::equals).count());assertEquals(1,a.stream().filter("--forcedGT"::equals).count());
        assertTrue(a.contains("/private/output/bundle/inputs/indel_candidates-000002.vcf.gz"));assertTrue(a.contains("/private/output/bundle/inputs/forced_genotypes-000001.vcf.gz"));
    }
    @Test void wholeDeclaredTargetResourceIsPassedWithoutExtraRegionRestriction()throws Exception {
        var d=request();d.put("call_regions",Map.of("bed","/data/targets.bed.gz","index","/data/targets.bed.gz.tbi"));Strelka2Request.validate(d);
        var a=Strelka2ToolsCli.commands(d,"/private/output",RUNTIME).get(0).argv();assertTrue(a.contains("--callRegions"));assertFalse(a.contains("--region"));
    }
    @Test void unknownEditionOrAssayCannotBeSubstituted()throws Exception {
        var d=request();d.put("edition","2.8.4");assertThrows(NextflowProcess.Unavailable.class,()->Strelka2Request.validate(d));
        d.put("edition","2.9.10");d.put("assay","AUTO");assertThrows(NextflowProcess.Unavailable.class,()->Strelka2Request.validate(d));
    }
    @Test void wholePairCapacityAndDuplicateIdsRefusePrefixSelection()throws Exception {
        var d=request();d.put("pairs",List.of(pair("one","/data/n.cram","/data/a.cram"),pair("two","/data/n.cram","/data/b.cram")));d.put("maximum_pairs",1);assertThrows(IOException.class,()->Strelka2Request.validate(d));
        d.put("maximum_pairs",2);d.put("pairs",List.of(pair("same","/data/n.cram","/data/a.cram"),pair("same","/data/n.cram","/data/b.cram")));assertThrows(IOException.class,()->Strelka2Request.validate(d));
    }
    @Test void biologicalRoleAndOriginalSampleIdentityAreNotInferred()throws Exception {
        var d=request();var p=new LinkedHashMap<>(pair("one","/data/n.cram","/data/a.cram"));p.put("relationship","UNKNOWN");d.put("pairs",List.of(p));assertThrows(NextflowProcess.Unavailable.class,()->Strelka2Request.validate(d));
        p.put("relationship","MATCHED_NORMAL");p.put("tumor",p.get("normal"));assertThrows(IOException.class,()->Strelka2Request.validate(d));
    }
    @Test void samAndUncompressedCandidateResourcesNeedSeparateExplicitPreparation()throws Exception {
        var d=request();d.put("indel_candidates",List.of(Map.of("vcf","/data/a.vcf","index","/data/a.vcf.idx")));assertThrows(NextflowProcess.Unavailable.class,()->Strelka2Request.validate(d));
        var other=request();var p=new LinkedHashMap<>(pair("one","/data/n.cram","/data/a.cram"));var s=new LinkedHashMap<Object,Object>(NextflowFiles.object(p.get("tumor")));s.put("format","SAM");p.put("tumor",s);other.put("pairs",List.of(p));assertThrows(NextflowProcess.Unavailable.class,()->Strelka2Request.validate(other));
    }
    @Test void explicitMemoryAndWorkerRequestsMustFitProcessBounds()throws Exception {
        var d=request();d.put("call_memory_mib",8192);assertThrows(IOException.class,()->Strelka2Request.validate(d));
        d.put("call_memory_mib",1024);d.put("run_memory_gib",32);assertThrows(IOException.class,()->Strelka2Request.validate(d));
    }
    @Test void unsupportedOpaqueFieldsAndNoncanonicalPathsAreRefused()throws Exception {
        var d=request();d.put("extra_science_flags",List.of("--region","chr1"));assertThrows(IOException.class,()->Strelka2Request.validate(d));
        assertThrows(IOException.class,()->Strelka2Request.unix("/data/../wrong.bam"));assertThrows(IOException.class,()->Strelka2Request.unix("https://unqualified/input.bam"));
    }
    @Test void exactOriginalRuntimeHelpersReceiveCleanExplicitEnvironment()throws Exception {
        var e=Strelka2ToolsCli.environment("/private/output",RUNTIME);assertEquals("/private/runtime/python2/bin:/usr/bin:/bin",e.get("PATH"));assertEquals("1",e.get("PYTHONDONTWRITEBYTECODE"));assertEquals("1",e.get("PYTHONNOUSERSITE"));assertFalse(e.containsKey("PYTHONPATH"));assertFalse(e.containsKey("LD_PRELOAD"));
    }
    @Test void completePlanAndNativeSummaryUseTheExistingMetadataProtocol()throws Exception {
        var steps=Strelka2ToolsCli.stepMetadata(Strelka2ToolsCli.commands(request(),"/private/output",RUNTIME));assertEquals(2,NextflowFiles.list(SimpleJson.parse(NextflowJson.json(steps))).size());
        var summary=new Strelka2Variants.Summary(Strelka2Variants.Kind.SNV,17,16,1,100,136,34,0,0,0,List.of("NORMAL","TUMOR"),Map.of("PASS",16L,"LowEVS",1L),"a".repeat(64));
        var restored=NextflowFiles.object(SimpleJson.parse(NextflowJson.json(Strelka2ToolsCli.summary(summary))));assertEquals(17,NextflowFiles.integer(restored.get("records"),0,Long.MAX_VALUE));assertEquals("a".repeat(64),restored.get("canonicalRecordsSha256"));
    }
    @Test void everyOriginalSetupFileAndRequestedBindingPathIsCaptured()throws Exception {
        var d=request();d.put("runtime_binding","/private/setup/renamed-binding.json");var sources=Strelka2ToolsCli.inputSources(d,"/data/request.json");
        assertEquals("/private/setup/renamed-binding.json",sources.get("runtime/runtime-binding.json"));assertEquals("/private/setup/python-source-before.json",sources.get("runtime/python-source-before.json"));assertEquals("/private/setup/isolation.json",sources.get("runtime/isolation.json"));
    }
    @Test void duplicateSourceSampleLabelsInDistinctRoleFilesAreNotRenamed()throws Exception {
        var d=request();var p=new LinkedHashMap<>(pair("one","/data/n.cram","/data/t.cram"));p.put("tumor",Map.of("sample","CONTROL","format","CRAM","alignment","/data/t.cram","index","/data/t.cram.crai"));d.put("pairs",List.of(p));Strelka2Request.validate(d);
        assertEquals("CONTROL",NextflowFiles.object(NextflowFiles.object(NextflowFiles.list(d.get("pairs")).get(0)).get("tumor")).get("sample"));
    }
    @Test void originalTemporaryRetentionIsAlwaysExplicit()throws Exception {
        var d=request();d.put("pairs",List.of(pair("one","/data/n.cram","/data/t1.cram"),pair("two","/data/n.cram","/data/t2.cram")));Strelka2Request.validate(d);
        var steps=Strelka2ToolsCli.commands(d,"/private/output",RUNTIME);assertTrue(steps.get(0).argv().contains("--retainTempFiles"));assertTrue(steps.get(2).argv().contains("--retainTempFiles"));
    }
}

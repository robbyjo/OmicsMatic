/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.nio.file.Files;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Mutect2WorkflowTest {
    @TempDir Path temporary;
    @SuppressWarnings("unchecked") private static Map<String,Object> request()throws IOException {
        return (Map<String,Object>)SimpleJson.parse(new String(Mutect2Runtime.resource("request-example.json"),StandardCharsets.UTF_8));
    }
    private static final Map<String,String> RUNTIME=Map.of("java","/private/jdk/bin/java","runtime_jar","/private/gatk.jar");
    @Test void completeExplicitTumorNormalSchemaIsAccepted()throws Exception {
        var d=request();Mutect2Request.validate(d);var commands=Mutect2ToolsCli.commands(d,"/private/run",RUNTIME);
        assertEquals(List.of("call","filter"),commands.stream().map(Mutect2ToolsCli.Step::name).toList());
        var call=commands.get(0).argv();assertEquals(2,call.stream().filter("-I"::equals).count());
        assertEquals("NORMAL",call.get(call.indexOf("--normal-sample")+1));
    }
    @Test void historicalEditionCannotBeSilentlySubstituted()throws Exception {
        var d=request();d.put("edition","4.1.4.1");assertThrows(NextflowProcess.Unavailable.class,()->Mutect2Request.validate(d));
    }
    @Test void singleSampleMitochondrialModePreservesExplicitArgumentOrdering()throws Exception {
        var d=request();d.put("mode","MITOCHONDRIA");d.put("normal",null);d.put("mutect2_arguments",Map.of("tumor-lod-to-emit",.25));
        Mutect2Request.validate(d);var call=Mutect2ToolsCli.commands(d,"/private/run",RUNTIME).get(0).argv();
        assertTrue(call.indexOf("--mitochondria-mode")<call.indexOf("--tumor-lod-to-emit"));
        assertEquals("0.25",call.get(call.indexOf("--tumor-lod-to-emit")+1));assertFalse(call.contains("--normal-sample"));
    }
    @Test void unsupportedJointMitochondrialInputIsSkippedWithoutDroppingNormal()throws Exception {
        var d=request();d.put("mode","MITOCHONDRIA");assertThrows(NextflowProcess.Unavailable.class,()->Mutect2Request.validate(d));
    }
    @Test void normalAndTumorIdentityMustRemainDistinct()throws Exception {
        var d=request();d.put("normal",d.get("tumor"));assertThrows(IOException.class,()->Mutect2Request.validate(d));
    }
    @Test void unsupportedSampleEncodingIsNotRepaired()throws Exception {
        var d=request();d.put("normal",Map.of("sample","NORMAL+unqualified","bams",List.of(Map.of("bam","/data/n.bam","index","/data/n.bai"))));
        assertThrows(NextflowProcess.Unavailable.class,()->Mutect2Request.validate(d));
    }
    @Test void unsupportedOpaqueScienceFlagsAreNotForwarded()throws Exception {
        var d=request();d.put("mutect2_arguments",Map.of("disable-read-filter","MappingQualityReadFilter"));
        assertThrows(NextflowProcess.Unavailable.class,()->Mutect2Request.validate(d));
    }
    @Test void nonfiniteOrInvalidProbabilityArgumentsAreRefused()throws Exception {
        var d=request();d.put("mutect2_arguments",Map.of("tumor-lod-to-emit",Double.NaN));assertThrows(IOException.class,()->Mutect2Request.validate(d));
        d.put("mutect2_arguments",Map.of("minimum-allele-fraction",1.01));assertThrows(IOException.class,()->Mutect2Request.validate(d));
    }
    @Test void allOriginalTechnicalBamLibrariesAreForwarded()throws Exception {
        var d=request();d.put("tumor",Map.of("sample","TUMOR","bams",List.of(Map.of("bam","/a/one.bam","index","/a/one.bai"),Map.of("bam","/a/two.bam","index","/a/two.bai"))));
        Mutect2Request.validate(d);var argv=Mutect2ToolsCli.commands(d,"/private/run",RUNTIME).get(0).argv();
        assertEquals(3,argv.stream().filter("-I"::equals).count());assertTrue(argv.contains("/private/run/bundle/inputs/tumor-0002.bam"));
    }
    @Test void artifactModelIsAnExplicitSeparateOriginalStep()throws Exception {
        var d=request();d.put("learn_read_orientation_model",true);Mutect2Request.validate(d);
        var steps=Mutect2ToolsCli.commands(d,"/private/run",RUNTIME);assertEquals(List.of("call","orientation","filter"),steps.stream().map(Mutect2ToolsCli.Step::name).toList());
        assertTrue(steps.get(0).argv().contains("--f1r2-tar-gz"));assertTrue(steps.get(1).argv().contains("LearnReadOrientationModel"));
        assertTrue(steps.get(2).argv().contains("--orientation-bias-artifact-priors"));
    }
    @Test void explicitFdrStrategyUsesTheOriginalEnumWithoutJsonQuotes()throws Exception {
        var d=request();d.put("filter_arguments",Map.of("threshold-strategy","FALSE_DISCOVERY_RATE","false-discovery-rate",.05));Mutect2Request.validate(d);
        var argv=Mutect2ToolsCli.commands(d,"/private/run",RUNTIME).get(1).argv();assertEquals("FALSE_DISCOVERY_RATE",argv.get(argv.indexOf("--threshold-strategy")+1));
        assertEquals("0.05",argv.get(argv.indexOf("--false-discovery-rate")+1));
    }
    @Test void missingRuntimeHasAnExplicitSkipClassification()throws Exception {
        assertThrows(NextflowProcess.Unavailable.class,()->Mutect2Runtime.open(Path.of("/definitely-absent-mutect2-runtime-binding.json"),()->{}));
    }
    @Test void completePlanAndScientificSummaryRoundTripTheExistingMetadataProtocol()throws Exception {
        var steps=Mutect2ToolsCli.stepMetadata(Mutect2ToolsCli.commands(request(),"/private/run",RUNTIME));
        var value=new org.jlinalg.sequence.Mutect2Variants.Summary(8,12,4,4,12,0,100,12,List.of("TUMOR"),Map.of("PASS",4L));
        var summary=Mutect2ToolsCli.summary(value);
        assertEquals(steps.size(),NextflowFiles.list(SimpleJson.parse(NextflowJson.json(steps))).size());
        var restored=NextflowFiles.object(SimpleJson.parse(NextflowJson.json(summary)));
        assertEquals(10,restored.size());assertEquals(8,NextflowFiles.integer(restored.get("records"),0,Long.MAX_VALUE));
        assertEquals(List.of("TUMOR"),restored.get("samples"));
    }
    @Test void cramSignatureIsSkippedBeforeAnyReferenceDecoder()throws Exception {
        Path p=temporary.resolve("unqualified.cram");Files.write(p,new byte[]{'C','R','A','M',3,0});
        assertThrows(NextflowProcess.Unavailable.class,()->Mutect2Inputs.requireBam(p));assertEquals(6,Files.size(p));
    }
    @Test void samFormatIsSkippedWithoutAutomaticConversion()throws Exception {
        Path p=temporary.resolve("unqualified.sam");Files.writeString(p,"@HD\tVN:1.6\tSO:coordinate\n");
        assertThrows(NextflowProcess.Unavailable.class,()->Mutect2Inputs.requireBam(p));
    }
    @Test void malformedNonBamBytesAreAnInputFailure()throws Exception {
        Path p=temporary.resolve("malformed.bam");Files.writeString(p,"invalid original bytes");
        IOException e=assertThrows(IOException.class,()->Mutect2Inputs.requireBam(p));assertFalse(e instanceof NextflowProcess.Unavailable);
    }
}

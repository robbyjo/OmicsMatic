/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class GlimpseCommandsTest {
    private static Path path(String text) { return Path.of("build","literal path with spaces",text).toAbsolutePath().normalize(); }
    private static GlimpseRuntime.Bound runtime(boolean one) {
        var binaries=new HashMap<String,Path>();for(String name:List.of("chunk","split_reference","phase","ligate","sample"))binaries.put(name,path(name));
        return new GlimpseRuntime.Bound(path("runtime"),one?"1.1.1":"2.0.1",binaries,Map.of(),Map.of());
    }
    private static GlimpseRequest.Task task(boolean one,boolean reads,boolean mono) {
        var reference=new GlimpseRequest.Variants(path("reference.bcf"),path("reference.bcf.csi"),"BCF2_2","CSI");
        var target=new GlimpseRequest.Target(reads?GlimpseRequest.TargetKind.READS:GlimpseRequest.TargetKind.LIKELIHOODS,reads?null:reference,
                List.of(new GlimpseRequest.Sample("literal-ID",1)),reads?List.of(new GlimpseRequest.Alignment(path("reads.bam"),path("reads.bam.bai"),"BAM","BAI",new GlimpseRequest.Sample("literal-ID",1))):List.of());
        var settings=new GlimpseRequest.Settings(1729,2,one?"RECURSIVE":"SEQUENTIAL",Map.of(),Map.of("main","15","ne","20000"),reads?"NOT_APPLICABLE":"GL",!reads,one,mono,!one&&!reads,path("states.txt"),one?null:"0.0010000000000001",reads?Map.of("mapq","30","baseq","30","max-depth","40","keep-duplicates",""):Map.of());
        return new GlimpseRequest.Task("cohort","chr22","GRCh38",reference,path("map.gz"),GlimpseRequest.MapPolicy.SUPPLIED,null,GlimpseRequest.AllelePolicy.UNASSESSED,target,settings);
    }
    private static GlimpseCommands.Inputs inputs() { return new GlimpseCommands.Inputs(path("reference.bcf"),path("GL.vcf.gz"),List.of(path("arbitrary-filename.bam")),path("map.gz"),path("ref.fa.gz"),path("literal-ploidy.txt"),path("states.txt")); }
    private static GlimpseChunks.Chunk chunk() { return new GlimpseChunks.Chunk(0,"chr22",new GlimpseChunks.Region("chr22",1,100000),new GlimpseChunks.Region("chr22",10,90000),List.of(),100); }
    @Test void legacyPhaseUsesActualOriginalSpellingAndKeepsLiteralPathsAndNumbers()throws Exception {
        var args=GlimpseCommands.phase(runtime(true),task(true,false,false),inputs(),chunk(),null,null,path("phase.bcf"));
        assertTrue(args.contains("--thread"));assertFalse(args.contains("--threads"));assertTrue(args.contains("--input-GL"));assertFalse(args.contains("--input-field-gl"));
        assertEquals(path("GL.vcf.gz").toString(),args.get(args.indexOf("--input")+1));assertTrue(args.contains("--ban-repeated-sample-names"));
        assertTrue(args.contains("--init-pool"));assertTrue(args.contains("--samples-file"));assertTrue(args.contains("--input-region"));assertTrue(args.contains("--impute-reference-only-variants"));
    }
    @Test void binaryReferencePhaseDoesNotPassOriginalForbiddenOverrides()throws Exception {
        var t=task(false,false,true);var args=GlimpseCommands.phase(runtime(false),t,inputs(),chunk(),path("reference.bin"),null,path("phase.bcf"));
        for(String forbidden:List.of("--map","--input-region","--output-region","--sparse-maf"))assertFalse(args.contains(forbidden),forbidden);
        assertTrue(args.contains("--input-field-gl"));assertTrue(args.contains("--use-gl-indels"));assertTrue(args.contains("--state-list"));assertTrue(args.contains("--keep-monomorphic-ref-sites"));
        var split=GlimpseCommands.split(runtime(false),t,inputs(),chunk(),path("split"));assertEquals("0.0010000000000001",split.get(split.indexOf("--sparse-maf")+1));assertTrue(split.contains("--map"));assertTrue(split.contains("--keep-monomorphic-ref-sites"));
    }
    @Test void explicitReadIdentityOverridesCapturedFilenameAndRetainsQualityChoices()throws Exception {
        var args=GlimpseCommands.phase(runtime(false),task(false,true,false),inputs(),chunk(),path("reference.bin"),null,path("phase.bcf"));
        assertEquals("literal-ID",args.get(args.indexOf("--ind-name")+1));assertTrue(args.contains("--bam-file"));assertFalse(args.contains("--input-gl"));
        assertEquals("30",args.get(args.indexOf("--mapq")+1));assertEquals("30",args.get(args.indexOf("--baseq")+1));assertTrue(args.contains("--keep-duplicates"));assertTrue(args.contains("--fasta"));
    }
    @Test void directLikelihoodPhaseRetainsRegionAndMapSettings()throws Exception {
        var args=GlimpseCommands.phase(runtime(false),task(false,false,false),inputs(),chunk(),null,null,path("phase.bcf"));
        assertEquals(inputs().reference().toString(),args.get(args.indexOf("--reference")+1));
        assertTrue(args.contains("--map"));assertTrue(args.contains("--input-region"));assertTrue(args.contains("--output-region"));assertTrue(args.contains("--sparse-maf"));
    }
    @Test void editionsUseTheirOwnChunkAndTerminalStages()throws Exception {
        assertTrue(GlimpseCommands.chunk(runtime(false),task(false,false,false),inputs(),path("chunks")).contains("--sequential"));
        var legacy=GlimpseCommands.chunk(runtime(true),task(true,false,false),inputs(),path("chunks"));assertFalse(legacy.contains("--sequential"));assertFalse(legacy.contains("--map"));
        assertTrue(GlimpseCommands.solve(runtime(true),task(true,false,false).settings(),path("ligated.bcf"),path("solved.bcf")).contains("--solve"));
        assertThrows(java.io.IOException.class,()->GlimpseCommands.solve(runtime(false),task(false,false,false).settings(),path("a"),path("b")));
    }
    @Test void originalSplitFileNamingCannotEscapeTheOwnedFlatDirectory()throws Exception {
        Path prefix=path("split");assertEquals(path("split_chr22_1_100000.bin"),GlimpseCommands.splitFile(prefix,chunk(),prefix.getParent()));
        var unsafe=new GlimpseChunks.Chunk(0,"chr/unsafe",new GlimpseChunks.Region("chr/unsafe",1,100),new GlimpseChunks.Region("chr/unsafe",1,100),List.of(),10);
        assertThrows(NextflowProcess.Unavailable.class,()->GlimpseCommands.splitFile(prefix,unsafe,prefix.getParent()));
    }
}

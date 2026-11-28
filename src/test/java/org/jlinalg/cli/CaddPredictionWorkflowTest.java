/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.io.CleanupMode;

class CaddPredictionWorkflowTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path temp;
    private CaddPredictionWorkflow.Plan plan(String assembly,boolean annotations)throws IOException {
        return CaddPredictionWorkflow.plan("/owned/work","/source","/source/envs/conda/abc_","/engine","/manager","/containers","/images/os.sif","/complete reference/"+assembly,assembly,annotations,1000000);
    }
    @Test void bothAssembliesAndOutputModesSelectTheirOriginalConfigurationAndCompleteReference()throws Exception {
        for(String assembly:List.of("GRCh37","GRCh38"))for(boolean annotations:List.of(false,true)){
            var p=plan(assembly,annotations);var args=p.source();
            assertTrue(args.contains("/complete reference/"+assembly+":/source/data/annotations/"+assembly+"_v1.6:ro"));
            assertEquals("/source/"+CaddPredictionProfiles.configuration(assembly,annotations).get("path"),args.get(args.indexOf("--configfile")+1));
            assertTrue(p.export().get(p.export().size()-1).contains("'"+assembly+"'"));
            assertTrue(args.contains("PrescoredFolder=data/omicsmatic_predict_all_absent"));
            assertFalse(args.contains("--dry-run"));assertFalse(args.contains("--until"));
        }
    }
    @Test void commandsUseOwnedHomeAndTmpReadOnlySourceAndGenuineCondaWithoutCreation()throws Exception {
        var p=plan("GRCh38",true);var args=p.source();
        for(String flag:List.of("--userns","--pid","--containall","--no-home","--cleanenv","--notemp","--keep-incomplete"))assertTrue(args.contains(flag));
        for(String mount:List.of("/source:/source:ro","/engine:/engine:ro","/manager:/manager:ro","/owned/work/home:/root:rw","/owned/work/tmp:/tmp:rw"))assertTrue(args.contains(mount));
        assertEquals("cwd,home,hostfs,bind-paths,tmp",args.get(args.indexOf("--no-mount")+1));
        assertTrue(args.contains("CONDARC=/owned/work/home/.condarc"));assertTrue(args.contains("CONDA_OFFLINE=true"));
        assertEquals("conda",args.get(args.indexOf("--sdm")+1));assertEquals("1",args.get(args.indexOf("--cores")+1));
        assertEquals("C",p.environment().get("LC_ALL"));
        String export=p.export().get(p.export().size()-1);assertTrue(export.contains("source '/manager/bin/activate' '/source/envs/conda/abc_'"));
        for(String variable:List.of("OMP_NUM_THREADS","GOTO_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"))assertTrue(export.contains(variable+"=1"));
    }
    @Test void unsafeOriginalShellOrContainerBindPathsAndInvalidCapacitiesAreRefused() {
        assertThrows(NextflowProcess.Unavailable.class,()->CaddPredictionWorkflow.plan("/owned/has space","/source","/science","/engine","/manager","/containers","/image","/reference","GRCh38",true,1));
        assertThrows(IOException.class,()->CaddPredictionWorkflow.plan("/owned","/source","/science","/engine","/manager","/containers","/image","/reference,other","GRCh38",true,1));
        assertThrows(IOException.class,()->CaddPredictionWorkflow.plan("/owned","/source","/science","/engine","/manager","/containers","/image","/reference","GRCh38",true,0));
    }
    @Test void capturesPreserveEveryInputByteAndOriginalUnicodeFilenameWithoutOverwriting()throws Exception {
        Path original=temp.resolve("original Ω genotype.vcf"),capture=temp.resolve("capture");
        byte[] bytes="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tΩ\r\n1\t0001\topaque:ID\ta\tt,G\t.\t.\tNaN\tGT\t0|2".getBytes(StandardCharsets.UTF_8);Files.write(original,bytes);
        var actual=CaddPredictionWorkflow.copy(original,capture,bytes.length,()->{});
        assertEquals(bytes.length,actual.bytes());assertArrayEquals(bytes,Files.readAllBytes(capture));assertArrayEquals(bytes,Files.readAllBytes(original));
        assertThrows(FileAlreadyExistsException.class,()->CaddPredictionWorkflow.copy(original,capture,bytes.length,()->{}));
        assertThrows(IOException.class,()->CaddPredictionWorkflow.copy(original,temp.resolve("too-small"),bytes.length-1L,()->{}));assertFalse(Files.exists(temp.resolve("too-small")));
    }
    @Test void inputMutationDuringCopyCannotBeAdmitted()throws Exception {
        Path original=temp.resolve("input"),capture=temp.resolve("capture");Files.writeString(original,"original");int[] calls={0};
        assertThrows(IOException.class,()->CaddPredictionWorkflow.copy(original,capture,100,()->{if(++calls[0]==4)try{Files.writeString(original,"changed!");}catch(IOException error){throw new java.io.UncheckedIOException(error);}}));
    }
}

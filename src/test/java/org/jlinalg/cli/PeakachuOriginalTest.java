/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PeakachuOriginalTest {
    @TempDir Path temp;
    int run(String op,String...args){
        var buf=new ByteArrayOutputStream();
        try(var out=new PrintStream(buf)){return PeakachuOriginal.run(op,args,out,out);}
    }
    @Test void namesStudyOperationsAndTrustRequirement(){
        assertTrue(PeakachuOriginal.HELP.contains("train-original"));
        assertTrue(PeakachuOriginal.HELP.contains("pool-original"));
        assertTrue(PeakachuOriginal.HELP.contains("trusted-model-sha256"));
        assertEquals(0,run("score-original","--help"));
    }
    @Test void checksPinnedOrExplicitlyAuthenticatedModelDigest(){
        String digest="e4872336b6be101bf736c0f7f8ca5f074ed86e8eeae15a49af3059dfdd17e3d7";
        assertDoesNotThrow(()->PeakachuOriginal.checkModel(digest,null));
        assertThrows(IllegalArgumentException.class,()->PeakachuOriginal.checkModel(digest,"b".repeat(64)));
        String custom="d".repeat(64);
        assertThrows(IllegalArgumentException.class,()->PeakachuOriginal.checkModel(custom,null));
        assertDoesNotThrow(()->PeakachuOriginal.checkModel(custom,custom.toUpperCase()));
    }
    @Test void refusesUntrustedForestBeforePythonStarts() throws Exception {
        Path map=temp.resolve("map.cool"),forest=temp.resolve("forest.pkl"),out=temp.resolve("failed");
        Files.writeString(map,"test");Files.writeString(forest,"inert integrity fixture");
        assertEquals(2,run("score-original","--map",map.toString(),"--model",forest.toString(),
            "--chromosome","chr21","--resolution","10000","--python",temp.resolve("missing").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Unknown pickle"));
        assertFalse(Files.exists(out.resolve("scores.bedpe")));
    }
    @Test void missingRuntimeGivesActionableSkip() throws Exception {
        Path scores=temp.resolve("scores.bedpe"),out=temp.resolve("skip");Files.writeString(scores,"");
        assertEquals(3,run("pool-original","--scores",scores.toString(),"--resolution","10000",
            "--python",temp.resolve("missing-python").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_original.py"));
        assertFalse(Files.exists(out.resolve("loops.bedpe")));
    }
    @Test void rejectsInvalidProbabilityAndProtectsExistingWork() throws Exception {
        Path scores=temp.resolve("s"),out=temp.resolve("fail");Files.writeString(scores,"");
        assertEquals(2,run("pool-original","--scores",scores.toString(),"--resolution","10000","--threshold","1.01","--out",out.toString()));
        Files.writeString(out.resolve("marker"),"intact");
        assertEquals(2,run("pool-original","--scores",scores.toString(),"--resolution","10000","--out",out.toString()));
        assertEquals("intact",Files.readString(out.resolve("marker")));
    }
}

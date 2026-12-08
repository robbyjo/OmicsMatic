/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Re2cOriginalTest {
    @TempDir Path temp;

    @Test void pairedMissingnessPreservesStudyOrderAndSignedEffects() throws Exception {
        var row=Re2cOriginal.observation(new String[]{"rs12","-0.12","0.04","NA","NA","0.025","0.05"},3,8);
        assertEquals(5,row.mask());assertEquals(8,row.index());
        assertArrayEquals(new String[]{"-0.12","0.04","0.025","0.05"},row.pairs());
        assertThrows(IOException.class,()->Re2cOriginal.observation(new String[]{"rs12","NA",".2","1","1"},2,1));
        assertThrows(IOException.class,()->Re2cOriginal.observation(new String[]{"rs12","1","0","1","1"},2,1));
    }
    @Test void globalAndRetainedCorrelationsUseDifferentCalibrationMeans() throws Exception {
        Path p=temp.resolve("cor.tsv");Files.writeString(p,"1 -.1 .4\n-.1 1 .4\n.4 .4 1\n");
        double[][] c=Re2cOriginal.correlation(p,3);
        assertFalse(Re2cOriginal.subset(temp.resolve("all"),c,7));
        assertThrows(IOException.class,()->Re2cOriginal.subset(temp.resolve("two"),c,3));
        assertFalse(Re2cOriginal.subset(temp.resolve("positive"),c,5));
        assertEquals("1.0\t0.4\n0.4\t1.0",Files.readString(temp.resolve("positive")).strip().replace("\r",""));
        assertTrue(Re2cOriginal.subset(temp.resolve("independent"),Re2cOriginal.correlation(null,3),6));
    }
    @Test void singularAsymmetricAndWrongSizeMatricesAreRejected() throws Exception {
        Path p=temp.resolve("bad.tsv");
        for(String s:new String[]{"1 1\n1 1\n","1 .2\n.3 1\n","1 0\n","1 0 .1\n0 1 0\n"}){
            Files.writeString(p,s);assertThrows(IOException.class,()->Re2cOriginal.correlation(p,2));
        }
    }
    @Test void missingCalibrationProvidesSourceRestoreInstructions() throws Exception {
        Path input=Files.writeString(temp.resolve("effects.tsv"),"rs1 0.11 .07 .05 .03\n"),dest=temp.resolve("out");
        ByteArrayOutputStream e=new ByteArrayOutputStream();
        int status=Re2cOriginal.run("original",new String[]{"--input",input.toString(),"--source",temp.toString(),"--out",dest.toString()},System.out,new PrintStream(e));
        assertEquals(3,status);assertTrue(e.toString().contains("v1.06"));assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("cuelee/RE2C"));assertFalse(Files.exists(dest.resolve("results.tsv")));
    }
}

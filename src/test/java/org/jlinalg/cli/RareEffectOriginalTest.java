/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RareEffectOriginalTest {
    @TempDir Path dir;

    @Test void preservesGeneDirectionAndComputesVarianceFromOriginalPrintedSE() throws Exception {
        Files.writeString(dir.resolve("result_effect.txt"),
                "gene\tCHR\tPOS\tMarkerID\tAllele1\tAllele2\tannotation\tis_UR\tAC_Allele2\tAF_Allele2\tBETA\tSE\n"+
                "G\t1\tNA\tlof_UR\tNA\tNA\tlof\tTRUE\tNA\tNA\t-0.4\t0.25\n");
        Files.writeString(dir.resolve("result_h2.txt"),"gene\tCHR\tgroup\th2\th2_signed\ttau_adj\tn_variants\n"+
                "G\t1\tlof\t0.001\t-0.001\t0.01\t1\nG\t1\tmissense\t0\t0\t0\t0\nG\t1\tsynonymous\t0\t0\t0\t0\nG\t1\tall\t0.001\t-0.001\tNA\t1\n");
        assertEquals(1,RareEffectOriginal.validateFit(dir,"G","1",new ArrayList<>()));
        assertEquals("MarkerID\tPEV_from_reported_SE\nlof_UR\t0.0625\n",Files.readString(dir.resolve("prediction-error-variance.tsv")));
        assertTrue(Files.readString(dir.resolve("result_h2.txt")).contains("-0.001"));
    }

    @Test void scoreChecksSampleIdentityAndSignedGroupSum() throws Exception {
        Path f=dir.resolve("in.fam"),s=dir.resolve("scores");
        Files.writeString(f,"F I 0 0 0 -9\n");String h="IID\tPRS_lof\tPRS_mis\tPRS_syn\tPRS\n";
        Files.writeString(s,h+"I\t-0.5\t0.25\t0.0\t-0.25\n");
        assertEquals(1,RareEffectOriginal.validateScores(s,f));
        Files.writeString(s,h+"I\t-0.5\t0.25\t0.0\t0.25\n");
        assertThrows(IOException.class,()->RareEffectOriginal.validateScores(s,f));
        Files.writeString(s,h+"OTHER\t0\t0\t0\t0\n");
        assertThrows(IOException.class,()->RareEffectOriginal.validateScores(s,f));
    }

    @Test void missingRuntimeIsActionableAndCompletedDirectoryProtected() throws Exception {
        Path out=dir.resolve("result");
        String[] args={"--gene","GENE1","--runtime-dir",dir.resolve("absent").toString(),"--out",out.toString()};
        var log=new ByteArrayOutputStream();
        assertEquals(3,RareEffectOriginal.run("original",args,System.out,new PrintStream(log)));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("original")));
        assertEquals(2,RareEffectOriginal.run("original",args,System.out,new PrintStream(log)));
    }
}

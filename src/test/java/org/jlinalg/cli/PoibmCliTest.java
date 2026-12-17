/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class PoibmCliTest {
    @TempDir Path dir;
    private static final String BATCHES = "sample\tbatch\nCD\tsource\nA\ttarget\n";
    private static final String HEADER = "gene\tprotein_coding\tA\tCD\n";

    private Path run(String input, String labels, String mode, int code) throws IOException {
        Path counts=Files.writeString(dir.resolve("counts.tsv"),input);
        Path batches=dir.resolve("batches.tsv");
        if (labels!=null) Files.writeString(batches,labels);
        Path dest=dir.resolve("output");
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,UTF_8)) {
            int result=PoibmCli.run(new String[]{"adjust","--counts",counts.toString(),"--batches",
                    batches.toString(),"--filter",mode,"--out",dest.toString()},stream,stream);
            assertEquals(code,result,log.toString(UTF_8));
        }
        if (code!=0) {
            assertTrue(log.toString(UTF_8).contains(code==3?"SKIP3":"FAIL2"));
            for (String name : List.of("samples","excluded","factors","adjusted","rounded"))
                assertFalse(Files.exists(dest.resolve(name+".tsv")));
        }
        return dest;
    }

    @Test void reproducesOriginalPoibm090FullOverlapAndOnlyUpdatesSource() throws IOException {
        String labels="sample\tbatch\nA3\ttarget\nCD2\tsource\nA2\ttarget\nCD1\tsource\nA1\ttarget\n";
        String data="gene\tprotein_coding\tA1\tCD1\tA2\tCD2\tA3\n"+
                "G0\t1\t35\t67\t32\t85\t27\nG1\t1\t2\t0\t7\t3\t5\nG2\t1\t0\t12\t7\t18\t4\n"+
                "G3\t0\t60\t29\t50\t41\t82\nG4\t1\t42\t33\t55\t27\t72\nG5\t1\t19\t27\t12\t21\t22\n";
        Path dest=run(data,labels,"none",0);
        assertEquals(List.of("gene\tCD1\tCD2","G0\t20\t26","G1\t0\t7","G2\t2\t3","G3\t39\t55",
                "G4\t45\t37","G5\t14\t11"),Files.readAllLines(dest.resolve("rounded.tsv")));
        double[] expected={0.301853601200173,2.29591265982149,0.181250720785692,
                1.33130137350451,1.36078275981834,0.528898884869795};
        var rows=Files.readAllLines(dest.resolve("factors.tsv"));
        for (int i=0;i<expected.length;i++)
            assertEquals(expected[i],Double.parseDouble(rows.get(i+1).split("\t")[1]),1e-9);
    }

    @Test void keepsExactLibraryCodingAndCpmThresholds() throws IOException {
        Path dest=run(HEADER+"G1\t1\t6000000\t6000000\nG2\t0\t3999991\t3999991\n"+
                "G3\t0\t5\t5\nG4\t0\t4\t4\n",BATCHES,"r006",0);
        assertEquals(List.of("gene\treason","G4\tlow_mean_cpm"),Files.readAllLines(dest.resolve("excluded.tsv")));
        assertEquals(4,Files.readAllLines(dest.resolve("rounded.tsv")).size());
    }

    @Test void zeroTargetFactorPreservedWithWarning() throws IOException {
        Path dest=run(HEADER+"G1\t1\t10\t8\nG2\t1\t0\t3\n",BATCHES,"none",0);
        assertTrue(Files.readString(dest.resolve("rounded.tsv")).contains("G2\t0"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Zero factors"));
    }

    @Test void rejectsFractionalCounts() throws IOException {
        run(HEADER+"G1\t1\t1.5\t2\n",BATCHES,"none",2);
    }

    @Test void rejectsIncompleteDesign() throws IOException {
        run(HEADER+"G1\t1\t1\t2\n","sample\tbatch\nA\ttarget\n","none",2);
    }

    @Test void rejectsEmptyFilteredBatch() throws IOException {
        run(HEADER+"G1\t1\t10000000\t9999999\n",BATCHES,"r006",2);
    }

    @Test void rejectsDuplicateGene() throws IOException {
        run(HEADER+"G1\t1\t10\t2\nG1\t1\t10\t5\n",BATCHES,"none",2);
    }

    @Test void missingLabelsSkip() throws IOException {
        run(HEADER+"G1\t1\t1\t2\n",null,"none",3);
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class MegaPrsCliTest {
    @TempDir Path dir;
    private Path fam,bim,bed,summary,aligned;
    private static final String MAP = "1 rs1 0 10 A C\n1 rs2 0 20 T C\n";
    private static final String STATS = "Predictor\tA1\tA2\tn\tZ\nrs2\tC\tT\t120\t-1.25\nrs1\tA\tC\t130\t0.14\n";

    @BeforeEach void inputs() throws IOException {
        fam=dir.resolve("test panel.fam");
        bim=dir.resolve("test panel.bim");
        bed=dir.resolve("test panel.bed");
        summary=dir.resolve("summary.tsv");
        aligned=dir.resolve("aligned.tsv");
        Files.writeString(fam,"a s 0 0 0 -9\nb s 0 0 0 -9\nc s 0 0 0 -9\nd s 0 0 0 -9\ne s 0 0 0 -9\n");
        Files.writeString(bim,MAP);
        Files.write(bed,new byte[]{108,27,1,0x78,2,(byte)0xe0,2});
        Files.writeString(summary,STATS);
    }

    private MegaPrsPanel panel() throws IOException {
        return MegaPrsPanel.read(fam,bim,bed,summary,aligned);
    }

    @Test void harmonizesShuffledRowsAndCountsObservedAlleles() throws Exception {
        var plain=panel();
        assertEquals(5,plain.samples());
        assertEquals(1,plain.reversed());
        assertEquals(1.0,plain.variants().get(0).centre());
        assertEquals(1.2,plain.variants().get(1).centre());
        assertEquals("Predictor\tA1\tA2\tn\tZ\nrs1\tA\tC\t130\t0.14\nrs2\tT\tC\t120\t1.25\n",
                Files.readString(aligned));
        summary=dir.resolve("summary.tsv.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(summary))) {
            out.write(STATS.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        assertEquals(plain,panel());
    }

    @Test void rejectsAmbiguousOrIncompleteMetadata() throws Exception {
        for (var text:new String[]{STATS.replace("-1.25","NaN"),STATS.replace("C\tT","C\tG"),
                STATS.replace("120","0"),STATS.replace("rs1","rs2"),STATS+"rs3\tA\tC\t120\t3\n",
                STATS.substring(0,STATS.indexOf("rs1")),STATS.replace("\tn\t","\tN\t")}) {
            Files.writeString(summary,text);
            assertThrows(IOException.class,this::panel,text);
        }
        Files.writeString(summary,STATS);
        for (var text:new String[]{MAP.replace("T C","T A"),MAP.replace("20","9"),MAP.replace("rs2","rs1"),
                MAP.replace("1 rs2","23 rs2"),MAP.replace("T C","TT C")}) {
            Files.writeString(bim,text);
            assertThrows(IOException.class,this::panel,text);
        }
        Files.writeString(bim,MAP);
        Files.writeString(fam,Files.readString(fam).replace("b s","a s"));
        assertThrows(IOException.class,this::panel);
    }

    @Test void rejectsMispackedTruncatedOrInvariantGenotypes() throws Exception {
        for (byte[] data:new byte[][]{{108,27,0,0x78,2,(byte)0xe0,2},{108,27,1,0x78,2},
                {108,27,1,0x78,2,(byte)0xe0,2,1},{108,27,1,0,0,(byte)0xe0,2},
                {108,27,1,0x78,1,(byte)0xe0,2},{108,27,1,(byte)0xaa,2,(byte)0xe0,2}}) {
            Files.write(bed,data);
            assertThrows(IOException.class,this::panel);
        }
    }

    @Test void verifiesEveryModelAndReferenceCentre() throws Exception {
        var p=panel();
        Path effects=dir.resolve("weights.full.effects"), probs=dir.resolve("weights.full.probs");
        String e="Predictor A1 A2 Centre Model1 Model2\nrs1 A C 1.0 0 -1.1\nrs2 T C 1.2 2.5e-4 0.2\n";
        String q="Predictor Model1 Model2\nrs1 1 0.9\nrs2 0.1 0\n";
        Files.writeString(effects,e);
        Files.writeString(probs,q);
        MegaPrsCli.writeResults(p,2,dir,dir);
        assertEquals(e.replace(' ','\t'),Files.readString(dir.resolve("results.tsv")));
        assertEquals(q.replace(' ','\t'),Files.readString(dir.resolve("probabilities.tsv")));
        for (var bad:new String[]{e.replace("Model2","Model3"),e.replace("1.2","1.3"),
                e.replace("A C","C A"),e.replace("0.2","NaN"),e.replace("rs2","rs1"),e+"extra\n"}) {
            Files.writeString(effects,bad);
            assertThrows(IOException.class,()->MegaPrsCli.writeResults(p,2,dir,dir));
        }
        Files.writeString(effects,e);
        for (var bad:new String[]{q.replace("0.9","1.1"),q.replace("0.1","NaN"),q.substring(0,q.indexOf("rs2"))}) {
            Files.writeString(probs,bad);
            assertThrows(IOException.class,()->MegaPrsCli.writeResults(p,2,dir,dir));
        }
    }

    @Test void publishesActionableSkipAndFailWithoutWeights() throws Exception {
        for (int code:new int[]{3,2}) {
            if (code==2) Files.writeString(summary,STATS.replace("0.14","Infinity"));
            Path dest=dir.resolve("run"+code);
            var bytes=new ByteArrayOutputStream();
            try (var stream=new PrintStream(bytes)) {
                assertEquals(code,MegaPrsCli.run(new String[]{"fit","--bfile",dir.resolve("test panel").toString(),
                        "--summary",summary.toString(),"--her","0.3","--out",dest.toString()},stream,stream));
            }
            String marker=code==3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            assertTrue(Files.exists(dest.resolve("analysis-status.json")));
            assertFalse(Files.exists(dest.resolve("results.tsv")));
            assertFalse(Files.exists(dest.resolve("work")));
        }
    }
}

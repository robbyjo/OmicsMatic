/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BallgownNativeCliTest {
    @TempDir Path tmp;
    private static final String EXON_HEADER=String.join("\t",BallgownTables.EXON)+"\n";
    private static final String TX_HEADER=String.join("\t",BallgownTables.TRANSCRIPT)+"\n";
    private static final String INTRON_HEADER=String.join("\t",BallgownTables.INTRON_FIELDS)+"\n";

    private Path setup() throws Exception {
        Path samples=tmp.resolve("samples.tsv");
        Files.writeString(samples,"sample\tdirectory\nB\tb\nA\ta\n");
        for (String label:List.of("a","b")) {
            Path dir=Files.createDirectory(tmp.resolve(label));
            String first="4\tchr1\t+\t1\t10\tT4\t1\t999\tG\tGsymbol\t0.5\t"+(label.equals("b")?"9":"0")+"\n";
            String second="19\tchr1\t+\t6\t30\tT19\t2\t20\tG\tGsymbol\t1.25\t3\n";
            Files.writeString(dir.resolve("t_data.ctab"),TX_HEADER+(label.equals("b")?second+first:first+second));
            Files.writeString(dir.resolve("e_data.ctab"),EXON_HEADER
                    +"9\tchr1\t+\t1\t10\t4\t3\t3.5\t2\t.3\t1.8\t.2\n"
                    +"2\tchr1\t+\t6\t15\t8\t8\t8\t1\t.1\t.7\t.1\n"
                    +"8\tchr1\t+\t21\t30\t4\t4\t4\t1\t.1\t.7\t.1\n");
            Files.writeString(dir.resolve("e2t.ctab"),"e_id\tt_id\n2\t19\n9\t4\n8\t19\n");
            Files.writeString(dir.resolve("i_data.ctab"),INTRON_HEADER+"5\tchr1\t+\t16\t20\t2\t1\t1.5\n");
            Files.writeString(dir.resolve("i2t.ctab"),"i_id\tt_id\n5\t19\n");
        }
        return samples;
    }
    private int run(Path samples,String feature,String measure,String dir) {
        return BallgownNativeCli.run("expression",new String[]{"--samples",samples.toString(),"--feature",feature,
                "--measure",measure,"--out",tmp.resolve(dir).toString()},System.out,System.err);
    }

    @Test void exonUnionAndSummedIsoformWidthsDetermineGeneFpkm() throws Exception {
        Path samples=setup();
        assertEquals(0,run(samples,"gene","FPKM","g"));
        // Shared positive-strand bases 6 through 10 enter the denominator once.
        assertEquals(List.of("feature_id\tB\tA","G\t6.0\t2.4"),Files.readAllLines(tmp.resolve("g/expression.tsv")));
        assertTrue(Files.readString(tmp.resolve("g/features.tsv")).contains("G\t2\t25"));
        assertTrue(Files.readString(tmp.resolve("g/transcript-lengths.tsv")).contains("4\tT4\tG\t999\t10"));
        assertTrue(Files.readString(tmp.resolve("g/WARNINGS.md")).contains("length fields differ"));
    }

    @Test void oppositeAndUnstrandedExonsUseSeparateReductions() throws Exception {
        Path s=setup();
        for(String name:List.of("a","b")) {
            Path dir=tmp.resolve(name);
            Files.writeString(dir.resolve("t_data.ctab"),TX_HEADER
                    +"4\tchr1\t+\t1\t10\tT4\t1\t10\tG\tG\t1\t2\n"
                    +"19\tchr1\t-\t1\t10\tT19\t1\t10\tG\tG\t1\t4\n"
                    +"20\tchr1\t.\t1\t10\tT20\t1\t10\tG\tG\t1\t9\n");
            Files.writeString(dir.resolve("e_data.ctab"),EXON_HEADER
                    +"9\tchr1\t+\t1\t10\t1\t1\t1\t1\t0\t1\t0\n"
                    +"2\tchr1\t-\t1\t10\t1\t1\t1\t1\t0\t1\t0\n"
                    +"8\tchr1\t*\t1\t10\t1\t1\t1\t1\t0\t1\t0\n");
            Files.writeString(dir.resolve("e2t.ctab"),"e_id\tt_id\n2\t19\n9\t4\n8\t20\n");
        }
        assertEquals(0,run(s,"gene","FPKM","strand"));
        assertEquals("G\t5.0\t5.0",Files.readAllLines(tmp.resolve("strand/expression.tsv")).get(1));
        assertTrue(Files.readString(tmp.resolve("strand/features.tsv")).contains("G\t3\t30"));
    }

    @Test void numericIdsAreSortedAndSamplesAlignedInManifestOrder() throws Exception {
        Path s=setup();
        assertEquals(0,run(s,"transcript","FPKM","tx"));
        assertEquals(List.of("feature_id\tB\tA","4\t9.0\t0.0","19\t3.0\t3.0"),Files.readAllLines(tmp.resolve("tx/expression.tsv")));
        assertEquals(0,run(s,"exon","cov_sd","exons"));
        assertEquals("2\t0.1\t0.1",Files.readAllLines(tmp.resolve("exons/expression.tsv")).get(1));
        assertEquals(0,run(s,"intron","mrcount","introns"));
        assertEquals("5\t1.5\t1.5",Files.readAllLines(tmp.resolve("introns/expression.tsv")).get(1));
        assertEquals(2,run(s,"gene","cov","bad-measure"));
        assertFalse(Files.exists(tmp.resolve("bad-measure/expression.tsv")));
    }

    @Test void changingExonLinkOrReusingNumericIdsAcrossAssembliesFails() throws Exception {
        Path s=setup();
        Path links=tmp.resolve("a/e2t.ctab");
        Files.writeString(links,Files.readString(links).replace("9\t4","2\t4"));
        assertEquals(2,run(s,"gene","FPKM","cross"));
        assertFalse(Files.exists(tmp.resolve("cross/expression.tsv")));
        Path tx=tmp.resolve("a/t_data.ctab");
        Files.writeString(tx,Files.readString(tx).replace("T19","different"));
        assertEquals(2,run(s,"transcript","cov","cross-tx"));
        assertTrue(Files.readString(tmp.resolve("cross-tx/WARNINGS.md")).contains("shared annotation"));
    }

    @Test void unavailableInputIsSkippedAndMissingMeasurementsPropagate() throws Exception {
        Path s=setup();
        Path a=tmp.resolve("a/t_data.ctab");
        Files.writeString(a,Files.readString(a).replace("\t1.25\t3\n","\t1.25\tNA\n"));
        assertEquals(0,run(s,"gene","FPKM","missing-measure"));
        assertEquals("G\t6.0\tNA",Files.readAllLines(tmp.resolve("missing-measure/expression.tsv")).get(1));
        Files.delete(a);
        assertEquals(3,run(s,"transcript","FPKM","missing-file"));
        assertFalse(Files.exists(tmp.resolve("missing-file/expression.tsv")));
        Files.writeString(s,"sample\tdirectory\nrepeat\tb\nother\tb\n");
        assertEquals(2,run(s,"exon","cov","repeat-path"));
    }
}

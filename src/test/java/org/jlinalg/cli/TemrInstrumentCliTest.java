/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TemrInstrumentCliTest {
    @TempDir Path dir;

    private void panel() throws Exception {
        Files.writeString(dir.resolve("ref.fam"),"F A 0 0 1 -9\nF B 0 0 1 -9\nF C 0 0 2 -9\nF D 0 0 2 -9\n");
        Files.writeString(dir.resolve("ref.bim"),"1 one 0 10 A C\n1 two 0 20 A C\n2 three 0 15 A C\n");
        // Four founders with dosages 2, 2, 0, 0 for each marker.
        Files.write(dir.resolve("ref.bed"),new byte[]{0x6c,0x1b,1,(byte)0xf0,(byte)0xf0,(byte)0xf0});
    }

    private int run(String data, String scale, String label) throws Exception {
        Path input = dir.resolve(label+".tsv");
        Files.writeString(input,"chrom\tpos\tsnp\tA\tB\n"+data);
        String[] args = {"--associations",input.toString(),"--populations","A,B","--target","A",
                "--bfile",dir.resolve("ref").toString(),"--window-kb","1000","--build","GRCh37",
                "--scale",scale,"--out",dir.resolve(label).toString()};
        try (var silent = new PrintStream(OutputStream.nullOutputStream())) {
            return TemrInstrumentCli.run(args,silent,silent);
        }
    }

    @Test void unionRankingClumpsByTargetAndRecordsMissingInputs() throws Exception {
        panel();
        String data = "1\t10\tone\t1e-10\t0.05\n1\t20\ttwo\t1e-9\t0.5\n"
                +"1\t30\tabsent\t0.5\t1e-12\n1\t40\tpartial\t1e-20\tNA\n"
                +"1\t50\tboundary\t5e-8\t1\n2\t15\tthree\t0.9\t1e-9\n";
        assertEquals(0,run(data,"p","fit"));
        var ranked = Files.readAllLines(dir.resolve("fit/ranking.tsv"));
        assertEquals(5,ranked.size());
        String[] first = ranked.get(1).split("\t"); assertEquals("one",first[1]);
        assertEquals(8.4269150717805683,Double.parseDouble(first[5]),1e-12);
        assertEquals(16.449897377180463,Double.parseDouble(first[7]),1e-11);
        var kept = Files.readAllLines(dir.resolve("fit/instruments.tsv"));
        assertEquals(3,kept.size());
        assertTrue(kept.get(1).startsWith("one\t"));
        assertTrue(kept.get(2).startsWith("three\t"));
        String ex = Files.readString(dir.resolve("fit/exclusions.tsv"));
        assertTrue(ex.contains("absent\tABSENT_FROM_REFERENCE"));
        assertTrue(ex.contains("partial\tINCOMPLETE_POPULATIONS"));
        assertTrue(ex.contains("\tone\t1.0\t0"));
        assertTrue(Files.isRegularFile(dir.resolve("fit/WARNINGS.md")));
    }

    @Test void retainedReferenceQcCountsFoundersAndDistinguishesMissingFromMonomorphic() throws Exception {
        Files.writeString(dir.resolve("ref.fam"),"F A 0 0 1 -9\nF B 0 0 2 -9\nF C 0 0 1 -9\nF D A B 2 -9\n");
        Files.writeString(dir.resolve("ref.bim"),"1 mono 0 10 A C\n2 poly 0 10 G T\n"
                +"3 missing 0 10 C G\n4 het 0 10 T A\n5 lone 0 10 A G\n");
        Files.write(dir.resolve("ref.bed"),new byte[]{0x6c,0x1b,1,(byte)0xd0,0x78,0x15,(byte)0xea,0x16});
        String[] ids={"mono","poly","missing","het","lone"};
        StringBuilder input=new StringBuilder();
        for (int i=0;i<ids.length;i++)
            input.append(i+1).append("\t10\t").append(ids[i]).append("\t1e-").append(20-i).append("\t1\n");
        assertEquals(0,run(input.toString(),"p","qc"));
        var kept=Files.readAllLines(dir.resolve("qc/instruments.tsv"));
        assertEquals(java.util.List.of(ids),kept.stream().skip(1).map(s->s.split("\t")[0]).toList());
        var qc=Files.readAllLines(dir.resolve("qc/reference-qc.tsv"));
        assertEquals(6,qc.size());
        assertEquals("mono\t1\t10\tA\t3\t2\t1\tA\tC\t4\t0\t2\t0\t0\tfalse\tMONOMORPHIC",qc.get(1));
        assertEquals("poly\t2\t10\tA\t3\t3\t0\tG\tT\t3\t3\t1\t1\t1\ttrue\tPOLYMORPHIC",qc.get(2));
        assertEquals("missing\t3\t10\tA\t3\t0\t3\tC\tG\t0\t0\t0\t0\t0\tNA\tNO_CALLS",qc.get(3));
        assertEquals("het\t4\t10\tA\t3\t3\t0\tT\tA\t3\t3\t0\t3\t0\ttrue\tCONSTANT_HETEROZYGOUS",qc.get(4));
        assertEquals("lone\t5\t10\tA\t3\t1\t2\tA\tG\t1\t1\t0\t1\t0\ttrue\tSINGLE_CALLED_FOUNDER",qc.get(5));
        assertTrue(Files.readString(dir.resolve("qc/WARNINGS.md")).contains("1 are monomorphic"));
    }

    @Test void logScaleOrdersTwoUnderflowedProbabilities() throws Exception {
        panel();
        assertEquals(0,run("1\t10\tone\t130\t130\n1\t20\ttwo\t125\t125\n","neglog10","extreme"));
        var rows = Files.readAllLines(dir.resolve("extreme/ranking.tsv"));
        String[] first=rows.get(1).split("\t"),second=rows.get(2).split("\t");
        assertEquals("one",first[1]);
        assertEquals(0,Double.parseDouble(first[6]));
        assertEquals(0,Double.parseDouble(second[6]));
        assertTrue(Double.parseDouble(first[7])>Double.parseDouble(second[7]));
    }

    @Test void missingPanelSkipsAndBuildConflictFailsWithoutResults() throws Exception {
        assertEquals(3,run("1\t10\tone\t1e-9\t0.5\n","p","no-panel"));
        panel();
        assertEquals(2,run("1\t11\tone\t1e-9\t0.5\n","p","wrong-pos"));
        assertFalse(Files.exists(dir.resolve("wrong-pos/instruments.tsv")));
        assertEquals(2,run("1\t10\tone\t0\t0.5\n","p","zero"));
    }
}

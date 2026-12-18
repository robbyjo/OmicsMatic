/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ShimaoCliTest {
    @TempDir Path dir;
    private static final String CALLS = "accession\t100\t101\t102\t103\n"
            + "D\t1\t1\t1\t.\nA\t0\t0\t0\t4\nB\t0\t1\t1\t.\nC\t1\t0\t1\t0\n";
    private static final String LABELS = "accession\tcurrent\tprevious\n"
            + "C\tB4a\t.\nD\tB4a\tB4a\nA\tR+16189\tR#\nB\tR+16189\tR#\n";

    private Path run(int code, String calls, String labels, String... more) throws Exception {
        Path path=dir.resolve(UUID.randomUUID().toString());
        Path a=dir.resolve("x.tsv.gz"), b=dir.resolve("y.tsv");
        if (calls!=null) try (var gz=new GZIPOutputStream(Files.newOutputStream(a))) {
            gz.write(calls.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Files.writeString(b,labels);
        var args=new ArrayList<>(List.of("tree","--calls",a.toString(),"--labels",b.toString(),"--out",path.toString()));
        args.addAll(Arrays.asList(more));
        var log=new ByteArrayOutputStream();
        var err=new PrintStream(log);
        assertEquals(code,ShimaoCli.run(args.toArray(String[]::new),err,err),log::toString);
        assertTrue(Files.readString(path.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        assertTrue(Files.exists(path.resolve("manifest.yaml")));
        assertFalse(Files.exists(path.resolve("run")));
        if (code!=0) {
            assertFalse(Files.exists(path.resolve("tree.nwk")));
            assertFalse(Files.exists(path.resolve("search.tsv")));
            String marker = code==3 ? "SKIP3" : "FAIL2";
            assertTrue(Files.readString(path.resolve("WARNINGS.md")).contains(marker));
            assertTrue(log.toString().contains(marker));
        }
        return path;
    }

    @Test void integerFitchCostsAndTies() throws Exception {
        Path p=run(0,CALLS,LABELS);
        assertTrue(Files.readString(p.resolve("search.tsv")).contains("4\t4\t2\t2\tascending\texhaustive\t5\t0\t5\t1"));
        var sites=Files.readAllLines(p.resolve("sites.tsv"));
        assertEquals(5,sites.size());
        assertEquals("103\t2\tfalse\t1\t1\t0",sites.get(4));
        assertTrue(Files.readString(p.resolve("tips.tsv")).contains("R+16189"));
        assertTrue(Files.readString(p.resolve("tips.tsv")).contains("R#"));
        assertEquals(9,Files.readAllLines(p.resolve("tips.tsv")).size());
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("mtPhyl"));
    }

    @Test void labelsCannotAffectTopology() throws Exception {
        Path a=run(0,CALLS,LABELS);
        Path b=run(0,CALLS,LABELS.replace("B4a","unrelated").replace("R#","B4a5*"));
        for (String f:List.of("tree.nwk","search.tsv","sites.tsv"))
            assertEquals(-1,Files.mismatch(a.resolve(f),b.resolve(f)));
        assertNotEquals(-1,Files.mismatch(a.resolve("groups.tsv"),b.resolve("groups.tsv")));
    }

    @Test void accessionOrderAndSharedGroupSplit() throws Exception {
        String x=CALLS.replace("B\t0\t1","B\t0\t0").replace("C\t1\t0","C\t1\t1");
        Path a=run(0,x,LABELS,"--order","descending");
        assertTrue(Files.readString(a.resolve("groups.tsv")).contains("current\tB4a\t2\t1\t0"));
        assertTrue(Files.readString(a.resolve("tips.tsv")).contains("current\tA\t4\tR+16189\t1\tB4a|R+16189\t0"));
        assertTrue(Files.readString(a.resolve("search.tsv")).contains("descending"));
        assertTrue(Files.readString(a.resolve("labels.tsv")).contains("previous\t3\t2\t1\t2"));
    }

    @Test void noSplit() throws Exception {
        Path p=run(0,"accession\t100\nA\t0\nB\t0\nC\t1\nD\t0\n",LABELS);
        assertTrue(Files.readString(p.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertFalse(Files.exists(p.resolve("tree.nwk")));
    }

    @Test void rejectMissingAndBadSite() throws Exception {
        run(3,null,LABELS);
        for(String s:List.of("0100","0","16570","101","unknown",""))
            run(2,CALLS.replace("100",s),LABELS);
    }

    @Test void rejectInconsistentStateOrIdentity() throws Exception {
        for(String s:List.of("-1","NA","5","01","3.0",""))
            run(2,CALLS.replace("A\t0","A\t"+s),LABELS);
        run(2,CALLS.replace("D\t1\t1\t1","D\t.\t.\t."),LABELS);
        run(2,CALLS.replace("C\t1","D\t1"),LABELS);
        run(2,CALLS.replace("D\t","D;\t"),LABELS);
        run(2,CALLS,LABELS.replace("A\t","extra\t"));
    }

    @Test void rejectInvalidLabels() throws Exception {
        run(2,CALLS,LABELS.replace("R#","A|B"));
        run(2,CALLS,LABELS.replace("B4a"," B4a"));
        run(2,CALLS,LABELS.replace("previous","current"));
        run(2,CALLS,LABELS,"--order","random");
    }

    @Test void postfitUnknownsPreserved() throws Exception {
        Path p=run(0,CALLS,"accession\tcheck\nB\t.\nA\t.\nD\t.\nC\t.\n");
        assertTrue(Files.readString(p.resolve("labels.tsv")).contains("check\t0\t0\t0\t0\t0\t0"));
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("Insufficient"));
        assertTrue(Files.readString(p.resolve("tips.tsv")).contains("\t.\t0\t.\tNA"));
    }
}

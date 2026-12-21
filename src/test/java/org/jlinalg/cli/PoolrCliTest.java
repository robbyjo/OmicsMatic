/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PoolrCliTest {
    @TempDir Path tmp;

    private Path run(int code, String... args) throws IOException {
        var root=tmp.resolve(UUID.randomUUID().toString());
        var a=new ArrayList<>(List.of("poolr"));
        a.addAll(List.of(args));
        a.addAll(List.of("--out",root.toString(),"--no-config","--no-log"));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,StandardCharsets.UTF_8)) {
            assertEquals(code,JLinAlgCli.run(a.toArray(String[]::new),stream,stream),log::toString);
        }
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(log.toString().contains(marker));
            assertTrue(Files.readString(root.resolve("WARNINGS.md")).contains(marker));
            try (var files=Files.list(root)) {
                assertFalse(files.anyMatch(p->p.toString().endsWith(".tsv")));
            }
        }
        assertFalse(Files.exists(Path.of(root+".log")));
        return root;
    }

    private String input(String text) throws IOException {
        return Files.writeString(tmp.resolve(UUID.randomUUID()+".tsv"),text).toString();
    }

    @Test void strictStudyCutoffsPreserveReportedAndRoundedInterpretations() throws IOException {
        var dir=run(0,"r049","--hits",input("x\tpv\nbetween\t2.79e-9\nprinted\t2.8e-9\ngenome\t5e-8\nsmall\t2e-9\n"),
                "--p","pv");
        assertEquals(List.of("x\tpv\tgenome_wide\tsuggestive\tstudy_reported\tstudy_printed",
                "between\t2.79e-9\t1\t1\t0\t1","printed\t2.8e-9\t1\t1\t0\t0",
                "genome\t5e-8\t0\t1\t0\t0","small\t2e-9\t1\t1\t1\t1"),Files.readAllLines(dir.resolve("hits.tsv")));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("38-trait"));
        assertFalse(Files.exists(dir.resolve("spectrum.tsv")));
    }

    @Test void suppliedCountUsesSpecifiedFamilyAlpha() throws IOException {
        var dir=run(0,"threshold","--count","13","--genome","0.05","--suggestive","0.1");
        var row=Files.readAllLines(dir.resolve("effective-tests.tsv")).get(1).split("\t");
        assertEquals("supplied",row[0]);
        assertEquals(.05/13,Double.parseDouble(row[5]));
        assertEquals("NA",row[6]);
        run(2,"threshold","--count","0");
        run(2,"threshold","--count","3","--genome","0");
    }

    @Test void releaseSpecificCountsAndTuning() throws IOException {
        String matrix=input("trait\tA\tB\nA\t1\t0\nB\t0\t1\n");
        var current=run(0,"meff","--matrix",matrix,"--method","all","--gao","0.5","--chen","2");
        List<String> rows=Files.readAllLines(current.resolve("effective-tests.tsv"));
        assertEquals(6,rows.size());
        assertTrue(rows.stream().anyMatch(x->x.startsWith("gao\t0.5\t2.0\t2.0\t")));
        assertTrue(rows.stream().anyMatch(x->x.startsWith("chen\t2.0\t2.0\t2.0\t")));
        var old=run(0,"meff","--matrix",matrix,"--method","all","--release","1.1-1");
        assertEquals(5,Files.readAllLines(old.resolve("effective-tests.tsv")).size());
        run(2,"meff","--matrix",matrix,"--method","chen","--release","1.1-1");
        run(2,"meff","--matrix",matrix,"--method","nyholt","--gao",".5");
        run(2,"meff","--matrix",matrix,"--method","gao","--gao","1");
        run(2,"meff","--matrix",matrix,"--method","chen","--chen","0.1");
        run(2,"meff","--matrix",matrix,"--method","all","--release","unknown");
    }

    @Test void pearsonRoundtrip() throws IOException {
        String traits=input("id\ttrait\tB\na\t1\t2\nb\t3\t4\nc\t6\t1\nd\tNA\t3\n");
        var dir=run(0,"meff","--traits",traits,"--missing","complete","--method","all");
        assertEquals("trait\t3\t3",Files.readAllLines(dir.resolve("observations.tsv")).get(1));
        var next=run(0,"meff","--matrix",dir.resolve("correlations.tsv").toString(),"--method","all");
        for (String f:List.of("spectrum.tsv","effective-tests.tsv"))
            assertEquals(-1,Files.mismatch(dir.resolve(f),next.resolve(f)));
        run(2,"meff","--traits",traits,"--method","liji");
    }

    @Test void negativeSpectrumAndInvalidHits() throws IOException {
        var spec=input("eigenvalue\n0.4\n-0.2\n2.8\n");
        var dir=run(0,"meff","--eigen",spec,"--method","all");
        var w=Files.readString(dir.resolve("WARNINGS.md"));
        assertTrue(w.contains("negative eigenvalues") && w.contains("Galwey"));
        assertEquals(5,Files.readAllLines(dir.resolve("effective-tests.tsv")).size());
        run(2,"meff","--eigen",spec,"--method","chen");
        run(2,"meff","--eigen",spec,"--method","gao","--hits",input("p\n0.1\n1.01\n"));
        run(2,"meff","--eigen",spec,"--method","gao","--p","bad");
        run(3,"meff","--matrix",tmp.resolve("absent").toString(),"--method","liji");
    }
}

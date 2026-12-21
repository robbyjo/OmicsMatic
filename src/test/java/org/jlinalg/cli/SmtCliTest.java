/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SmtCliTest {
    @TempDir Path tmp;

    private Path file(String name,String data) throws IOException {
        return Files.writeString(tmp.resolve(name),data);
    }

    private Path run(int status,String... options) throws IOException {
        Path d=tmp.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of("smtpred"));
        args.addAll(List.of(options));
        args.addAll(List.of("--out",d.toString(),"--no-config","--no-log"));
        var log=new ByteArrayOutputStream();
        try (var out=new PrintStream(log)) {
            assertEquals(status,JLinAlgCli.run(args.toArray(String[]::new),out,out),log::toString);
        }
        if (status!=0) {
            String marker=status==3?"SKIP3":"FAIL2";
            assertTrue(log.toString().contains(marker));
            assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains(marker));
            try (var files=Files.list(d)) {
                assertFalse(files.anyMatch(p->p.getFileName().toString().startsWith("multi_trait")
                        || p.getFileName().toString().startsWith("ldsc_")));
            }
        }
        return d;
    }

    private String profiles() throws IOException {
        String start=" FID IID PHENO CNT CNT2 SCORESUM\n";
        return file("A.profile",start+"1 1 -9 2 1 3\n1 2 -9 2 1 1\n")+","
                +file("B.profile",start+"1 1 -9 2 1 2\n1 2 -9 2 1 4\n");
    }

    @Test void namedFilesRespectOrderAndBothDirections() throws IOException {
        file("ldsc_ns.txt","B 3000\nA 5000\n");
        file("ldsc_h2s.txt","A .25 .02\nB .4 .03\n");
        file("ldsc_rgs.txt","B A -.3 .12 .2\n");
        String pair=profiles();
        Path a=run(0,"scores","--files",pair,"--params",tmp.toString(),"--all-traits","true");
        Path b=run(0,"scores","--files",pair,"--n","5000,3000","--h2",".25,.4","--rg","-.3");
        var all=Files.readAllLines(a.resolve("multi_trait.score"));
        var one=Files.readAllLines(b.resolve("multi_trait.score"));
        assertEquals("FID\tIID\tA\tB",all.get(0));
        assertEquals("FID\tIID\tA",one.get(0));
        assertEquals(3,all.size());
        for (int i=1;i<3;i++) assertTrue(all.get(i).startsWith(one.get(i)+"\t"));
        assertEquals(3,Files.readAllLines(a.resolve("multi_trait.weights")).size());
        assertEquals(2,Files.readAllLines(b.resolve("multi_trait.weights")).size());
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("SCORESUM"));
    }

    @Test void betasAndWeightsOnly() throws IOException {
        String h="SNP A1 A2 BETA\n";
        String pair=file("A.txt",h+"a T C 1\nb A T 2\n")+","+file("B.txt",h+"b A T 3\na T C 1\n");
        Path a=run(0,"betas","--files",pair,"--mode","blup","--h2",".2,.3","--n","1000,2000","--rg",".4");
        Path b=run(0,"weights","--traits","A,B","--mode","blup","--h2",".2,.3","--n","1000,2000","--rg",".4");
        assertEquals(-1,Files.mismatch(a.resolve("multi_trait.weights"),b.resolve("multi_trait.weights")));
        assertTrue(Files.readString(a.resolve("multi_trait.beta")).startsWith("snpid\tA1\tA\na\tT\t"));
        assertFalse(Files.exists(b.resolve("multi_trait.beta")));
    }

    @Test void medianSamplingUsesUnfilteredRows() throws IOException {
        Path p=file("summary","SNP N\na 10\n"+"b 20\n".repeat(49)+"c 30\n".repeat(50)+"d 500\n");
        assertEquals(25,SmtLdsc.median(p,false));
        assertEquals(30,SmtLdsc.median(p,true));
        assertThrows(IOException.class,()->SmtLdsc.median(file("bad","SNP N\ns 1\nz NA\n"),true));
    }

    @Test void missingCorrelationNeverSilentlyReplaced() throws IOException {
        String h="Reading summary statistics from d/%s.sumstats.gz ...\nTotal Observed scale h2: .3 (.01)\n"
                +"p1 p2 rg se z p h2_obs h2_obs_se h2_int h2_int_se gcov_int gcov_int_se\n"
                +"d/%s.sumstats.gz d/%s.sumstats.gz 1 .1 10 0 .3 .01 1 .01 .01 .02\n";
        String logs=file("A.log",h.formatted("A","A","A"))+","+file("B.log",h.formatted("B","B","B"));
        run(2,"extract","--logs",logs,"--n","50,60");
        Path scenario=run(0,"extract","--logs",logs,"--n","50,60","--simulation-rg","0.1");
        assertTrue(Files.readString(scenario.resolve("ldsc_rgs.txt")).contains("A\tB\t0.1\t0.1\t0.005"));
        Path scores=run(0,"scores","--files",profiles(),"--params",scenario.toString());
        assertTrue(Files.readString(scores.resolve("WARNINGS.md")).contains("SIMULATION ONLY"));
        assertTrue(Files.exists(scores.resolve("SIMULATION_ONLY.txt")));
    }

    @Test void noOutputForMissingOrInvalidPrerequisites() throws IOException {
        String files=profiles();
        run(3,"scores","--files",files,"--params",tmp.resolve("absent").toString());
        run(3,"ldsc","--files",files,"--n","100,200","--python","python","--ldsc-dir",tmp.toString());
        run(2,"scores","--files",files,"--traits","A,A","--params",tmp.toString());
        run(2,"scores","--files",files,"--n","5000,3000","--h2",".25,.4","--rg","1,2");
        run(2,"scores","--files",files,"--mode","ols","--meff","1000");
        run(2,"weights","--traits","A,B","--params",tmp.toString(),"--n","1,2");
        file("ldsc_ns.txt","A 2\nB 3\n");
        file("ldsc_h2s.txt","A .2\nB .3\n");
        file("ldsc_rgs.txt","A B .4\nB A .2\n");
        run(2,"scores","--files",files,"--params",tmp.toString());
    }
}

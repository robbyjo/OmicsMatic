/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyEvidenceTest {
    @TempDir Path tmp;
    private Path input,dir;
    @BeforeEach void setup() throws IOException {
        var random=new Random(531);
        var text=new StringBuilder("id\texposure\tmediator\toutcome\tage\n");
        for (int i=0;i<120;i++) {
            double age=random.nextGaussian(),x=random.nextGaussian();
            double m=x*0.7+age+random.nextGaussian();
            double y=0.8*m+age+random.nextGaussian();
            text.append(i+"\t"+x+"\t"+m+"\t"+y+"\t"+age+"\n");
        }
        input=Files.writeString(tmp.resolve("measure.tsv"),text);
    }
    private void run(int expected,String op,String... flags) throws IOException {
        dir=tmp.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of(op,"--input",input.toString(),"--out",dir.toString()));
        args.addAll(List.of(flags));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(expected,StudyStatsCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        }
        assertEquals(expected==0,Files.exists(dir.resolve("results.tsv")));
        if (expected!=0) assertTrue(log.toString().contains(expected==3?"SKIP3":"FAIL2"));
    }
    @Test void nestedMultipleEffects() throws IOException {
        run(0,"car","--outcome","outcome","--add","mediator,exposure","--adjust","age");
        String[] row=Files.readAllLines(dir.resolve("anova.tsv")).get(1).split("\t");
        assertEquals("2",row[3]);
        assertEquals("116",row[4]);
        double rss0=Double.parseDouble(row[1]),rss=Double.parseDouble(row[2]);
        assertEquals((rss0/rss-1)*58,Double.parseDouble(row[5]),1e-12);
        assertTrue(Double.parseDouble(row[6])<0.01);
        run(2,"car","--outcome","outcome","--add","age","--adjust","age");
    }
    @Test void mediationRepeatAndContrast() throws IOException {
        run(0,"mediation","--sims","50","--adjust","age");
        var draws=Files.readAllLines(dir.resolve("draws.tsv"));
        assertEquals(51,draws.size());
        assertFalse(Files.exists(dir.resolve("bootstrap-index.bin")));
        run(0,"mediation","--sims","50","--adjust","age");
        assertEquals(draws,Files.readAllLines(dir.resolve("draws.tsv")));
        run(0,"mediation","--sims","50","--adjust","age","--treat","-2");
        var other=Files.readAllLines(dir.resolve("draws.tsv"));
        for (int i=1;i<other.size();i++) for (int a=1;a<5;a++)
            assertEquals(Double.parseDouble(draws.get(i).split("\t")[a])*(a==4?1:-2),
                         Double.parseDouble(other.get(i).split("\t")[a]),1e-12);
    }
    @Test void failedFit() throws IOException {
        run(2,"mediation","--sims","1");
        run(2,"mediation","--control","1");
        Files.writeString(input,"exposure\tmediator\toutcome\n1\t1\t0\n1\t2\t2\n1\t3\t0\n1\t4\t1\n");
        run(2,"mediation");
        assertFalse(Files.exists(dir.resolve("draws.tsv")));
    }
    @Test void unavailableR() throws IOException {
        for (String op:List.of("mclust","nbclust","clustimpute","factoextra"))
            run(3,op,"--rscript",tmp.resolve("missing").toString());
        Files.writeString(input,Files.readString(input).replace("exposure\tmediator\toutcome\tage","outcome\tenvironment\tadditive\tinteraction"));
        run(3,"gxeprs");
        run(2,"gxeprs","--family","poisson");
    }
    @Test void matrixValidation() throws IOException {
        run(2,"nbclust","--max-clusters","3");
        run(2,"clustimpute","--clusters","120");
        run(2,"gxeprs");
        Files.writeString(input,"id\tx\ty\nA\t1\tNA\nB\t5\t1\nC\t4\t5\n");
        run(2,"factoextra");
        run(3,"clustimpute","--clusters","2");
        Files.writeString(input,"A\t5\t2\n",StandardOpenOption.APPEND);
        run(2,"clustimpute","--clusters","2");
    }
}

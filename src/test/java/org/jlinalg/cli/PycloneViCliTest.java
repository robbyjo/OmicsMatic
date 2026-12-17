/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PycloneViCliTest {
    @TempDir Path tmp;
    private static final String HEADER="chromosome\tmutation_id\tsample_id\tref_counts\talt_counts\tmajor_cn\tminor_cn\tnormal_cn\ttumour_content";
    private static final String A="chr1\tm1\tt0\t90\t10\t1\t1\t2\t0.75";
    private static final String B="1\tm1\tt1\t50\t50\t2\t0\t2\t0.9";
    private Path check(String name,String body,int expected,String... args) throws IOException {
        Path dest=tmp.resolve(name);
        Path input=Files.writeString(tmp.resolve(name+".tsv"),body+"\n");
        var cmd=new ArrayList<>(List.of(args.length==0 ? "prepare" : "fit","--input",input.toString(),"--out",dest.toString()));
        cmd.addAll(Arrays.asList(args));
        var errors=new ByteArrayOutputStream();
        int code=PycloneViCli.run(cmd.toArray(String[]::new),System.out,new PrintStream(errors));
        assertEquals(expected,code,errors.toString());
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (code!=0) {
            String marker=(expected==3 ? "SKIP3" : "FAIL2");
            assertTrue(errors.toString().contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            for (String file : List.of("input.tsv","fit.h5","results.tsv","work"))
                assertFalse(Files.exists(dest.resolve(file)));
        }
        return dest;
    }

    @Test void filtersWholeMutationsAndKeepsPurity() throws Exception {
        Path out=check("prepare",String.join("\n",HEADER,A,B,
                A.replace("chr1\tm1","chrX\tm2"),B.replace("1\tm1","Y\tm3"),
                B.replace("m1","m4"),A.replace("m1","m5"),
                B.replace("m1","m5").replace("\t2\t0\t2","\t0\t0\t2")),0);
        assertEquals(List.of("mutation_id\tchromosome\treason","m2\tX\tsex_chromosome",
                "m3\tY\tsex_chromosome","m4\t1\tmissing_sample","m5\t1\tzero_major_cn"),
                Files.readAllLines(out.resolve("excluded.tsv")));
        assertEquals(List.of("mutation_id\tsample_id\tref_counts\talt_counts\tmajor_cn\tminor_cn\tnormal_cn\ttumour_content\terror_rate",
                "m1\tt0\t90\t10\t1\t1\t2\t0.75\t0.001","m1\tt1\t50\t50\t2\t0\t2\t0.9\t0.001"),
                Files.readAllLines(out.resolve("input.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Excluded 4"));
    }

    @Test void explicitErrorAndZeroDepthArePreserved() throws Exception {
        Path out=check("zero",String.join("\n",HEADER+"\terror_rate",A.replace("90\t10","0\t0")+"\t0.02",B+"\t0.03"),0);
        assertTrue(Files.readAllLines(out.resolve("input.tsv")).get(1).endsWith("0\t0\t1\t1\t2\t0.75\t0.02"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero-depth"));
    }

    @Test void noInvalidFitPublished() throws Exception {
        String table=String.join("\n",HEADER,A,B);
        check("duplicate",table+"\n"+A,2);
        check("purity",table+"\n"+A.replace("m1","m2").replace("0.75","0.8"),2);
        check("cn",table.replace("2\t0\t2","1\t2\t2"),2);
        check("depth",table.replace("90","-1"),2);
        check("nan",table.replace("0.75","NaN"),2);
        check("chrom",table.replace("chr1","22"),2);
        check("noOverlap",table.replace("m1\tt1","m2\tt1"),2);
        check("one",HEADER+"\n"+A,2);
        check("seed",table,2,"--python","python","--seed","-1");
        check("unavailable",table,3,"--python",tmp.resolve("absent.exe").toString());
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyHumanTest {
    @TempDir Path tmp;
    Path dest;
    private static final String[] VAR={"--outcome","trait","--genotype","g"};
    private static final String[] META={"--effect","beta","--se","se","--id","study"};
    private static final String V="g|trait;0|0;0|1;0|2;1|0;1|2;1|4;2|0;2|3;2|6;";
    private static final String MR="variant|beta_x|beta_y|se_y;a|.2|.1|.05;b|.4|.2|.05;c|.5|.25|.05;";
    private static final String LD="id|a|b|c;a|1|0|0;b|0|1|0;c|0|0|1;";

    private int invoke(String op, String data, String... opts) throws IOException {
        Path input=tmp.resolve(UUID.randomUUID()+".tsv");
        if (data!=null) Files.writeString(input,data.replace('|','\t').replace(';','\n'));
        dest=tmp.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of(op,"--input",input.toString(),"--out",dest.toString()));
        args.addAll(List.of(opts));
        var log=new ByteArrayOutputStream();
        int status;
        try (var sink=new PrintStream(log)) {
            status=StudyStatsCli.run(args.toArray(String[]::new),sink,sink);
        }
        if (status!=0) {
            assertTrue(log.toString().contains(status==3 ? "SKIP3" : "FAIL2"),log.toString());
            assertFalse(Files.exists(dest.resolve("results.tsv")));
        }
        return status;
    }

    private double value(int row,int col) throws IOException {
        return Double.parseDouble(Files.readAllLines(dest.resolve("results.tsv")).get(row).split("\t")[col]);
    }

    @Test void deviationAndOmnibusTestsDiffer() throws Exception {
        assertEquals(0,invoke("vqtl",V,VAR));
        assertEquals(6.0/7,value(1,1),1e-12);
        assertEquals(2.0/3,value(1,5),1e-12);
        assertEquals(7,value(1,8));
        assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
        assertEquals(4,Files.readAllLines(dest.resolve("genotypes.tsv")).size());
    }

    @Test void varianceDataMustBeComplete() throws Exception {
        for (String data : List.of(V.replace("2|6","1.5|6"),V.replace("2|3;2|6;",""),
                V.replace("1|0","1|NA"),"g|trait;0|1;0|1;1|2;1|2;2|3;2|3;"))
            assertEquals(2,invoke("vqtl",data,VAR));
        assertEquals(2,invoke("vqtl",V,"--outcome","trait","--genotype","g","--adjust","g"));
        assertEquals(2,invoke("vqtl",V.replace(";","|1;").replace("trait|1","trait|x"),
                "--outcome","trait","--genotype","g","--adjust","x"));
    }

    @Test void separateContrastsAndBoundaryReml() throws Exception {
        assertEquals(0,invoke("pair-meta","trait|study|beta|se;a|1|1|1;b|1|2|1;b|2|2|1;a|2|5|1;",
                "--effect","beta","--se","se","--id","study","--by","trait"));
        assertEquals(3,value(1,2),1e-14);
        assertEquals(7,value(2,8),1e-14);
        assertEquals(2,value(2,3),1e-14);
        assertEquals(0,value(4,8));
        assertEquals(Math.sqrt(.5),value(4,3),1e-14);
    }

    @Test void noPoolingDuplicateOrUnpairedCohorts() throws Exception {
        for (String extra : List.of("","a|3|4;","b|1|1;c|1|1;","b|1|0;"))
            assertEquals(2,invoke("pair-meta","study|beta|se;a|1|1;"+extra,META));
    }

    private int mr(String input, String matrix) throws IOException {
        var path=Files.createTempFile(tmp,"ld",".tsv");
        Files.writeString(path,matrix.replace('|','\t').replace(';','\n'));
        return invoke("mr-pca",input,"--ld",path.toString());
    }

    @Test void pcaProjectsAllVariantsBeforeIvw() throws Exception {
        assertEquals(0,mr(MR,LD));
        assertEquals(3,value(1,0));
        assertEquals(2,value(1,1));
        assertEquals(.5,value(1,2),1e-12);
        assertTrue(value(1,3)>0);
        assertEquals(4,Files.readAllLines(dest.resolve("components.tsv")).size());
    }

    @Test void invalidOrMisalignedCorrelationsFail() throws Exception {
        for (String bad : List.of(LD.replace("a|b|c","b|a|c"),LD.replace("b|0|1","b|.4|1"),
                LD.replace("c|0|0|1;",""),"id|a|b|c;a|1|.9|.9;b|.9|1|-.9;c|.9|-.9|1;"))
            assertEquals(2,mr(MR,bad));
        assertEquals(2,mr(MR.replace("b|.4","a|.4"),LD));
        assertEquals(2,mr(MR.replace(".05","0"),LD));
        assertEquals(2,mr(MR.replace("|.2|","|0|").replace("|.4|","|0|").replace("|.5|","|0|"),LD));
    }

    @Test void missingLdOrStudyInputSkips() throws Exception {
        assertEquals(3,invoke("mr-pca",MR,"--ld",tmp.resolve("missing").toString()));
        assertEquals(3,invoke("vqtl",null,VAR));
        assertEquals(3,invoke("pair-meta",null,META));
    }
}

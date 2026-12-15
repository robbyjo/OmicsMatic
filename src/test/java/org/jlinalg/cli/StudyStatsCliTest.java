/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyStatsCliTest {
    @TempDir Path tmp;
    private Path dest;
    private String log;

    private int invoke(String op,String data,String... args) throws IOException {
        dest=tmp.resolve(UUID.randomUUID().toString());
        Path pin=tmp.resolve(dest.getFileName()+".tsv");
        if (data!=null) Files.writeString(pin,data.replace('|','\t').replace(';','\n'));
        var cmd=new ArrayList<>(List.of(op,"--input",pin.toString(),"--out",dest.toString()));
        cmd.addAll(List.of(args));
        var b=new ByteArrayOutputStream();
        try (var stream=new PrintStream(b)) {
            int code=StudyStatsCli.run(cmd.toArray(String[]::new),stream,stream);
            log=b.toString(java.nio.charset.StandardCharsets.UTF_8);
            return code;
        }
    }

    private List<CSVRecord> rows() throws IOException {
        try (var table=AnalysisFileSupport.open(dest.resolve("results.tsv"))) {return table.getRecords();}
    }

    @Test void ranknormResetsAtEachGroupAndKeepsTies() throws Exception {
        assertEquals(0,invoke("ranknorm","g|y;a|4;b|8;a|1;a|4;b|2","--values","y","--by","g"),log);
        assertEquals("2.5",rows().get(0).get("rank"));
        assertEquals("2",rows().get(3).get("row"));
        assertEquals(0.589455797849778,Double.parseDouble(rows().get(3).get("z")),1e-12);
        assertArrayEquals(new double[]{3,2,1},StudyStatsTests.ranks(new double[]{4,4,2},"last"));
        assertEquals(2,invoke("ranknorm","a;1;NA","--values","a"));
        assertFalse(Files.exists(dest.resolve("results.tsv")));
    }

    @Test void stoufferPreservesExtremeLogTailsAndWarnsOnDroppedValues() throws Exception {
        assertEquals(0,invoke("sumz","a|n;0.5|4;0.025|9;1|7","--p","a","--sample-size","n"),log);
        assertEquals(1.959963984540054*3/Math.sqrt(13),Double.parseDouble(rows().get(0).get("z")),1e-12);
        assertTrue(log.contains("omitted"));
        assertEquals(0,invoke("sumz","a;-901;-901","--p","a","--log-input","true"),log);
        assertTrue(Double.parseDouble(rows().get(0).get("log_p")) < -1790);
        assertEquals(0,invoke("sumz","a;1;0.2","--p","a"),log);
        assertEquals("NA",rows().get(0).get("z"));
        assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
    }

    @Test void ptdtUsesSampleSdAndTwoSidedStudentTail() throws Exception {
        assertEquals(0,invoke("ptdt","u|v|w;1|0|2;4|1|3;4|2|4","--child","u","--mother","v","--father","w"),log);
        var row=rows().get(0);
        assertEquals(1,Double.parseDouble(row.get("sd_midparent")),1e-14);
        assertEquals(1,Double.parseDouble(row.get("mean")),1e-14);
        assertEquals(0.2254033307585166,Double.parseDouble(row.get("p")),1e-12);
        assertEquals(2,invoke("ptdt","u|v|w;1|0|2;2|0|2","--child","u","--mother","v","--father","w"));
        assertEquals(0,invoke("ptdt-summary","m|se|n;1|0.5773502691896258|3","--mean","m","--se","se","--n","n"),log);
        assertEquals(row.get("p"),rows().get(0).get("p"));
    }

    @Test void partialCorrelationAndSingularReference() throws Exception {
        String a="x|y|z;1|2|1;3|1|3;3|4|7;7|2|5;5|1|1";
        for (String method : List.of("pearson","spearman","kendall")) {
            assertEquals(0,invoke("pcor",a,"--method",method,"--values","x,y,z"),log);
            assertEquals(3,rows().size());
            assertTrue(Double.parseDouble(rows().get(0).get("p"))>0);
        }
        assertEquals(0,invoke("pcor","x|y|z;1|1|1;4|4|3;2|2|5;2|2|7","--values","x,y,z"),log);
        assertTrue(log.contains("Moore-Penrose"));
    }

    @Test void eigenThresholdAndAxisValidation() throws Exception {
        assertEquals(0,invoke("simplem","id|x|y;x|1|0.993;y|0.993|1"),log);
        assertEquals("1",rows().get(0).get("effective_tests"));
        assertEquals(0,invoke("simplem","id|x|y;x|1|0.993;y|0.993|1","--quant","0.999"),log);
        assertEquals("2",rows().get(0).get("effective_tests"));
        assertEquals(2,invoke("simplem","id|x|y;y|1|0;x|0|1"));
    }

    @Test void fittedGaussianAndLogisticModelsShareSamples() throws Exception {
        assertEquals(0,invoke("compare","y|x;2|1;4|2;3|3;7|4;4|5","--outcome","y","--add","x"),log);
        assertEquals(0.35,Double.parseDouble(rows().get(0).get("partial_r2")),1e-12);
        assertEquals(0,invoke("compare","y|x;0|0;0|0;1|0;1|1;0|1;1|1",
                "--outcome","y","--add","x","--family","binomial"),log);
        assertEquals(2.0/3,Double.parseDouble(rows().get(0).get("auc_full")),1e-12);
        assertEquals(2,invoke("compare","y|x;0|0;0|0;1|1;1|1",
                "--outcome","y","--add","x","--family","binomial"));
        assertEquals(2,invoke("compare","y|x|z;2|5|5;3|1|1;7|2|2;8|3|3","--outcome","y","--add","x","--adjust","z"));
    }

    @Test void exactTablesAndAucUncertainty() throws Exception {
        assertEquals(0,invoke("fisher","a|b|c|d;1|9|11|3;0|0|3|5","--counts","a,b,c,d"),log);
        assertEquals(0.00275945618522,Double.parseDouble(rows().get(0).get("p")),1e-13);
        assertEquals("1.0",rows().get(1).get("p"));
        assertEquals(0,invoke("auc-se","a|p|n;0.5|10|10","--auc","a","--positive","p","--negative","n"),log);
        assertEquals(Math.sqrt(1.75/100),Double.parseDouble(rows().get(0).get("se")),1e-13);
        assertEquals(3,invoke("auc-se",null,"--auc","a","--positive","p","--negative","n"));
        assertTrue(log.contains("SKIP3"));
    }
}

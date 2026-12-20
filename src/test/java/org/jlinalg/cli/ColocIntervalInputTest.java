/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.*;

import static org.junit.jupiter.api.Assertions.*;

class ColocIntervalInputTest {
    @TempDir Path dir;
    private static final String HEAD="\"PP0\"\t\"PP1\"\t\"PP2\"\t\"PP3\"\t\"PP4\"\t\"NsnpsColoc\""
            +"\t\"sensitivityRule\"\t\"sensitivityp12lower\"\t\"sensitivityp12upper\"\t\"note\""
            +"\t\"sensitivityPassrule\"\t\"PP4_PP3\"\n";
    private static final String GENE="ENSG00000000001";
    private static final String BASE="\""+GENE+"\"\t0.01\t0.02\t0.03\t0.1\t0.84\t123"
            +"\t\"H4 > 0.8 & H4/H3 >5\"\t\"1.52e-06\"\t\"1e-04\"\t\"ok\"\t\"PASS\"\t8.4";
    private static final String MISSING="\"ENSG00000000002\"\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA"
            +"\t\"No shared variants\"\tNA\tNA";
    private static final String ONE=BASE.replace("\t0.1\t0.84\t123","\t0\t0.94\t1")
            .replace("\"1.52e-06\"\t\"1e-04\"","NA\tNA").replace("8.4","Inf");

    private ColocIntervalInput.Entry first(String row) throws IOException {
        Path file=Files.writeString(dir.resolve("trait.tsv"),HEAD+row);
        return ColocIntervalInput.read(file).get(0);
    }

    @Test void readRRowNamesAndUnavailableComparisons() throws Exception {
        var p=Files.writeString(dir.resolve("Blood_count_coloc_res_sensitivity.tsv"),
                (HEAD+BASE+"\n"+MISSING+"\n").replace("\n","\r\n"));
        var rows=ColocIntervalInput.read(p);
        assertEquals(2,rows.size());
        var a=rows.get(0);
        assertEquals("Blood_count",a.trait());
        assertEquals(GENE,a.gene());
        assertEquals("Blood_count|"+GENE,a.row().id());
        assertEquals(123,a.row().n());
        assertArrayEquals(new double[]{.01,.02,.03,.1,.84},a.row().pp());
        assertEquals("PASS",a.reported());
        assertEquals(1.52e-6,a.lower().doubleValue());
        assertEquals(1e-4,a.upper().doubleValue());
        var b=rows.get(1);
        assertNull(b.row());
        assertEquals("NA",b.reported());
        assertNull(b.lower());
        assertNull(b.upper());
    }

    @ParameterizedTest @ValueSource(strings={"a.tsv.gz","a_coloc_res_sensitivity.tsv.gz"})
    void compressed(String name) throws Exception {
        Path path=dir.resolve(name);
        try (var stream=new GZIPOutputStream(Files.newOutputStream(path))) {
            stream.write((HEAD+BASE).getBytes(StandardCharsets.UTF_8));
        }
        assertEquals("a",ColocIntervalInput.read(path).get(0).trait());
    }

    @Test void retainContradictoryPublishedResultsAndRuleSpacing() throws Exception {
        var e=first(BASE.replace("PASS","FAIL").replace("H4 > 0.8 & H4/H3 >5","H4>0.8&H4 / H3 > 5")
                .replace("\"1e-04\"","\"1.52e-06\""));
        assertEquals("FAIL",e.reported());
        assertEquals(e.lower(),e.upper());
        assertEquals(.84,e.row().pp()[4]);
    }

    @Test void preserveSingleVariantBaseline() throws Exception {
        var e=first(ONE);
        assertEquals(1,e.row().n());
        assertEquals(0,e.row().pp()[3]);
        assertEquals("PASS",e.reported());
        assertNull(e.lower());
    }

    @Test void acceptRPrintingPrecision() throws Exception {
        assertEquals("PASS",first(BASE.replace("8.4","8.39999999999992")).reported());
    }

    @ParameterizedTest @ValueSource(ints={9999,10000,10001,99999,100000,100001})
    void effectivePriorBoundary(int n) throws Exception {
        var p=first(BASE.replace("123",Integer.toString(n))).row().original();
        assertEquals(n<10000 ? 1e-4 : 1/(n+1.0),p.p1());
        assertEquals(p.p1(),p.p2());
        assertEquals(n<100000 ? 1e-5 : 1/(n+1.0),p.p12());
    }

    @ParameterizedTest
    @CsvSource(delimiter=';',value={
            "0;ENSG00000000001","0;\"ENSG123\"","0;\"ENSG00000000001.2\"",
            "1;-0.1","1;1.5","1;NaN","1;1e-500","2;0.25","3;NA","4;Inf","5;\"0.84\"",
            "6;1","6;0","6;-1","6;4.5","6;2147483648","7;\"H4 >= 0.8 & H4/H3 > 5\"",
            "7;\"H4 > 0.8 & H4/H3 > 6\"","7;H4 > 0.8 & H4/H3 > 5","7;\"H 4 > 0.8 & H4/H3 >5\"",
            "8;NA","8;1e-7","8;\"0\"","8;\"1e-2\"","9;NA","9;\"NA\"","9;\"1\"",
            "10;ok","10;\"No shared variants\"","11;PASS","11;\"pass\"","12;8.39","12;NaN","12;Inf","12;\"8.4\""})
    void rejectMalformedField(int index,String value) {
        var columns=BASE.split("\t");
        columns[index]=value;
        IOException e=assertThrows(IOException.class,()->first(String.join("\t",columns)));
        assertTrue(e.getMessage().contains("line 2"));
    }

    @Test void rejectIncompleteRowsDuplicatesAndUnexpectedHeaders() {
        for (String row:new String[]{"",BASE+"\t",BASE.substring(1),BASE+"\n"+BASE,BASE+"\n\n",
                MISSING.replaceFirst("NA","0"),MISSING.replace("No shared variants","ok"),
                ONE.replace("Inf","1"),BASE.replace("0.1\t0.84","0\t0").replace("0.01","0.95")})
            assertThrows(IOException.class,()->first(row),row);
        assertThrows(IOException.class,()->ColocIntervalInput.read(
                Files.writeString(dir.resolve("with-header.tsv"),"\"gene\"\t"+HEAD+BASE)));
    }

    @Test void strictUtf8() throws Exception {
        Path p=Files.writeString(dir.resolve("abc.tsv"),HEAD+BASE);
        Files.write(p,new byte[]{(byte)0xc3},StandardOpenOption.APPEND);
        assertThrows(IOException.class,()->ColocIntervalInput.read(p));
    }

    @ParameterizedTest @ValueSource(strings={".tsv","_coloc_res_sensitivity.tsv","a.txt","a.tsv.gz","a.zip"})
    void rejectBadNamesOrDisguisedArchives(String name) throws Exception {
        Path p=Files.writeString(dir.resolve(name),HEAD+BASE);
        assertThrows(IOException.class,()->ColocIntervalInput.read(p));
    }
}

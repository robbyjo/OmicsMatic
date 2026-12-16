/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class UkbnmrNativeTest {
    @TempDir Path dir;
    int run(Path input,String out) {
        return UkbnmrNative.run(new String[]{"--input",input.toString(),"--out",dir.resolve(out).toString()},System.out,System.err);
    }
    Path file(String name,String text) throws IOException { return Files.writeString(dir.resolve(name),text); }
    List<String> rows(String name) throws IOException { return Files.readAllLines(dir.resolve(name+"/ratios.tsv")); }

    @Test void subclassConcentrationAndPercentageUseDifferentDenominators() throws IOException {
        Path p=file("partial.tsv","sample\tS_LDL_FC\tS_LDL_CE\tS_LDL_C\tS_LDL_L\nA\t2\t4\t6\t8\n");
        assertEquals(0,run(p,"out"));
        var table=rows("out");
        assertEquals("sample\tS_LDL_FC\tS_LDL_CE\tS_LDL_C\tS_LDL_L\tS_LDL_CE_pct\tS_LDL_FC_pct\tS_LDL_C_pct\tS_LDL_FC_pct_C\tS_LDL_CE_pct_C\tS_LDL_FC_by_CE",table.get(0));
        assertEquals("A\t2\t4\t6\t8\t50.0\t25.0\t75.0\t33.33333333333333\t66.66666666666666\t0.5",table.get(1));
        assertEquals(158,Files.readAllLines(dir.resolve("out/formulae.tsv")).size());
    }
    @Test void presenceOfOneStandardRatioSuppressesTheWholeStandardPass() throws IOException {
        Path p=file("values","DHA_pct\tOmega_3\tPUFA\tOmega_6\tTotal_FA\tOmega_3_pct_PUFA\n999\t1\t4\t3\t10\t-999\n");
        assertEquals(0,run(p,"r"));
        assertEquals("DHA_pct\tOmega_3\tPUFA\tOmega_6\tTotal_FA\tOmega_3_pct_PUFA\tOmega_6_pct_PUFA",rows("r").get(0));
        assertEquals("999\t1\t4\t3\t10\t25.0\t75.0",rows("r").get(1));
        var actions=Files.readAllLines(dir.resolve("r/formulae.tsv"));
        assertTrue(actions.contains("NIGHTINGALE\tDHA_pct\tDHA\tTotal_FA\t100\tPRESERVED_STANDARD"));
        assertTrue(actions.contains("NIGHTINGALE\tOmega_3_pct\tOmega_3\tTotal_FA\t100\tSKIPPED_STANDARD_GROUP"));
    }
    @Test void extendedRatiosWithoutBothPrecursorsAreDeletedEvenWhenAlreadyMeasured() throws IOException {
        Path p=file("a","Omega_3_pct_PUFA\tlabel\tAla\n91\tone\t2\n90\ttwo\tNA\n");
        assertEquals(0,run(p,"r"));
        assertEquals(List.of("label\tAla","one\t2","two\tNA"),rows("r"));
        assertTrue(Files.readAllLines(dir.resolve("r/formulae.tsv")).contains("EXTENDED\tOmega_3_pct_PUFA\tOmega_3\tPUFA\t100\tREMOVED"));
    }
    @Test void removingTheLastColumnProducesAnEmptyTable() throws IOException {
        assertEquals(0,run(file("only","Omega_3_pct_PUFA\n72\n43\n"),"removed"));
        assertEquals(0,Files.size(dir.resolve("removed/ratios.tsv")));
    }
    @Test void distinguishesRMissingPayloadsFromZeroDivision() throws IOException {
        Path p=file("a","Omega_3\tPUFA\n1\t0\n-1\t0\n0\t0\nNA\tNaN\nNaN\tNA\nInf\tInf\n1\tInf\n");
        assertEquals(0,run(p,"r"));
        assertEquals(List.of("Inf","-Inf","NaN","NA","NaN","NaN","0.0"),rows("r").stream().skip(1)
                .map(x->x.substring(x.lastIndexOf('\t')+1)).toList());
    }
    @Test void transportAcceptsGzipAndRecognizedNonRatioBiomarkers() throws IOException {
        var p=dir.resolve("matrix.gz");
        try (var zip=new GZIPOutputStream(Files.newOutputStream(p))) {
            zip.write("eid\tAla\n001\t1.57\n001\t1.42\n".getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        assertEquals(0,run(p,"a"));
        assertEquals(List.of("eid\tAla","001\t1.57","001\t1.42"),rows("a"));
        assertEquals(76,UkbnmrNative.extended().size());
        assertEquals(81,UkbnmrNative.standard().size());
    }
    @Test void acceptsCorrectOriginalQuotedHeadersAndEscapedIdentifiers() throws IOException {
        Path p=file("biomarkers.tsv","\"eid\"\t\"visit_index\"\t\"Omega_3\"\t\"PUFA\"\t\"Omega_3_pct_PUFA\"\n"
                +"\"001\"\t0\t1\t4\t999\n"
                +"\"x\t\"\"B\"\"\"\t1\t\"3\"\t4\t-1\n");
        assertEquals(0,run(p,"quoted"));
        assertEquals(List.of("eid\tvisit_index\tOmega_3\tPUFA\tOmega_3_pct_PUFA",
                "001\t0\t1\t4\t25.0","\"x\t\"\"B\"\"\"\t1\t3\t4\t75.0"),rows("quoted"));
    }
    @Test void quotedFieldsDoNotHideDuplicateNamesOrMalformedRows() throws IOException {
        assertEquals(2,run(file("dup-quoted","DHA\t\"DHA\"\n1\t1\n"),"dup-name"));
        assertEquals(2,run(file("bad-quoted","\"Omega_3\"\tPUFA\n1\t\"4\n"),"bad-quote"));
        assertFalse(Files.exists(dir.resolve("bad-quote/ratios.tsv")));
    }
    @Test void malformedInputsFailAndMissingSourceSkips() throws IOException {
        assertEquals(3,run(dir.resolve("absent"),"no"));
        assertEquals(2,run(file("dup","DHA\tDHA\n1\t1\n"),"d"));
        assertEquals(2,run(file("unknown","id\tvalue\nabc\t2\n"),"u"));
        assertEquals(2,run(file("bad","Omega_3\tPUFA\nstring\t2\n"),"x"));
        assertFalse(Files.exists(dir.resolve("x/ratios.tsv")));
    }
}

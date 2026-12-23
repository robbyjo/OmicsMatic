/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.coloc.BrainProbeColoc;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyBrainColocTest {
    @TempDir Path dir;
    static final String HEADER = ("SNP Chr BP A1 A2 Freq Probe Probe_Chr Probe_bp Gene Orientation "
            + "b se p freq2 beta2 se2 p2 N2 minorAF\n").replace(' ','\t');
    private static String row(String probe,String snp,String n) {
        return (snp+" 1 100 T A 0.8 "+probe+" 1 90 G + 0.2 0.1 0.3 NA -0.09 0.02 0.1 "+n+" NA\n")
                .replace(' ','\t');
    }
    private static final String DATA = HEADER + row("B","rs2","1000")+row("A","rs2","910")
            +row("B","rs1","4000")+row("A","rs1","800");

    private Path run(int status,String data,String... options) throws Exception {
        Path out = dir.resolve(UUID.randomUUID().toString());
        Path input = out.resolveSibling(out.getFileName()+".tsv");
        if (data!=null) Files.writeString(input,data);
        var args = new ArrayList<>(List.of("brain-coloc","--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(status,StudyStatsCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        if (status!=0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(status==2 ? "FAIL2" : "SKIP3"));
            try (var files=Files.list(out)) { assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv"))); }
        }
        return out;
    }

    private Path quant(int status,String data,String n) throws Exception {
        return run(status,data,"--source","quantitative","--gwas-n",n);
    }

    private static String[] at(Path dir,String file,int index) throws IOException {
        return Files.readAllLines(dir.resolve(file+".tsv")).get(index).split("\t");
    }

    @Test void orderAndTiesUseOriginalRowsWithBothIdentifiers() throws Exception {
        Path out = quant(0,DATA,"3000");
        assertEquals("G",at(out,"results",1)[0]);
        assertEquals("B",at(out,"probes",1)[0]);
        assertEquals("A",at(out,"probes",2)[0]);
        assertEquals("rs2",at(out,"results",1)[3]);
        assertEquals("rs2",at(out,"results",2)[5]);
        assertEquals("4",at(out,"variants",2)[1]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("tied minimum"));
    }

    @Test void initialProbeUsesPerRowSizesAndFirstScalarSurvives() throws Exception {
        Path out = quant(0,DATA,"0");
        assertEquals("ROW_N2",at(out,"probes",1)[5]);
        assertEquals("FIXED",at(out,"probes",2)[5]);
        assertEquals("4000.0",at(out,"variants",2)[4]);
        assertEquals("1000.0",at(out,"variants",3)[4]);
        assertEquals("1000.0",at(out,"variants",4)[4]);
        assertEquals("1000.0",at(out,"probes",1)[4]);
        assertEquals(1/(.32*(4000+4.5*4.5)),Double.parseDouble(at(out,"variants",2)[8]),1e-16);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("N2 carryover"));
    }

    @Test void quantitativeUsesQtlFrequencyAndIgnoresOverwrittenColumns() throws Exception {
        Path out = quant(0,DATA.replace("NA",".99").replace("4000","NA"),"1000");
        String[] first = at(out,"variants",1);
        assertEquals(.2,Double.parseDouble(first[3]),1e-15);
        assertEquals(1/(.32*(2865+4)),Double.parseDouble(first[5]),1e-16);
        assertEquals(1/(.32*(1000+4.5*4.5)),Double.parseDouble(first[8]),1e-16);
        assertEquals(-4.5,Double.parseDouble(first[9]),1e-14);
    }

    @Test void rawCcUsesOriginalEffectsAndNoCaseFractionAdjustment() throws Exception {
        Path out = run(0,DATA,"--source","case-control","--cases","80","--controls","20","--qtl-n","150");
        String[] first = at(out,"variants",1);
        assertEquals(.01,Double.parseDouble(first[5]),1e-16);
        assertEquals(.0004,Double.parseDouble(first[8]),1e-16);
        assertEquals("NA",at(out,"probes",1)[7]);
        assertEquals("150",at(out,"probes",1)[3]);
        assertEquals("100.0",first[4]);
        Path swapped = run(0,DATA,"--source","case-control","--cases","20","--controls","80","--qtl-n","150");
        assertEquals(-1L,Files.mismatch(out.resolve("results.tsv"),swapped.resolve("results.tsv")));
    }

    @Test void pp4ThresholdsRemainDistinct() {
        var r = new BrainProbeColoc.Result(.2,0,0,0,.8,1.0,null,List.of(),List.of());
        assertFalse(r.articlePass());
        assertTrue(r.tablePass());
    }

    @Test void duplicatesRetainDistinctPairedEffectsAndWarn() throws Exception {
        Path out = quant(0,DATA.replace("rs1","rs2"),"1000");
        assertEquals("2",at(out,"results",1)[7]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("repeated SNP"));
        assertEquals(.5,Double.parseDouble(at(out,"variants",2)[11]),1e-14);
    }

    @Test void rejectsBadSizes() throws Exception {
        quant(2,DATA,"-1");
        quant(2,DATA.replace("4000","NA"),"0");
        run(2,DATA,"--source","case-control","--cases","0","--controls","10");
        run(2,DATA,"--source","case-control","--gwas-n","11");
        run(2,DATA,"--source","quantitative","--gwas-n","1","--cases","1");
    }

    @Test void rejectsImpossibleStatistics() throws Exception {
        for (String s : List.of(DATA.replace("0.8","1"), DATA.replace("0.02","0"),
                DATA.replace("0.3","1.1"),DATA.replace("-0.09","NaN")))
            quant(2,s,"13000");
    }

    @Test void rejectsMixedMetadataAndColumnOrder() throws Exception {
        quant(2,DATA+row("A","rs4","800").replace("\tG\t","\tX\t"),"3000");
        quant(2,DATA.replace("A1\tA2","A2\tA1"),"3000");
        quant(2,HEADER,"3000");
    }

    @Test void runFailsWithNoPartialResultsOnLateFailure() throws Exception {
        quant(2,DATA+row("C","rs3","60").replace("-0.09","1e300"),"3000");
    }

    @Test void rejectsEditedWorkbookAndSkipsMissingInput() throws Exception {
        run(2,DATA,"--source","p183");
        run(2,DATA,"--source","p183","--gwas-n","2");
        run(3,null,"--source","p183");
    }
}

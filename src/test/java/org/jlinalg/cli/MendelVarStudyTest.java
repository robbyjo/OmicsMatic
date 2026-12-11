/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MendelVarStudyTest {
    @TempDir Path dir;

    private static void put(ZipOutputStream zip,String name,String text) throws Exception {
        zip.putNextEntry(new ZipEntry(name));zip.write(text.getBytes(StandardCharsets.UTF_8));zip.closeEntry();
    }
    private static String row(int index,String... cells) {
        StringBuilder b=new StringBuilder("<row r=\""+index+"\">");
        for(int i=0;i<cells.length;i++) {
            if(cells[i].isEmpty())continue;
            b.append("<c r=\"").append((char)('A'+i)).append(index).append("\" t=\"inlineStr\"><is><t>")
                    .append(cells[i].replace("&","&amp;").replace("<","&lt;")).append("</t></is></c>");
        }
        return b.append("</row>").toString();
    }
    private Path workbook(String flag) throws Exception {
        Path f=dir.resolve("example.xlsx");
        try(var zip=new ZipOutputStream(Files.newOutputStream(f))) {
            put(zip,"xl/workbook.xml","<workbook xmlns:r=\"http://schemas.openxmlformats.org/officeDocument/2006/relationships\"><sheets><sheet name=\"ST7\" r:id=\"a\"/><sheet name=\"ST17\" r:id=\"b\"/></sheets></workbook>");
            put(zip,"xl/_rels/workbook.xml.rels","<Relationships><Relationship Id=\"a\" Type=\"r/worksheet\" Target=\"worksheets/a.xml\"/><Relationship Id=\"b\" Type=\"r/worksheet\" Target=\"worksheets/b.xml\"/></Relationships>");
            String start="<worksheet><sheetData>", end="</sheetData></worksheet>";
            put(zip,"xl/worksheets/a.xml",start+
                    row(2,"Source","Lead variant","Chromosome","Position*","Effect allele","Non-effect allele","EAF","Consequence","Nearest gene")+
                    row(5,"Hypo","rs1","1","100","A","G")+row(6,"TSH","rs2","2","200","T","C")+
                    row(7,"Positions are on human genome build GRCh38.")+end);
            put(zip,"xl/worksheets/b.xml",start+
                    row(2,"SNP","Chromosome","Position*","Gene","Transcript Start","Transcript End","PoPS-score in >90th percentile",
                            "Varinat-to-Gene priortization","Coding variant","TWAS and colocalization with PP > .75","Mendelian disease gene","Gene prioritization sum")+
                    row(4,"rs1","1","90","GENE1","55","70","×","","","",flag,"3")+
                    row(5,"rs1","1","90","GENE2","10","20","×","×","","","","2")+
                    row(6,"Notes; Positions are on human genome build GRCh37.")+end);
        }
        return f;
    }
    private int invoke(String... args) {
        return MendelVarStudy.run(args,new PrintStream(new ByteArrayOutputStream()),new PrintStream(new ByteArrayOutputStream()));
    }
    @Test void preservesBuildsScoresAllLociAndComparisonMultiplicity() throws Exception {
        Path book=workbook("×"), pairs=dir.resolve("pairs.tsv"), out=dir.resolve("result");
        Files.writeString(pairs,"gene_name\tID\nGENE2\trs1\nGENE3\trs2\nGENE2\trs1\n");
        assertEquals(0,invoke("study","--workbook",book.toString(),"--compare",pairs.toString(),"--out",out.toString()));
        var labels=Files.readAllLines(out.resolve("prioritization.tsv"));
        assertTrue(labels.get(1).endsWith("\t1\t0\t0\t0\t1\t3\t2"));
        assertTrue(Files.readString(out.resolve("lead_variants.tsv")).contains("rs1\t1\t100"));
        assertTrue(labels.get(1).contains("rs1\t1\t90"));
        assertEquals("rs2\tTSH\t0\t0\t\t",Files.readAllLines(out.resolve("locus_rollup.tsv")).get(2));
        assertEquals(List.of("rs1\tGENE1\t1\t1\t0\tpublished_only","rs1\tGENE2\t0\t1\t2\tcomparison_only",
                "rs2\tGENE3\t0\t0\t1\tcomparison_only"),Files.readAllLines(out.resolve("comparison.tsv")).subList(1,4));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("calculated five-flag sum 2"));
    }
    @Test void skipsMissingInputAndFailsUnknownMarksWithoutScientificOutput() throws Exception {
        Path out=dir.resolve("skip"), fail=dir.resolve("fail");
        assertEquals(3,invoke("study","--workbook",dir.resolve("absent.xlsx").toString(),"--out-dir",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertEquals(2,invoke("study","--workbook",workbook("?").toString(),"--out",fail.toString()));
        assertFalse(Files.exists(fail.resolve("prioritization.tsv")));
        assertTrue(Files.readString(fail.resolve("WARNINGS.md")).contains("Unrecognized evidence mark"));
    }
}

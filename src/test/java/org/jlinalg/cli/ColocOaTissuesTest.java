/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

final class ColocOaTissuesTest {
    @TempDir Path dir;
    private static final String HEADER = "Loci\tLoci subgroup\tLocusMin\tLocusMax\tPhenotype\tindep.gwas.snp\tqtl"
            + "\tgeneID\tgeneName1\tgenename2\tN_credset\tlead.SNP\trsID\tPP4\tSNP.PP4"
            + "\tGWASLeadVarInCredset\tNVarInCredset";

    private static List<String> row(String pp4, String lead, String overlap) {
        return Arrays.asList("1","1","100","120","HIP","1:114_G_A","low_grade_mqtl","cg01","EXAMPLE","",
                "3","1:109_T_C","rs11",pp4,"3.3189146688859701E-2",lead,overlap);
    }

    @ParameterizedTest
    @CsvSource({
        "1,1,BOTH,true", "1,0,LEAD_ONLY,true", "0,3,OVERLAP_ONLY,true", "0,0,NO_OVERLAP,false"
    })
    void eitherLeadOrAnyOverlapQualifies(String lead, String overlap, String reason, boolean robust) throws IOException {
        var d = ColocOaTissues.assess(4,row("0.8000000000000002",lead,overlap));
        assertTrue(d.suggestive());
        assertEquals(robust,d.robust());
        assertEquals(reason,d.reason());
        assertFalse(d.boundary());
    }

    @ParameterizedTest
    @ValueSource(strings={"0.8","8E-1","0.80000000000000004"})
    void exactExcelThresholdIsNotStrictlyAbove(String token) throws IOException {
        var cells = row(token,"1","3");
        cells.set(14,"1");
        var d = ColocOaTissues.assess(4,cells);
        assertTrue(d.boundary());
        assertFalse(d.suggestive());
        assertFalse(d.robust());
        assertEquals("PP4_AT_OR_BELOW_0.8",d.reason());
    }

    @Test void leadPosteriorAndOverlapDoNotRescueLowRegionalPosterior() throws IOException {
        var cells = row("0.7999999999999999","1","2");
        cells.set(14,"0.99");
        var d = ColocOaTissues.assess(4,cells);
        assertFalse(d.suggestive());
        assertFalse(d.robust());
        assertFalse(d.boundary());
    }

    @ParameterizedTest
    @CsvSource({
        "0,0","1,-1","2,121","3,99","4,''","7,''","10,0","10,1.2","13,NaN","13,1.00001",
        "13,-0.1","13,Infinity","13,''","14,1e-400","14,1.1","15,2","15,''","16,-1","16,4","16,1.5"
    })
    void badCellIdentifiesSourceCoordinate(int column, String value) {
        var cells = row("0.91","0","0");
        cells.set(column,value);
        IOException e = assertThrows(IOException.class,() -> ColocOaTissues.assess(28,cells));
        assertTrue(e.getMessage().contains("ST19!" + (char)('A'+column) + "28"),e::getMessage);
    }

    @Test void sparseTextAndBooleanCellsPreserveOrderAndPrecision() throws Exception {
        var manifest = new HashMap<String,Object>();
        var warnings = new ArrayList<String>();
        try (var book = workbook(HEADER,567)) {
            ColocOaTissues.write(book,dir,manifest,warnings);
        }
        var lines = Files.readAllLines(dir.resolve("tissues.tsv"));
        assertEquals(565,lines.size());
        assertEquals("ROW\t"+HEADER+"\tSUGGESTIVE\tROBUST\tREASON",lines.get(0));
        assertEquals("4\t"+String.join("\t",row("0.80000000000000004","0","1"))
                +"\t0\t0\tPP4_AT_OR_BELOW_0.8",lines.get(1));
        assertEquals("567\t"+String.join("\t",row("0.923","1","1"))+"\t1\t1\tBOTH",lines.get(564));
        assertEquals(564,manifest.get("tissue_rows"));
        assertEquals(563,manifest.get("tissue_suggestive"));
        assertEquals(563,manifest.get("tissue_robust"));
        assertEquals(List.of(4),manifest.get("tissue_pp4_boundary_rows"));
        assertEquals(Map.of("BOTH",563,"PP4_AT_OR_BELOW_0.8",1),manifest.get("tissue_reasons"));
        assertEquals(Map.of("low_grade_mqtl",564),manifest.get("tissue_qtl_counts"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("[4]") && w.contains("unrounded")));
    }

    @Test void incompleteTableDoesNotPublishPartialDecisions() throws Exception {
        try (var book = workbook(HEADER,10)) {
            assertThrows(IOException.class,() -> ColocOaTissues.write(book,dir,new HashMap<>(),new ArrayList<>()));
        }
        assertFalse(Files.exists(dir.resolve("tissues.tsv")));
    }

    @Test void recognizeRegionalAndConditionalColumnsByName() throws Exception {
        try (var book = workbook(HEADER.replace("PP4\tSNP.PP4","SNP.PP4\tPP4"),4)) {
            var e = assertThrows(IOException.class,() -> ColocOaTissues.write(book,dir,new HashMap<>(),new ArrayList<>()));
            assertTrue(e.getMessage().contains("columns"));
        }
    }

    private DeepRipeWorkbook workbook(String header, int last) throws IOException {
        Path path = dir.resolve("test.xlsx");
        try (var zip = new ZipOutputStream(Files.newOutputStream(path))) {
            member(zip,"xl/workbook.xml","<workbook><sheets><sheet name='ST19' id='sheet'/></sheets></workbook>");
            member(zip,"xl/_rels/workbook.xml.rels","<Relationships><Relationship Id='sheet'"
                    + " Type='test/worksheet' Target='worksheets/data.xml'/></Relationships>");
            var xml = new StringBuilder("<worksheet><sheetData>");
            for (int i=3; i<=last; i++) {
                List<String> cells = i == 3 ? Arrays.asList(header.split("\t"))
                        : i == 4 ? row("0.80000000000000004","0","1") : row("0.923","1","1");
                xml.append("<row r='").append(i).append("'>");
                for (int c=0; c<cells.size(); c++) {
                    if (cells.get(c).isEmpty()) continue;
                    xml.append("<c r='").append((char)('A'+c)).append(i).append("'");
                    if (i == 3 || (c>=4 && c<=9) || c==11 || c==12)
                        xml.append(" t='inlineStr'><is><t>").append(cells.get(c)).append("</t></is>");
                    else xml.append(c == 15 ? " t='b'><v>" : "><v>").append(cells.get(c)).append("</v>");
                    xml.append("</c>");
                }
                xml.append("</row>");
            }
            member(zip,"xl/worksheets/data.xml",xml.append("</sheetData></worksheet>").toString());
        }
        return new DeepRipeWorkbook(path);
    }

    private static void member(ZipOutputStream zip, String name, String text) throws IOException {
        zip.putNextEntry(new ZipEntry(name));
        zip.write(text.getBytes(StandardCharsets.UTF_8));
        zip.closeEntry();
    }
}

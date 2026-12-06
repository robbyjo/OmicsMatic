/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LovdStudiesTest {
    @TempDir Path temp;

    private static void part(ZipOutputStream out, String member, String xml) throws IOException {
        out.putNextEntry(new ZipEntry(member));
        out.write(xml.getBytes(StandardCharsets.UTF_8));
        out.closeEntry();
    }

    private Path workbook(String name, Map<String, String[]> tabs) throws IOException {
        Path file=temp.resolve(name);
        var workbook=new StringBuilder("<workbook xmlns:r='urn:relationships'><sheets>");
        var rels=new StringBuilder("<Relationships>");
        try (var zip=new ZipOutputStream(Files.newOutputStream(file))) {
            int index=0;
            for (var entry : tabs.entrySet()) {
                index++;
                workbook.append("<sheet name='").append(entry.getKey()).append("' r:id='r").append(index).append("'/>");
                rels.append("<Relationship Id='r").append(index).append("' Type='x/worksheet' Target='worksheets/s")
                    .append(index).append(".xml'/>");
                var data=new StringBuilder("<worksheet><sheetData>");
                int number=0;
                for (String line : entry.getValue()) {
                    number++;
                    data.append("<row r='").append(number).append("'>");
                    int col=0;
                    for (String value : line.split("\t",-1)) {
                        data.append("<c r='").append((char)('A'+col++)).append(number).append("' t='inlineStr'><is><t>")
                            .append(value).append("</t></is></c>");
                    }
                    data.append("</row>");
                }
                part(zip,"xl/worksheets/s"+index+".xml",data.append("</sheetData></worksheet>").toString());
            }
            part(zip,"xl/workbook.xml",workbook.append("</sheets></workbook>").toString());
            part(zip,"xl/_rels/workbook.xml.rels",rels.append("</Relationships>").toString());
        }
        return file;
    }

    @Test void retainsSingleDualSourceIdentifierAndSeparateManualStage() throws IOException {
        String header="HGVSc\tHGVSp\tDatabase\tDatabase_ID\tPrior_classification\tCombining_criteria\t";
        var source=workbook("apc.xlsx",Map.of(
            "a_structural",new String[]{"Title",header+"Final_classification",
                "del\t\tInSiGHT LOVD\tchr5_006644\tUnreviewed\t\tPathogenic"},
            "b_non-structural",new String[]{header+"Classification (based on algorithm and pilot study)\tFinal_classification (based on clinical request and targeted literature search)",
                "c.2T>C\tp.X\tClinVar, InSiGHT LOVD\t123\tLikely benign\tBP1\tLikely benign\tUncertain signifiance: BP1"}));
        var out=Files.createDirectory(temp.resolve("apc-out"));
        LovdStudies.apc(source,out);
        var variants=Files.readString(out.resolve("apc-variants.tsv"));
        assertTrue(variants.contains("chr5_006644\tUnreviewed\tunknown\tPathogenic\tP/LP"));
        assertTrue(variants.contains("123\tLikely benign\tB/LB\tLikely benign\tB/LB\tUncertain signifiance: BP1\tVUS\treported_override"));
        var transitions=Files.readString(out.resolve("apc-transitions.tsv"));
        assertTrue(transitions.contains("InSiGHT LOVD\tprior_to_followup\tB/LB\tVUS\t1"));
        assertTrue(transitions.contains("ClinVar\tprior_to_followup\tB/LB\tVUS\t1"));
    }

    private final String assayHeader="variant\tChr\tpos\tRef_Allele\tAlt_Allele\tmeanAcrossReps\tstdAcrossReps\tlowerConfidenceInterval\tupperConfidenceInterval\tCategory\tFunction Consequence";
    private final String measurement="P:1:A:G\tchr20\t101\tA\tG\t0.25\t0.1\t0.2\t0.3\t1\t-1";

    private Path truth() throws IOException {
        return workbook("truth.xlsx",Map.of(
            "Benign Variant Truth Set",new String[]{"chr20_pos\tref_allele\talt_allele\tProtein variant\tType\tSource\tNote","101\tA\tT\tV1\tSNV\tLOVD\t"},
            "Pathogenic Variant Truth Set",new String[]{"chr20 pos\tref_allele\talt_allele\tProtein Variant\tType\tSource\tNote","101\tA\tG\tV2\tSNV\tLOVD\t"}));
    }

    @Test void distinctAlternateAlleleRemainsUnmatched() throws IOException {
        var assay=workbook("assay.xlsx", Map.of("Membrane Expression Scores",new String[]{assayHeader,measurement}));
        var out=Files.createDirectory(temp.resolve("joined"));
        assertEquals(1,LovdStudies.jag1(truth(),assay,out).get("matched_truth_rows"));
        var rows=Files.readAllLines(out.resolve("jag1-truth.tsv"));
        assertTrue(rows.get(1).contains("\tunmatched\t"));
        assertTrue(rows.get(1).endsWith("\tunknown"));
        assertTrue(rows.get(2).endsWith("\t1\t-1\tlikely_abnormal"));
    }

    @Test void rejectsAmbiguousMeasurementsForAnObservedAllele() throws IOException {
        var assay=workbook("duplicate.xlsx", Map.of("Membrane Expression Scores",new String[]{assayHeader,measurement,measurement}));
        var out=Files.createDirectory(temp.resolve("duplicates"));
        assertThrows(IOException.class,()->LovdStudies.jag1(truth(),assay,out));
    }
}

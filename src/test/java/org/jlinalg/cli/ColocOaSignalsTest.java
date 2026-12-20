/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

final class ColocOaSignalsTest {
    @TempDir Path dir;
    private static final String HEADER = "ROW\tPHENOTYPE\tLOCUS\tOA_SNP\tPOS38\tOA_ALLELES\tOA_OR\tOA_P\t"
            + "OA_PQTL_EFFECT\tOA_PQTL_P\tPROTEIN\tOLINK\tPQTL_SNP\tPQTL_ALLELES\tPQTL_OA_OR\tPQTL_OA_P\t"
            + "PQTL_EFFECT\tPQTL_P\tPP3\tPP4\tR2\tSIGNAL\n";
    private static final String ID = "Signal.2.1_HIP_1:104_G_A";
    private final Map<String,Object> manifest = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private static String report(int row, String alleles) {
        return row+"\tHIP\t2\trs4\tchr1:199\t"+alleles+"\t1.01\t1e-12\t-.2\t< 1E-1000\tP"+row
                +"\tOID"+row+"\trs66\tA/G\t1.03\t1e-10\t-.3\t1e-8\t.1\t.9\t.8\t"+ID+"\n";
    }

    @Test void contrastsEachProteinWithoutChangingIdentifiersOrEffects() throws IOException {
        String text = HEADER+report(14,"G/A")+report(16,"A/G")+report(17,"T/C");
        Path input = Files.writeString(dir.resolve("source.tsv"),text);
        try (var book = workbook("ok")) {
            ColocOaSignals.write(book,dir,manifest,warnings);
        }
        assertEquals(text,Files.readString(input));
        var lines = Files.readAllLines(dir.resolve("signal-links.tsv"));
        assertEquals(4,lines.size());
        assertTrue(lines.get(1).startsWith("14\tP14\t"+ID+"\t4\tSignal2.1_HIP_1:104_G_A\tHIP\tHIP\t2\t2\trs4\trs4\tG/A\tA/G\tSWAPPED\t"));
        assertTrue(lines.get(2).contains("\tA/G\tA/G\tSAME\t"));
        assertTrue(lines.get(3).contains("\tT/C\tA/G\tMISMATCH\t"));
        assertEquals(962,manifest.get("st3_rows"));
        assertEquals(3,manifest.get("signal_links"));
        assertEquals(1,manifest.get("distinct_signals"));
        assertEquals(1,manifest.get("signal_same"));
        assertEquals(List.of(14),manifest.get("signal_swapped_rows"));
        assertEquals(List.of(17),manifest.get("signal_mismatch_rows"));
        assertEquals(2,warnings.size());
    }

    @ParameterizedTest
    @ValueSource(strings={"duplicate","wrongAlleles","wrongMarker","wrongPhenotype","truncated","wrongHeader"})
    void requiresCompleteUnambiguousSt3(String defect) throws IOException {
        Files.writeString(dir.resolve("source.tsv"),HEADER+report(5,"A/G"));
        try (var book = workbook(defect)) {
            assertThrows(IOException.class,()->ColocOaSignals.write(book,dir,manifest,warnings));
        }
        assertFalse(Files.exists(dir.resolve("signal-links.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings={"prefix","extraDot","trailingSpace","phenotype","locus","marker","repeat"})
    void rejectsInconsistentSt28(String defect) throws IOException {
        String row = report(5,"G/A");
        row = switch (defect) {
            case "prefix" -> row.replace("Signal.","Signal");
            case "extraDot" -> row.replace("Signal.","Signal..");
            case "trailingSpace" -> row.replace(ID,ID+" ");
            case "phenotype" -> row.replace("\tHIP\t","\tKNEE\t");
            case "locus" -> row.replace("\t2\t","\t3\t");
            case "marker" -> row.replace("rs4","rs44");
            default -> row+row;
        };
        Files.writeString(dir.resolve("source.tsv"),HEADER+row);
        try (var book = workbook("ok")) {
            assertThrows(IOException.class,()->ColocOaSignals.write(book,dir,manifest,warnings));
        }
        assertFalse(Files.exists(dir.resolve("signal-links.tsv")));
    }

    private DeepRipeWorkbook workbook(String defect) throws IOException {
        Path path = dir.resolve("signals.xlsx");
        try (var zip = new ZipOutputStream(Files.newOutputStream(path))) {
            member(zip,"xl/workbook.xml","<workbook><sheets><sheet name='ST3' id='s'/></sheets></workbook>");
            member(zip,"xl/_rels/workbook.xml.rels","<Relationships><Relationship Id='s' Type='test/worksheet'"
                    +" Target='worksheets/s.xml'/></Relationships>");
            var xml = new StringBuilder("<worksheet><sheetData>");
            row(xml,3,"Signal Identifier","Loci"," Signal within loci","Osteoarthritis phenotype",
                    "Variant",defect.equals("wrongHeader") ? "other" : "rsid","EA","NEA");
            for (int i=4; i<=965; i++) {
                if (i==965 && defect.equals("truncated")) break;
                // Repeated locus, signal number and phenotype are valid for different variants.
                int key = i==5 && defect.equals("duplicate") ? 4 : i;
                String variant = "1:"+(100+key)+"_G_A";
                String marker = key==6 ? variant : "rs"+key;
                row(xml,i,"Signal2.1_HIP_"+variant,"2","1",i==4 && defect.equals("wrongPhenotype") ? "KNEE" : "HIP",
                        variant,i==4 && defect.equals("wrongMarker") ? "." : marker,"A",
                        i==4 && defect.equals("wrongAlleles") ? "T" : "G");
            }
            member(zip,"xl/worksheets/s.xml",xml.append("</sheetData></worksheet>").toString());
        }
        return new DeepRipeWorkbook(path);
    }

    private static void row(StringBuilder xml,int row,String... values) {
        xml.append("<row r='").append(row).append("'>");
        for (int i=0;i<values.length;i++)
            xml.append("<c r='").append("ABCDEKLM".charAt(i)).append(row)
                    .append("' t='inlineStr'><is><t>").append(values[i]).append("</t></is></c>");
        xml.append("</row>");
    }

    private static void member(ZipOutputStream zip,String name,String xml) throws IOException {
        zip.putNextEntry(new ZipEntry(name));
        zip.write(xml.getBytes(StandardCharsets.UTF_8));
        zip.closeEntry();
    }
}

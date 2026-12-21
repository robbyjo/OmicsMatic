/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MaxQuantWorkbookTest {
    @TempDir Path dir;
    private static final String NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main";
    private static final String REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships";
    private static final String NAME = "Figure 3r proteomics volc";
    private static final String SHEET = "<sheet name=\"" + NAME + "\" r:id=\"s5\"/>";
    private static final String HEADER = """
            <row r="1"><c r="A1" t="s"><v>0</v></c><c r="B1" t="s"><v>1</v></c>
              <c r="C1" t="inlineStr"><is><t>logFC1</t></is></c><c r="D1" t="str"><v>note</v></c></row>
            """;
    private static final String DATA = """
            <row r="3"><c r="A3" t="s"><v>2</v></c><c r="B3"><v>0.310</v></c>
              <c r="C3" t="s"><v>3</v></c></row>
            """;

    private static void add(ZipOutputStream out, String key, String body) throws IOException {
        out.putNextEntry(new ZipEntry(key));
        out.write(body.getBytes(StandardCharsets.UTF_8));
        out.closeEntry();
    }

    private Path file(String sheet, String rows) throws IOException {
        Path file = Files.createTempFile(dir, "figure", ".xlsx");
        try (var out = new ZipOutputStream(Files.newOutputStream(file))) {
            add(out, "xl/workbook.xml", """
                    <workbook xmlns="%s" xmlns:r="%s"><sheets>
                    <sheet name="Unrelated" r:id="s1"/>%s</sheets></workbook>
                    """.formatted(NS, REL, sheet));
            add(out, "xl/_rels/workbook.xml.rels", """
                    <Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
                    <Relationship Id="s1" Type="%1$s/worksheet" Target="worksheets/sheet1.xml"/>
                    <Relationship Id="strings" Type="%1$s/sharedStrings" Target="sharedStrings.xml"/>
                    <Relationship Id="s5" Type="%1$s/worksheet" Target="/xl/worksheets/target.xml"/>
                    </Relationships>
                    """.formatted(REL));
            add(out, "xl/worksheets/sheet1.xml", "<worksheet xmlns=\"" + NS + "\"><sheetData/></worksheet>");
            add(out, "xl/worksheets/target.xml", "<worksheet xmlns=\"" + NS + "\"><sheetData>"
                    + rows + "</sheetData></worksheet>");
            add(out, "xl/sharedStrings.xml", """
                    <sst xmlns="%s"><si><t>Name</t></si><si><t>logp1</t></si>
                    <si><r><t>GR</t></r><r><t>P1</t></r></si><si><t>2.67029E-05</t></si></sst>
                    """.formatted(NS));
        }
        return file;
    }

    @Test void resolvesTheNamedPartAndKeepsSparseNamesAndOriginalNumberText() throws Exception {
        String rows = HEADER + DATA + """
                <row r="4"><c r="A4" s="1"/></row>
                <row r="6768"><c r="B6768"><v>0</v></c><c r="C6768"><v>-1.020</v></c></row>
                <row r="8560"><c r="D8560" t="str"><v>note</v></c></row>
                """;
        assertEquals(List.of(new MaxQuantWorkbook.Row(3, "GRP1", "0.310", "2.67029E-05"),
                             new MaxQuantWorkbook.Row(6768, "", "0", "-1.020")),
                MaxQuantWorkbook.read(file(SHEET, rows)));
    }

    private void reject(String sheet, String rows) throws IOException {
        Path path = file(sheet, rows);
        assertThrows(IOException.class, () -> MaxQuantWorkbook.read(path));
    }

    @Test void requiresOneExactSheetAndTheThreePublishedHeaders() throws Exception {
        reject(SHEET.replace(NAME, NAME + " 2"), HEADER + DATA);
        reject(SHEET + SHEET.replace("s5", "s2"), HEADER + DATA);
        reject(SHEET, HEADER.replace("logFC1", "logFC2") + DATA);
        reject(SHEET, DATA);
        reject(SHEET, HEADER);
    }

    @Test void rejectsMissingValuesFormulasAndErrorsEvenWithCachedNumbers() throws Exception {
        for (String cell : List.of("", "<c r=\"B3\"/>", "<c r=\"B3\"><f>1</f><v>1</v></c>",
                "<c r=\"B3\" t=\"e\"><v>#N/A</v></c>", "<c r=\"B3\"><v>NaN</v></c>",
                "<c r=\"B3\"><v>-0.1</v></c>", "<c r=\"B3\"><v>1e999</v></c>"))
            reject(SHEET, HEADER + DATA.replace("<c r=\"B3\"><v>0.310</v></c>", cell));
        reject(SHEET, HEADER + DATA.replace("<v>3</v>", "<v>900</v>"));
        reject(SHEET, HEADER + DATA.replace("<v>2</v>", "<v>2</v><v>2</v>"));
    }

    @Test void rejectsDuplicateRowsAndInconsistentCoordinates() throws Exception {
        reject(SHEET, HEADER + DATA + DATA);
        reject(SHEET, HEADER + DATA.replace("C3", "B3"));
        reject(SHEET, HEADER + DATA.replace("A3", "A2"));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Document;

class HecaForestTest {
    private static final String HEADER = "celltype\tlogOR\tCI_lower95\tCI_upper95\tP.value\tFDR\n";
    private static final String R_NAMES = "\"log OR\"\t\"CI (lower 95%)\"\t\"CI (upper 95%)\"\t\"P-value\"\t\"FDR\"\n";
    @TempDir Path dir;
    private final Map<String,Object> manifest = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private static List<String> readTable(Path path) throws IOException {
        // Commons CSV quotes fields beginning with a hash, including the color columns.
        var rows = new ArrayList<String>();
        try (var reader = Files.newBufferedReader(path);
             var table = org.apache.commons.csv.CSVFormat.TDF.parse(reader)) {
            for (var row : table) {
                assertEquals(11, row.size());
                rows.add(String.join("\t", row));
            }
        }
        return rows;
    }

    private List<String> run(String input) throws Exception {
        Path source = Files.writeString(dir.resolve("input.tsv"), input);
        HecaForest.run(Map.of("input", source.toString()), dir, manifest, warnings);
        return readTable(dir.resolve("forest.tsv"));
    }

    private Document plot() throws Exception {
        var f = DocumentBuilderFactory.newInstance();
        f.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        return f.newDocumentBuilder().parse(dir.resolve("forest.svg").toFile());
    }

    @Test void sixPrintedRowsAreOnlyAPartialPanelAndKeepTheirOriginalPAndFdr() throws Exception {
        // HECA notebook 4, head(res). Reverse a pair to verify lower-CI sorting.
        List<String> table = run(HEADER
                + "ePV_1a\t-2.801400\t-4.592135\t-1.0106660\t0.002168003\t0.02054433\n"
                + "Plasma_B_Cell\t-3.453359\t-6.602697\t-0.3040211\t0.031617883\t0.06982282\n"
                + "CD4_T\t-2.600258\t-4.361426\t-0.8390896\t0.003805854\t0.02054433\n"
                + "uNK3\t-2.390607\t-3.962562\t-0.8186515\t0.002875532\t0.02054433\n"
                + "Red_Blood_Cell\t-2.282707\t-3.936531\t-0.6288819\t0.006824110\t0.02085742\n"
                + "uNK2\t-2.336350\t-3.914677\t-0.7580233\t0.003715828\t0.02054433\n");
        assertEquals("celltype\tlogOR\tCI_lower95\tCI_upper95\tP.value\tFDR\tsignificant\tlineage\tcolors\tlabel\tinterval_color",
                table.get(0));
        assertEquals(List.of("Plasma_B_Cell", "ePV_1a", "CD4_T", "uNK3", "Red_Blood_Cell", "uNK2"),
                table.stream().skip(1).map(line -> line.split("\t")[0]).toList());
        assertTrue(table.get(1).endsWith("\t0.031617883\t0.06982282\tno\tImmune\t#0a0a0a\tPlasma B Cell\t#bababa"));
        assertTrue(table.get(2).endsWith("\t0.002168003\t0.02054433\tno\tMesenchymal\t#0a0a0a\tePV 1a\t#bababa"));
        assertEquals(0, manifest.get("highlighted"));
        assertEquals(6, manifest.get("panel_matched"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Partial panel")));
        var svg = plot();
        assertTrue(svg.getDocumentElement().getTextContent().contains("6 of 53"));
        var dots = svg.getElementsByTagName("circle");
        assertEquals(6, dots.getLength());
        double yFirst = Double.parseDouble(dots.item(0).getAttributes().getNamedItem("cy").getNodeValue());
        double yLast = Double.parseDouble(dots.item(5).getAttributes().getNamedItem("cy").getNodeValue());
        assertTrue(yFirst > yLast);
    }

    @Test void quotedRRowNamesAndGzipWorkThroughCli() throws Exception {
        Path file = dir.resolve("forest.tsv.gz"), out = dir.resolve("out");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
            gzip.write((R_NAMES + "\"dStromal_mid\"\t1\t.1\t1.9\t4e-3\t.02\n"
                    + "\"Immune_Myeloid\"\t1\t0\t2\t.01\t.02\n"
                    + "\"Immune_Lymphoid\"\t2\t1\t3\t.002\t.01\n").getBytes(StandardCharsets.UTF_8));
        }
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            int status = HecaFgwasCli.run(new String[]{"forest", "--input", file.toString(), "--out", out.toString()},
                    stream, stream);
            assertEquals(0, status, bytes.toString(StandardCharsets.UTF_8));
        }
        List<String> rows = readTable(out.resolve("forest.tsv"));
        assertEquals(2, rows.size());
        assertEquals("dStromal_mid\t1.0\t0.1\t1.9\t0.004\t0.02\t< FDR 0.05\tMesenchymal\t#d59adb\tdStromal mid\t#eb8d00",
                rows.get(1));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Partial panel"));
        assertTrue(Files.readString(out.resolve("forest.svg")).contains("2 pooled excluded"));
    }

    @Test void strictRuleAllLineagesAndEqualLowerBoundsFollowNotebookOrder() throws Exception {
        var rows = run(HEADER + "SOX9_basalis\t1\t0\t2\t.01\t.05\n"
                + "eM1\t0\t0\t0\t.01\t.03\n"
                + "HOXA13\t1\t0\t2\t.01\t.04999\n"
                + "Lymphatic\t1\t0\t2\t.01\t.03\n"
                + "preGlandular\t1\t0\t2\t.01\t.03\n"
                + "mPV\t1\t0\t2\t.01\t.03\n");
        assertTrue(rows.get(1).endsWith("\tno\tEpithelial\t#0a0a0a\tSOX9 basalis\t#bababa"));
        assertTrue(rows.get(2).endsWith("\tno\tImmune\t#0a0a0a\teM1\t#bababa"));
        assertTrue(rows.get(3).endsWith("\t< FDR 0.05\tImmune\t#6fb07f\tHOXA13\t#eb8d00"));
        assertTrue(rows.get(4).endsWith("\t< FDR 0.05\tEndothelial\t#e0b282\tLymphatic\t#eb8d00"));
        assertTrue(rows.get(5).endsWith("\t< FDR 0.05\tEpithelial\t#199de5\tpreGlandular\t#eb8d00"));
        assertTrue(rows.get(6).endsWith("\t< FDR 0.05\tMesenchymal\t#d59adb\tmPV\t#eb8d00"));
        assertEquals(4, manifest.get("highlighted"));
    }

    @Test void fullInputHasFiftyOnePlottedRowsAndNoPartialWarning() throws Exception {
        var input = new StringBuilder(R_NAMES.replace("\"", ""));
        for (String id : HecaForest.PANEL) input.append(id).append("\t0\t0\t0\t1\t1\n");
        assertEquals(52, run(input.toString()).size());
        assertEquals(53, manifest.get("input_rows"));
        assertEquals(2, manifest.get("pooled_excluded"));
        assertEquals(51, manifest.get("plotted"));
        assertEquals(51, plot().getElementsByTagName("circle").getLength());
        assertTrue(warnings.stream().noneMatch(s -> s.contains("Partial panel")));
        assertFalse(Files.readString(dir.resolve("forest.svg")).contains("NaN"));
    }

    @Test void escapesMarkupAndKeepsAxisFiniteForExtremeEstimates() throws Exception {
        run(HEADER + "X_&_<script>\t1\t-1.79e308\t1.79e308\t0\t1\n");
        var svg = plot();
        assertEquals(0, svg.getElementsByTagName("script").getLength());
        assertTrue(svg.getDocumentElement().getTextContent().contains("X & <script>"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("outside")));
        assertFalse(Files.readString(dir.resolve("forest.svg")).contains("Infinity"));
    }

    @Test void rejectsMalformedTablesBeforeWritingOutputs() {
        String valid = "CD4_T\t1\t0\t2\t.03\t.1\n";
        for (String invalid : List.of(HEADER, HEADER.replace("FDR", "P.value") + valid,
                R_NAMES + "1\t0\t2\t.03\t.1\n", HEADER + valid + valid,
                HEADER + valid + valid.replace("CD4_T", "CD4 T"),
                HEADER + valid.replace("CD4_T", "Immune_Lymphoid"),
                HEADER + valid.replace("CD4_T", ""), HEADER + valid.replace("CD4_T", "A\u0001"),
                HEADER + "A\tNaN\t0\t2\t.1\t.1\n", HEADER + "A\t1\t0\t1e999\t.1\t.1\n",
                HEADER + "A\t1\t2\t3\t.1\t.1\n", HEADER + "A\t1\t0\t.9\t.1\t.1\n",
                HEADER + "A\t1\t0\t2\t-.1\t0\n", HEADER + "A\t1\t0\t2\t0\t1.1\n",
                HEADER + valid + "Immune_Myeloid\t1\t0\t2\tNA\t.1\n")) {
            assertThrows(IOException.class, () -> run(invalid), invalid);
            assertFalse(Files.exists(dir.resolve("forest.svg")));
            assertFalse(Files.exists(dir.resolve("forest.tsv")));
        }
    }
}

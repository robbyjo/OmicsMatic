/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.zip.ZipFile;
import javax.xml.XMLConstants;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import org.w3c.dom.Element;
import org.xml.sax.SAXException;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R037 Table.S5. Descriptive rarity among the 95 published associations, in workbook order. */
final class PopulationR037 {
    private PopulationR037() {}

    static final String SHA = "40854e9ee36bdce7ed60e923180addc21fa514eaeaa328e28ce7ebdc361001f7";
    private static final String FILE = "41586_2025_9350_MOESM3_ESM.xlsx";
    private static final String SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/" + FILE;
    private static final String NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main";
    private static final String[] COLUMNS = ("source_row phecode trait id chrom pos nea ea tpmi_eaf_raw tpmi_eaf "
            + "afr_raw afr_af afr_maf amr_raw amr_af amr_maf sas_raw sas_af sas_maf nfe_raw nfe_af nfe_maf "
            + "four_maf_lt_005 nfe_maf_lt_001").split(" ");
    private static final BigDecimal FIVE = new BigDecimal("0.05");
    private static final BigDecimal ONE = new BigDecimal("0.01");

    static void run(AnalysisFileSupport.Pin input, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        input.check();
        if (!SHA.equals(input.sha256()))
            throw new IOException("R037 workbook SHA-256 mismatch. Restore the unmodified " + FILE + " from " + SOURCE);
        var rows = read(input.path());
        input.check();
        if (!SHA.equals(FollowupSupport.hash(input.path())))
            throw new IOException("R037 workbook changed. Restore the original file and retry in a new directory");
        if (rows.size() != 95) throw new IOException("Expected 95 published R037 Table.S5 associations");
        manifest.put("r037_source", SOURCE);
        manifest.put("r037_workbook_sha256", SHA);
        manifest.put("r037_worksheet", "Table.S5");
        manifest.put("r037_populations", List.of("AFR", "AMR", "SAS", "NFE"));
        manifest.put("r037_frequency_basis", "Table.S5 three-decimal display, min(f,1-f)");
        audit(rows, dir, manifest, warnings);
    }

    // Retain Excel's stored numeric tokens separately from the sheet's three-place display.
    private record Freq(String raw, BigDecimal displayed) {
        static Freq of(String raw, String cell) throws IOException {
            if (raw == null || raw.isBlank()) return new Freq("NA", null);
            try {
                var x = new BigDecimal(raw);
                if (x.signum() >= 0 && x.compareTo(BigDecimal.ONE) <= 0)
                    return new Freq(raw, x.setScale(3, RoundingMode.HALF_UP));
            } catch (NumberFormatException ignored) { }
            throw new IOException("Invalid R037 allele frequency at " + cell);
        }
        BigDecimal minor() { return displayed.min(BigDecimal.ONE.subtract(displayed)); }
        String af() { return displayed == null ? "NA" : displayed.toPlainString(); }
        String maf() { return displayed == null ? "NA" : minor().toPlainString(); }
    }

    private static final class Counts {
        int yes, no, unresolved;
        String assess(BigDecimal cutoff, Freq... groups) {
            for (var g : groups) {
                if (g.displayed == null) {
                    unresolved++;
                    return "UNRESOLVED";
                }
            }
            for (var g : groups) {
                if (g.minor().compareTo(cutoff) >= 0) {
                    no++;
                    return "NO";
                }
            }
            yes++;
            return "YES";
        }
        void report(VariantScoreAnalysis.TableWriter writer, String name, int paperCount, List<String> warnings)
                throws IOException {
            writer.printRecord(name, yes + no + unresolved, yes + no, yes, no, unresolved, paperCount,
                    yes == paperCount ? "MATCH" : "DIFFERENT");
            if (yes != paperCount)
                warnings.add("WARNING. R037 " + name + " differs from the paper. Check published.tsv and source precision.");
        }
    }

    static void audit(List<Map<String,String>> rows, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var ids = new HashSet<String>();
        var four = new Counts();
        var nfeOnly = new Counts();
        int n = 3, zeros = 0;
        try (var out = output(dir, "published.tsv", COLUMNS)) {
            for (var row : rows) {
                n++;
                for (var col : List.of("A","B","C","D","E","F","G","H"))
                    if (row.getOrDefault(col, "").isBlank()) throw new IOException("Missing R037 value at " + col + n);
                String id = row.get("C");
                if (!ids.add(id)) throw new IOException("Duplicate R037 variant ID at row " + n);
                var tpmi = Freq.of(row.get("H"), "H" + n);
                // P (EAS) and S (Finnish) are outside the four-population comparison in the paper.
                var afr = Freq.of(row.get("N"), "N" + n);
                var amr = Freq.of(row.get("O"), "O" + n);
                var sas = Freq.of(row.get("Q"), "Q" + n);
                var nfe = Freq.of(row.get("R"), "R" + n);
                if (nfe.displayed != null && nfe.displayed.signum() == 0) zeros++;
                out.printRecord(n,row.get("A"),row.get("B"),id,row.get("D"),row.get("E"),row.get("F"),row.get("G"),
                        tpmi.raw,tpmi.af(),afr.raw,afr.af(),afr.maf(),amr.raw,amr.af(),amr.maf(),
                        sas.raw,sas.af(),sas.maf(),nfe.raw,nfe.af(),nfe.maf(),
                        four.assess(FIVE, afr, amr, sas, nfe),nfeOnly.assess(ONE, nfe));
            }
        }
        try (var out = output(dir, "summary.tsv", "criterion","rows","assessed","yes","no","unresolved",
                "paper_count","agreement")) {
            four.report(out, "four_maf_lt_005", 30, warnings);
            nfeOnly.report(out, "nfe_maf_lt_001", 33, warnings);
        }
        manifest.put("r037_associations", rows.size());
        manifest.put("r037_four_below_005", four.yes);
        manifest.put("r037_four_unresolved", four.unresolved);
        manifest.put("r037_nfe_below_001", nfeOnly.yes);
        manifest.put("r037_nfe_unresolved", nfeOnly.unresolved);
        manifest.put("r037_nfe_displayed_zero", zeros);
        if (four.unresolved != 0)
            warnings.add("WARNING. " + four.unresolved + " rows lack one or more population frequencies. "
                    + "Keep UNRESOLVED rows separate from zero frequencies. Review published.tsv.");
        warnings.add("WARNING. R037 reports descriptive counts at Table.S5 display precision. "
                + "A displayed zero cannot establish absence. Verify unrounded data before filtering. "
                + "EA and NEA are study labels. Check build, strand and allele alignment separately.");
    }

    // Only the pinned edition is accepted. The worksheet and shared-string parts have fixed paths.
    private static Element xml(ZipFile zip, DocumentBuilder parser, String path) throws IOException, SAXException {
        var entry = zip.getEntry(path);
        int limit = 1 << 20;
        if (entry == null || entry.getSize() < 1 || entry.getSize() > limit)
            throw new IOException("Missing or oversized R037 workbook part " + path);
        try (var in = zip.getInputStream(entry)) {
            byte[] data = in.readNBytes(limit + 1);
            if (data.length != entry.getSize()) throw new IOException("Unexpected R037 workbook part length");
            return parser.parse(new ByteArrayInputStream(data)).getDocumentElement();
        }
    }

    private static List<Map<String,String>> read(Path path) throws Exception {
        var factory = DocumentBuilderFactory.newDefaultNSInstance();
        factory.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING, true);
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD, "");
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA, "");
        var parser = factory.newDocumentBuilder();
        try (var zip = new ZipFile(path.toFile())) {
            var strings = xml(zip,parser,"xl/sharedStrings.xml").getElementsByTagNameNS(NS,"si");
            var sheet = xml(zip,parser,"xl/worksheets/sheet5.xml");
            if (sheet.getElementsByTagNameNS(NS,"f").getLength() != 0)
                throw new IOException("Expected formula-free R037 Table.S5");
            var rows = sheet.getElementsByTagNameNS(NS,"row");
            var body = new ArrayList<Map<String,String>>();
            for (int i = 0; i < rows.getLength(); i++) {
                var element = (Element) rows.item(i);
                String number = Integer.toString(i + 1);
                if (!number.equals(element.getAttribute("r"))) throw new IOException("Unexpected R037 row order");
                var cells = element.getElementsByTagNameNS(NS,"c");
                var row = new HashMap<String,String>();
                for (int j = 0; j < cells.getLength(); j++) {
                    var cell = (Element) cells.item(j);
                    String address = cell.getAttribute("r");
                    if (!address.matches("[A-Z]+" + number)) throw new IOException("Unexpected R037 cell address");
                    String column = address.substring(0,address.length()-number.length());
                    var value = cell.getElementsByTagNameNS(NS,"v").item(0);
                    if (value == null) continue;
                    String text = value.getTextContent();
                    if (cell.getAttribute("t").equals("s")) {
                        var item = strings.item(Integer.parseInt(text));
                        if (item == null) throw new IOException("Invalid R037 shared string at " + address);
                        text = item.getTextContent();
                    }
                    if (row.put(column,text) != null) throw new IOException("Repeated R037 cell " + address);
                }
                if (i == 2) {
                    String[] headers = "Phecode/abbr. Disease/trait rsID CHR POS NEA EA EAF AFR AMR EAS SAS NFE Fin".split(" ");
                    String columns = "ABCDEFGHNOPQRS";
                    for (int j = 0; j < columns.length(); j++)
                        if (!headers[j].equals(row.get(columns.substring(j,j+1))))
                            throw new IOException("Unexpected R037 Table.S5 header at " + columns.charAt(j) + "3");
                } else if (i >= 3) body.add(row);
            }
            return body;
        }
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.ZipFile;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamConstants;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.XMLStreamReader;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Aggregate homLoF counts from R044 Supplementary Tables 7 and 8, joined on Ensembl gene ID. */
final class HomLofR044 {
    private HomLofR044() {}

    static final String SHA = "8c9dbc6a4c31d754c30425b28b61bee89f21c6c42b766c98559640391ddfe26b";
    private static final String SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13489957.1/"
            + "41586_2026_10667_MOESM3_ESM.xlsx";
    private static final List<String> CODES = List.of("PGR","NFE","SAS","AFR","FIN","REM","AMR","EAS","ASJ","MID","AMI");
    private static final List<String> NAMES = List.of("PGR", "Non-Finnish European", "South Asian",
            "African/African American", "Finnish", "Remaining", "Admixed American", "East Asian",
            "Ashkenazi Jewish", "Middle Eastern", "Amish");

    static record Data(int population, Map<String,Integer> carriers, Map<String,Integer> sizes,
                       Map<String,Integer> observed) {}

    static Data read(AnalysisFileSupport.Pin input, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        input.check();
        if (!SHA.equals(input.sha256()))
            throw new IOException("R044 workbook SHA-256 mismatch. Restore the unmodified workbook from " + SOURCE);
        var factory = XMLInputFactory.newDefaultFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD, false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES, false);
        List<String[]> s7, s8;
        try (var zip = new ZipFile(input.path().toFile())) {
            var labels = strings(part(zip, factory, "xl/sharedStrings.xml", 1 << 20));
            s7 = rows(part(zip, factory, "xl/worksheets/sheet7.xml", 2 << 20), labels, 7, 4);
            s8 = rows(part(zip, factory, "xl/worksheets/sheet8.xml", 5 << 20), labels, 8, 14);
        } catch (XMLStreamException | NumberFormatException | IndexOutOfBoundsException ex) {
            throw new IOException("Cannot read R044 S7 and S8. Restore the original workbook from " + SOURCE, ex);
        }
        input.check();
        if (!SHA.equals(FollowupSupport.hash(input.path())))
            throw new IOException("R044 workbook changed. Restore the original file and retry in a new directory");
        return audit(s7, s8, dir, manifest, warnings);
    }

    private static Data audit(List<String[]> s7, List<String[]> s8, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        if (s7.size() < 2 || s8.size() < 3 || !"Ensembl (v107) Gene ".equals(s7.get(0)[0])
                || !"Number of homLoF-carrying Individuals".equals(s7.get(0)[2])
                || !"gnomAD v4.1".equals(s8.get(0)[3]) || !"ENSG".equals(s8.get(1)[0])
                || !"homLoF Populations".equals(s8.get(1)[13]))
            throw new IOException("Unexpected R044 S7 or S8 headers. Restore the published workbook");
        int[] n = new int[CODES.size()], observed = new int[n.length], exclusive = new int[n.length];
        var sizes = new LinkedHashMap<String,Integer>();
        int external = 0;
        for (int i = 0; i < n.length; i++) {
            String header = s8.get(1)[i + 2], prefix = NAMES.get(i) + "\nn=";
            if (header == null || !header.startsWith(prefix))
                throw new IOException("Expected R044 S8 population " + NAMES.get(i) + " in column " + (char)('C' + i));
            n[i] = positive(header.substring(prefix.length()).replace(",", ""), "S8 " + CODES.get(i) + " size");
            if (i != 0) {
                sizes.put(CODES.get(i), n[i]);
                external = Math.addExact(external, n[i]);
            }
        }
        // S7 C counts individuals per gene. Summing the variant counts in D can count a person twice.
        var carriers = new LinkedHashMap<String,Integer>();
        int singletons = 0;
        for (int r = 1; r < s7.size(); r++) {
            String[] row = s7.get(r);
            int count = positive(row[2], "S7 C" + (r + 1));
            if (count > n[0] || !gene(row[0]) || carriers.putIfAbsent(row[0], count) != null)
                throw new IOException("Invalid R044 S7 carrier count or missing/duplicate gene at row " + (r + 1));
            if (count == 1) singletons++;
        }
        var seen = new HashSet<String>();
        int nonSasOnly = 0, sas = CODES.indexOf("SAS");
        for (int r = 2; r < s8.size(); r++) {
            String[] row = s8.get(r);
            if (!gene(row[0]) || !seen.add(row[0]))
                throw new IOException("Invalid or duplicate R044 S8 gene at row " + (r + 1));
            int total = 0, last = -1;
            for (int i = 0; i < n.length; i++) {
                if ("1".equals(row[i + 2])) {
                    observed[i]++;
                    total++;
                    last = i;
                } else if (!"0".equals(row[i + 2])) {
                    throw new IOException("Invalid R044 S8 population flag at " + (char)('C' + i) + (r + 1));
                }
            }
            if (total != positive(row[13], "S8 N" + (r + 1)))
                throw new IOException("R044 S8 population total disagrees with C:M at row " + (r + 1));
            if (total == 1) exclusive[last]++;
            boolean pgr = "1".equals(row[2]);
            if (pgr != carriers.containsKey(row[0]))
                throw new IOException("R044 S7 and S8 disagree on PGR membership at S8 row " + (r + 1));
            // A PGR gene shared only with South Asians also qualifies for this second comparison.
            if (pgr && total - ("1".equals(row[2 + sas]) ? 1 : 0) == 1) nonSasOnly++;
        }
        if (observed[0] != carriers.size()) throw new IOException("R044 S7 contains genes absent from S8");

        var counts = new LinkedHashMap<String,Integer>();
        try (var out = output(dir, "populations.tsv", "population", "participants", "observed", "exclusive")) {
            for (int i = 0; i < n.length; i++) {
                out.printRecord(CODES.get(i), n[i], observed[i], exclusive[i]);
                if (i != 0) counts.put(CODES.get(i), observed[i]);
            }
        }
        manifest.put("r044_source", SOURCE);
        manifest.put("r044_workbook_sha256", SHA);
        manifest.put("r044_carrier_basis", "S7 column C, individuals per Ensembl v107 gene. Counts overlap across genes.");
        manifest.put("r044_presence_basis", "S8 columns C:M, PGR and ten gnomAD v4.1 populations");
        // Article counts are comparators only. Retain the workbook-derived values even on disagreement.
        compare(manifest, warnings, "pgr_participants", n[0], 173303);
        compare(manifest, warnings, "gnomad_participants", external, 807162);
        compare(manifest, warnings, "gnomad_non_sas_participants", external - n[sas], 761616);
        compare(manifest, warnings, "pgr_genes", observed[0], 6476);
        compare(manifest, warnings, "pgr_single_carrier_genes", singletons, 2397);
        compare(manifest, warnings, "pgr_only", exclusive[0], 2298);
        compare(manifest, warnings, "pgr_only_vs_non_sas", nonSasOnly, 3323);
        compare(manifest, warnings, "any_population_genes", seen.size(), 7954);
        return new Data(n[0], Collections.unmodifiableMap(carriers), Collections.unmodifiableMap(sizes),
                Collections.unmodifiableMap(counts));
    }

    private static void compare(Map<String,Object> manifest, List<String> warnings, String key, int count, int paper) {
        manifest.put("r044_" + key, count);
        if (count != paper)
            warnings.add("WARNING. R044 " + key + " is " + count + " in S7/S8 and " + paper
                    + " in the article. Review populations.tsv and the source tables before interpretation.");
    }

    private static boolean gene(String value) {
        return value != null && value.matches("ENSG[0-9]{11}");
    }

    private static int positive(String value, String field) throws IOException {
        try {
            int n = Integer.parseInt(value);
            if (n > 0) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a positive integer in R044 " + field);
    }

    private static XMLStreamReader part(ZipFile zip, XMLInputFactory factory, String name, int limit)
            throws IOException, XMLStreamException {
        var entry = zip.getEntry(name);
        if (entry == null || entry.getSize() < 1 || entry.getSize() > limit)
            throw new IOException("Missing or oversized R044 workbook part " + name);
        try (var in = zip.getInputStream(entry)) {
            byte[] bytes = in.readNBytes(limit + 1);
            if (bytes.length != entry.getSize()) throw new IOException("Unexpected R044 part length for " + name);
            return factory.createXMLStreamReader(new ByteArrayInputStream(bytes));
        }
    }

    private static List<String> strings(XMLStreamReader xml) throws XMLStreamException {
        var labels = new ArrayList<String>();
        var text = new StringBuilder();
        try {
            while (xml.hasNext()) {
                int event = xml.next();
                if (event == XMLStreamConstants.START_ELEMENT && "t".equals(xml.getLocalName()))
                    text.append(xml.getElementText());
                if (event == XMLStreamConstants.END_ELEMENT && "si".equals(xml.getLocalName())) {
                    labels.add(text.toString());
                    text.setLength(0);
                }
            }
            return labels;
        } finally { xml.close(); }
    }

    private static List<String[]> rows(XMLStreamReader xml, List<String> labels, int sheet, int width)
            throws XMLStreamException, IOException {
        var rows = new ArrayList<String[]>();
        int column = 0;
        String type = null;
        try {
            while (xml.hasNext()) {
                if (xml.next() != XMLStreamConstants.START_ELEMENT) continue;
                switch (xml.getLocalName()) {
                    case "row" -> {
                        if (!Integer.toString(rows.size() + 1).equals(xml.getAttributeValue(null, "r")))
                            throw new IOException("Unexpected R044 row order in S" + sheet);
                        rows.add(new String[width]);
                        column = 0;
                    }
                    case "c" -> {
                        String cell = xml.getAttributeValue(null, "r");
                        if (column >= width || !((char)('A' + column) + Integer.toString(rows.size())).equals(cell))
                            throw new IOException("Unexpected R044 cell " + cell + " in S" + sheet);
                        type = xml.getAttributeValue(null, "t");
                        if (sheet == 8 && rows.size() > 2 && column >= 2 && column <= 12 && !"b".equals(type))
                            throw new IOException("Expected a boolean at R044 S8 " + cell);
                        column++;
                    }
                    case "v" -> {
                        String v = xml.getElementText();
                        rows.get(rows.size() - 1)[column - 1] = "s".equals(type) ? labels.get(Integer.parseInt(v)) : v;
                    }
                    case "f" -> throw new IOException("Expected formula-free R044 S" + sheet);
                }
            }
            return rows;
        } finally { xml.close(); }
    }
}

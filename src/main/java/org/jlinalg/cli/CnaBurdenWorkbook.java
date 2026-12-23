/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.zip.ZipFile;
import javax.xml.XMLConstants;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import javax.xml.parsers.ParserConfigurationException;
import org.w3c.dom.Element;
import org.xml.sax.SAXException;
import org.xml.sax.helpers.DefaultHandler;

/** Bounded, value-only import of R006, P042 and P144 supplement tables. */
final class CnaBurdenWorkbook {
    private CnaBurdenWorkbook() {}
    private static final String REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships";
    private static final int MAX_XML = 4 * 1024 * 1024;

    static List<List<String>> read(Path path, int table) throws IOException {
        if (table != 1 && table != 3 && table != 5 && table != 6 && table != 7) throw new IOException("Choose R006 supplementary table 1, 3, 5, 6 or 7");
        String name = table == 1 ? "Supp table 1" : "supp table " + table;
        return sheet(path, name, (data, strings) -> rows(data, table, strings));
    }

    private interface Reader<T> {
        T read(Element data, List<String> strings) throws IOException;
    }

    private static <T> T sheet(Path path, String name, Reader<T> reader) throws IOException {
        try (var zip = new ZipFile(path.toFile())) {
            if (zip.stream().map(e -> e.getName()).distinct().count() != zip.size())
                throw new IOException("Duplicate workbook parts");
            var factory = DocumentBuilderFactory.newDefaultNSInstance();
            factory.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING, true);
            factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD, "");
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA, "");
            var parser = factory.newDocumentBuilder();
            parser.setErrorHandler(new DefaultHandler());
            String id = null;
            for (Element sheet : children(one(xml(zip, parser, "xl/workbook.xml"), "sheets"), "sheet")) {
                if (!name.equals(sheet.getAttribute("name"))) continue;
                if (id != null) throw new IOException("Duplicate worksheet " + name);
                id = sheet.getAttributeNS(REL, "id");
            }
            if (id == null || id.isBlank()) throw new IOException("Missing worksheet " + name);
            String part = null;
            var strings = new ArrayList<String>();
            var rels = xml(zip, parser, "xl/_rels/workbook.xml.rels");
            var ids = new HashSet<String>();
            boolean shared = false;
            for (Element link : children(rels, "Relationship")) {
                String key = link.getAttribute("Id");
                if (key.isEmpty() || !ids.add(key)) throw new IOException("Invalid workbook relationship ID");
                String type = link.getAttribute("Type");
                if (key.equals(id)) {
                    if (!type.equals(REL + "/worksheet")) throw new IOException("Expected a worksheet for " + name);
                    part = internal(link);
                } else if (type.equals(REL + "/sharedStrings")) {
                    if (shared) throw new IOException("Duplicate shared string table");
                    shared = true;
                    for (var entry : children(xml(zip, parser, internal(link)), "si")) strings.add(text(entry));
                }
            }
            if (part == null) throw new IOException("Missing worksheet relationship for " + name);
            var sheet = xml(zip, parser, part);
            if (sheet.getElementsByTagNameNS("*", "f").getLength() != 0)
                throw new IOException("Remove formulas from " + name + " and use the original values");
            return reader.read(one(sheet, "sheetData"), strings);
        } catch (ParserConfigurationException | SAXException | IllegalArgumentException e) {
            // Parser diagnostics can contain identifiers or other cell text.
            throw new IOException("Invalid workbook XML or cell encoding in " + name);
        }
    }

    // The original ST12 has a title at row 1, headers at row 4, and a footnote at row 1370.
    // Only materialize ID, PAM50 and deletion status. The caller verifies the original digest.
    static List<List<String>> genotypes(Path path) throws IOException {
        return sheet(path, "ST12", (data, strings) -> {
            var records = new ArrayList<List<String>>();
            var ids = new HashSet<String>();
            for (Element row : children(data, "row")) {
                int n = Integer.parseInt(row.getAttribute("r"));
                if (n < 4 || n > 1368) continue;
                if (n > 4 && n != records.size() + 5) throw new IOException("Unexpected row order in ST12");
                var fields = new java.util.HashMap<String,String>();
                for (Element cell : children(row, "c")) {
                    String ref = cell.getAttribute("r");
                    if (ref.equals("A" + n) || ref.equals("P" + n) || ref.equals("S" + n)) {
                        if (fields.put(ref, value(cell, strings)) != null)
                            throw new IOException("Duplicate ST12 cell in row " + n);
                    }
                }
                if (fields.size() != 3 || fields.values().stream().anyMatch(String::isBlank))
                    throw new IOException("Missing ID, PAM50 or deletion status in ST12 row " + n);
                String id = fields.get("A" + n), subtype = fields.get("P" + n), call = fields.get("S" + n);
                if (n == 4) {
                    if (!id.equals("ID") || !subtype.equals("PAM50") || !call.equals("APOBEC3A/3B germline deletion"))
                        throw new IOException("Unexpected ST12 headers");
                } else {
                    if (!ids.add(id)) throw new IOException("Duplicate ST12 identifier in row " + n);
                    records.add(List.of(subtype, call));
                }
            }
            if (records.size() != 1364) throw new IOException("Expected 1364 observations in P042 ST12");
            return records;
        });
    }

    // Only the two count tables of the digest-checked P144 workbook. In Table 2
    // data records begin with an extra index, absent from the header.
    static List<List<String>> binomial(Path path, int table) throws IOException {
        if (table != 2 && table != 4) throw new IOException("Choose P144 Table 2 or 4");
        String name = "Supplementary Table " + table;
        return sheet(path, name, (data, strings) -> {
            var fields = new ArrayList<List<String>>();
            String columns = table == 2 ? "ABCJKMNO" : "ABDEFG";
            for (var row : children(data,"row")) {
                int n = Integer.parseInt(row.getAttribute("r"));
                if (n <= 2) continue;
                var values = new ArrayList<String>();
                if (n != fields.size() + 3) throw new IOException("Unexpected P144 row order");
                for (var cell : children(row,"c")) {
                    String ref = cell.getAttribute("r");
                    if (values.size() < columns.length() && ref.equals(columns.charAt(values.size()) + Integer.toString(n)))
                        values.add(value(cell, strings));
                }
                if (values.size() != columns.length()) throw new IOException("Missing P144 fields in " + name);
                fields.add(values);
            }
            if (fields.size() != (table == 2 ? 138 : 26)) throw new IOException("Unexpected size of " + name);
            return fields;
        });
    }

    private static String internal(Element link) throws IOException {
        String target = link.getAttribute("Target");
        if ("External".equals(link.getAttribute("TargetMode")) || target.isBlank() || target.contains(".."))
            throw new IOException("Expected an internal workbook relationship");
        return target.startsWith("/") ? target.substring(1) : "xl/" + target;
    }

    private static Element xml(ZipFile zip, DocumentBuilder parser, String name) throws IOException, SAXException {
        var part = zip.getEntry(name);
        if (part == null || part.getSize() < 1 || part.getSize() > MAX_XML)
            throw new IOException("Missing or oversized workbook part");
        try (var in = zip.getInputStream(part)) {
            byte[] data = in.readNBytes(MAX_XML + 1);
            if (data.length != part.getSize()) throw new IOException("Inconsistent workbook part size");
            return parser.parse(new ByteArrayInputStream(data)).getDocumentElement();
        }
    }

    private static List<Element> children(Element parent, String tag) {
        var result = new ArrayList<Element>();
        for (var node = parent.getFirstChild(); node != null; node = node.getNextSibling())
            if (node instanceof Element e && tag.equals(e.getLocalName())) result.add(e);
        return result;
    }

    private static Element one(Element parent, String tag) throws IOException {
        var list = children(parent, tag);
        if (list.size() != 1) throw new IOException("Expected exactly one " + tag + " element in the workbook");
        return list.get(0);
    }

    private static String text(Element container) throws IOException {
        var runs = children(container, "r");
        if (runs.isEmpty()) return one(container, "t").getTextContent();
        if (!children(container, "t").isEmpty()) throw new IOException("Ambiguous rich text in workbook");
        var value = new StringBuilder();
        for (Element run : runs) value.append(one(run, "t").getTextContent());
        return value.toString();
    }

    private static String value(Element cell, List<String> strings) throws IOException {
        String type = cell.getAttribute("t");
        if (type.equals("inlineStr")) {
            if (!children(cell, "v").isEmpty()) throw new IOException("Ambiguous inline string");
            return text(one(cell, "is"));
        }
        if (!children(cell, "is").isEmpty()) throw new IOException("Unexpected inline string");
        String raw = one(cell, "v").getTextContent();
        return switch (type) {
            case "s" -> {
                int index = Integer.parseInt(raw);
                if (index < 0 || index >= strings.size()) throw new IOException("Invalid shared string reference");
                yield strings.get(index);
            }
            case "", "n", "str" -> raw;
            default -> throw new IOException("Unexpected cell type in R006 worksheet");
        };
    }

    private static List<List<String>> rows(Element data, int table, List<String> strings) throws IOException {
        List<String> header = switch (table) {
            case 1 -> List.of("Recurrently mutated genes", "Black patients (n=100)", "White patients (n=323)");
            case 3 -> List.of("Gene");
            case 7 -> List.of("Sample ID", "Percent", "Gene", "MANE HGVS");
            case 5 -> List.of("Sample ID", "2022 ELN genetic-risk group", "Number of CNAs");
            default -> List.of("Sample ID", "NGS CNA", "CNA number by NGS");
        };
        boolean cna = table == 5 || table == 6;
        String note = table == 5 ? "Abbreviation: CNA, copy number abnormality."
                : "Abbreviations: chr, chromosome; CNA, copy number abnormality, CN-LOH, copy neutral loss of heterozygosity; NGS, next-generation sequencing.";
        var samples = new HashSet<String>();
        var result = new ArrayList<List<String>>();
        var rows = children(data, "row");
        int number = 0;
        for (var row : rows) {
            number++;
            if (!row.getAttribute("r").equals(Integer.toString(number)))
                throw new IOException("Missing, duplicate or out-of-order row in R006 table " + table);
            var fields = new ArrayList<String>(header.size());
            for (var cell : children(row, "c")) {
                if (fields.size() == header.size()) throw new IOException("Extra cell in R006 table " + table + " row " + number);
                String address = String.valueOf("ABCD".charAt(fields.size())) + number;
                if (!address.equals(cell.getAttribute("r")))
                    throw new IOException("Missing or duplicate cell in R006 table " + table + " row " + number);
                fields.add(value(cell, strings));
            }
            if (number == 1) {
                if (fields.size() != 1 || !fields.get(0).startsWith("Supplementary Table " + table + "."))
                    throw new IOException("Unexpected title in R006 table " + table);
            } else if (number == 2) {
                if (!fields.equals(header)) throw new IOException("Unexpected headers in R006 table " + table);
            } else if (table == 1 && number == rows.size() && fields.size() == 1
                    && fields.get(0).startsWith("a Variant allele fraction cut-off")) {
                break;
            } else if (cna && number == rows.size() && fields.equals(List.of(note))) {
                // The original workbook ends each CNA table with a single abbreviation cell.
                break;
            } else {
                if (fields.size() != header.size() || fields.stream().anyMatch(s -> s.isBlank() || !s.equals(s.strip())
                        || s.chars().anyMatch(Character::isISOControl)) || (cna && !fields.get(2).matches("[0-9]+")))
                    throw new IOException("Invalid or incomplete fields in R006 table " + table + " row " + number);
                if (table != 7 && !samples.add(fields.get(0))) throw new IOException("Duplicate identifier in R006 table " + table);
                result.add(List.copyOf(fields));
            }
        }
        if (result.isEmpty()) throw new IOException("No data rows in R006 table " + table);
        return List.copyOf(result);
    }
}

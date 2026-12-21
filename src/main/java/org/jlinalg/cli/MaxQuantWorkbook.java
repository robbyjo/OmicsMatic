/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.regex.Pattern;
import java.util.zip.ZipFile;
import javax.xml.XMLConstants;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import javax.xml.parsers.ParserConfigurationException;
import org.w3c.dom.Element;
import org.xml.sax.SAXException;
import org.xml.sax.helpers.DefaultHandler;

/** Values in columns A through C of the P144 Figure 3r worksheet, with original Excel row numbers. */
final class MaxQuantWorkbook {
    private MaxQuantWorkbook() {}
    record Row(int row, String name, String logp, String logfc) {}

    private static final String SHEET = "Figure 3r proteomics volc";
    private static final String MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main";
    private static final String REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships";
    private static final String PACKAGE = "http://schemas.openxmlformats.org/package/2006/relationships";
    private static final int LIMIT = 4 * 1024 * 1024;
    private static final Pattern ADDRESS = Pattern.compile("([A-Z]{1,3})([1-9][0-9]{0,6})");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");

    static List<Row> read(Path file) throws IOException {
        if (Files.size(file) > 4L * LIMIT) throw new IOException("Oversized P144 workbook");
        try (var zip = new ZipFile(file.toFile())) {
            if (zip.size() > 512 || zip.stream().map(e -> e.getName()).distinct().count() != zip.size())
                throw new IOException("Too many or duplicate workbook parts");
            var factory = DocumentBuilderFactory.newDefaultNSInstance();
            factory.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING, true);
            factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD, "");
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA, "");
            factory.setAttribute("jdk.xml.maxElementDepth", "64");
            var parser = factory.newDocumentBuilder();
            parser.setErrorHandler(new DefaultHandler());

            Element book = part(zip, parser, "xl/workbook.xml", MAIN, "workbook");
            String id = null;
            var sheetIds = new HashSet<String>();
            for (var sheet : children(one(book, "sheets"), "sheet")) {
                String ref = sheet.getAttributeNS(REL, "id");
                if (ref.isBlank() || !sheetIds.add(ref)) throw new IOException("Invalid or duplicate sheet ID");
                if (!SHEET.equals(sheet.getAttribute("name"))) continue;
                if (id != null) throw new IOException("Duplicate worksheet " + SHEET);
                id = ref;
            }
            if (id == null) throw new IOException("Missing worksheet " + SHEET);

            String target = null, shared = null;
            var keys = new HashSet<String>();
            var links = part(zip, parser, "xl/_rels/workbook.xml.rels", PACKAGE, "Relationships");
            for (var link : children(links, "Relationship")) {
                String key = link.getAttribute("Id"), type = link.getAttribute("Type");
                if (key.isBlank() || !keys.add(key)) throw new IOException("Invalid or duplicate relationship ID");
                if (key.equals(id)) {
                    if (!type.equals(REL + "/worksheet")) throw new IOException("Invalid worksheet type for " + SHEET);
                    target = internal(link);
                } else if (type.equals(REL + "/sharedStrings")) {
                    if (shared != null) throw new IOException("Duplicate shared string table");
                    shared = internal(link);
                }
            }
            if (target == null) throw new IOException("Missing worksheet relationship for " + SHEET);
            var strings = new ArrayList<String>();
            if (shared != null) {
                for (var si : children(part(zip, parser, shared, MAIN, "sst"), "si")) strings.add(text(si));
            }
            return rows(one(part(zip, parser, target, MAIN, "worksheet"), "sheetData"), strings);
        } catch (ParserConfigurationException | SAXException | IllegalArgumentException e) {
            throw new IOException("Invalid P144 workbook XML or cell encoding");
        }
    }

    private static String internal(Element link) throws IOException {
        String mode = link.getAttribute("TargetMode"), path = link.getAttribute("Target");
        if (!mode.isEmpty() && !mode.equals("Internal") || !path.matches("(?:/xl/)?(?:[A-Za-z0-9_-]+/)*[A-Za-z0-9_-]+\\.xml"))
            throw new IOException("Expected an internal workbook XML part");
        return path.startsWith("/") ? path.substring(1) : "xl/" + path;
    }

    private static Element part(ZipFile zip, DocumentBuilder parser, String path, String ns, String tag)
            throws IOException, SAXException {
        var entry = zip.getEntry(path);
        if (entry == null || entry.getSize() < 1 || entry.getSize() > LIMIT)
            throw new IOException("Missing or oversized " + tag + " part");
        try (var in = zip.getInputStream(entry)) {
            byte[] data = in.readNBytes(LIMIT + 1);
            if (data.length != entry.getSize()) throw new IOException("Inconsistent workbook part size");
            var root = parser.parse(new ByteArrayInputStream(data)).getDocumentElement();
            if (!ns.equals(root.getNamespaceURI()) || !tag.equals(root.getLocalName()))
                throw new IOException("Expected workbook element " + tag);
            return root;
        }
    }

    private static List<Element> children(Element parent, String tag) {
        var result = new ArrayList<Element>();
        for (var node = parent.getFirstChild(); node != null; node = node.getNextSibling())
            if (node instanceof Element e && tag.equals(e.getLocalName())
                    && parent.getNamespaceURI().equals(e.getNamespaceURI())) result.add(e);
        return result;
    }

    private static Element one(Element parent, String tag) throws IOException {
        var items = children(parent, tag);
        if (items.size() != 1) throw new IOException("Expected exactly one " + tag + " element in workbook");
        return items.get(0);
    }

    private static String text(Element item) throws IOException {
        var runs = children(item, "r");
        if (runs.isEmpty()) return one(item, "t").getTextContent();
        if (!children(item, "t").isEmpty()) throw new IOException("Ambiguous workbook string");
        var text = new StringBuilder();
        for (var run : runs) text.append(one(run, "t").getTextContent());
        return text.toString();
    }

    private static String value(Element cell, List<String> strings) throws IOException {
        String address = cell.getAttribute("r"), type = cell.getAttribute("t");
        if (cell.getElementsByTagNameNS("*", "f").getLength() > 0 || type.equals("e"))
            throw new IOException("Formula or error at " + SHEET + "!" + address);
        if (type.equals("inlineStr")) {
            if (!children(cell, "v").isEmpty()) throw new IOException("Ambiguous inline string at " + address);
            return text(one(cell, "is"));
        }
        if (!children(cell, "is").isEmpty()) throw new IOException("Unexpected inline string at " + address);
        var values = children(cell, "v");
        if (values.isEmpty() && (type.isEmpty() || type.equals("n"))) return ""; // Styled blank.
        if (values.size() != 1) throw new IOException("Missing or duplicate cell value at " + address);
        String raw = values.get(0).getTextContent();
        return switch (type) {
            case "", "n", "str" -> raw;
            case "s" -> {
                if (!raw.matches("[0-9]{1,7}") || Integer.parseInt(raw) >= strings.size())
                    throw new IOException("Invalid shared string reference at " + address);
                yield strings.get(Integer.parseInt(raw));
            }
            default -> throw new IOException("Unexpected workbook cell type at " + address);
        };
    }

    private static double numeric(String raw, String address) throws IOException {
        // Two published fold changes are stored as text in scientific notation.
        double value = raw.length() <= 64 && NUMBER.matcher(raw).matches() ? Double.parseDouble(raw) : Double.NaN;
        if (!Double.isFinite(value))
            throw new IOException("Missing or invalid number at " + SHEET + "!" + address);
        return value;
    }

    private static List<Row> rows(Element data, List<String> strings) throws IOException {
        var result = new ArrayList<Row>();
        int previous = 0;
        for (var row : children(data, "row")) {
            String index = row.getAttribute("r");
            if (!index.matches("[1-9][0-9]{0,6}")) throw new IOException("Invalid row number in " + SHEET);
            int number = Integer.parseInt(index);
            if (number <= previous || number > 1_048_576 || previous == 0 && number != 1)
                throw new IOException("Missing header, duplicate or out-of-order row in " + SHEET);
            previous = number;
            String[] fields = {"", "", ""};
            int last = 0;
            for (var cell : children(row, "c")) {
                var address = ADDRESS.matcher(cell.getAttribute("r"));
                if (!address.matches() || !address.group(2).equals(index))
                    throw new IOException("Inconsistent cell address in row " + number);
                int column = 0;
                for (char c : address.group(1).toCharArray()) column = 26 * column + (c - 'A' + 1);
                if (column <= last || column > 16_384)
                    throw new IOException("Duplicate or invalid column in row " + number);
                last = column;
                if (column <= 3) fields[column-1] = value(cell, strings);
            }
            if (number == 1) {
                if (!fields[0].equals("Name") || !fields[1].equals("logp1") || !fields[2].equals("logFC1"))
                    throw new IOException("Expected Name, logp1 and logFC1 in A1 through C1 of " + SHEET);
                continue;
            }
            if (fields[0].isEmpty() && fields[1].isEmpty() && fields[2].isEmpty()) continue;
            if (!fields[0].equals(fields[0].strip()) || fields[0].chars().anyMatch(Character::isISOControl))
                throw new IOException("Invalid name at A" + number);
            if (numeric(fields[1], "B" + number) < 0) throw new IOException("Negative logp1 at B" + number);
            numeric(fields[2], "C" + number);
            result.add(new Row(number, fields[0], fields[1], fields[2]));
        }
        if (result.isEmpty()) throw new IOException("No data rows in " + SHEET);
        return List.copyOf(result);
    }
}

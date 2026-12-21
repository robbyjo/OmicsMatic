/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.regex.Pattern;
import javax.xml.XMLConstants;
import javax.xml.parsers.DocumentBuilderFactory;
import javax.xml.parsers.ParserConfigurationException;
import org.w3c.dom.Element;
import org.w3c.dom.Node;
import org.xml.sax.SAXException;
import org.xml.sax.helpers.DefaultHandler;

/** ChemStation FID1 A integration exports. Times in minutes, height in pA and area in pA*s. */
record ChemReport(String format, double areaSum, List<Peak> peaks, double start, double end) {
    record Peak(double rt, double area, double percent, double height, double width,
                double start, double end, double baseStart, double baseEnd) {}

    private static final Pattern FID = Pattern.compile("FID1\\s*A(?:\\s*,.*)?", Pattern.CASE_INSENSITIVE);
    private static final Pattern SIGNAL = Pattern.compile("Signal\\s+\\d+\\s*:\\s*(.+)");
    private static final Pattern NUMERIC = Pattern.compile("[+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[Ee][+-]?\\d+)?");

    ChemReport {
        peaks = List.copyOf(peaks);
    }

    static ChemReport read(Path path) throws IOException {
        String name = path.getFileName().toString().toLowerCase(Locale.ROOT);
        if (name.endsWith(".xml")) return xml(path);
        if (name.endsWith(".txt")) return text(path);
        throw new IOException("Use a ChemStation Result.xml or Area Percent Report.TXT file");
    }

    private static double number(String text, String field) throws IOException {
        if (NUMERIC.matcher(text).matches()) {
            double x = Double.parseDouble(text);
            if (Double.isFinite(x)) return x;
        }
        throw new IOException("Expected a finite decimal for FID1 A " + field);
    }

    private static ChemReport checked(String format, double sum, List<Peak> peaks,
                                      double start, double end) throws IOException {
        if (peaks.isEmpty() || !(sum > 0)) throw new IOException("Expected FID1 A peaks and a positive area total");
        for (Peak p : peaks) {
            if (p.area < 0 || p.percent < 0 || p.width <= 0)
                throw new IOException("Invalid FID1 A area, percentage or width");
        }
        // Some vendor totals exclude peaks still present in the report. Keep that denominator.
        return new ChemReport(format, sum, peaks, start, end);
    }

    private static Element parse(Path path) throws IOException {
        var factory = DocumentBuilderFactory.newDefaultInstance();
        try (var stream = Files.newInputStream(path)) {
            factory.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING, true);
            factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
            factory.setFeature("http://xml.org/sax/features/external-general-entities", false);
            factory.setFeature("http://xml.org/sax/features/external-parameter-entities", false);
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD, "");
            factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA, "");
            factory.setXIncludeAware(false);
            factory.setExpandEntityReferences(false);
            var builder = factory.newDocumentBuilder();
            builder.setErrorHandler(new DefaultHandler());
            return builder.parse(stream).getDocumentElement();
        } catch (SAXException | ParserConfigurationException | IllegalArgumentException ex) {
            throw new IOException("Use a complete ChemStation XML export without a DOCTYPE or external entities");
        }
    }

    // Restrict selection to direct children. Other parts of the export have their own peak metadata.
    private static List<Element> children(Element parent, String name) {
        var result = new ArrayList<Element>();
        for (Node n = parent.getFirstChild(); n != null; n = n.getNextSibling()) {
            if (n instanceof Element e && e.getTagName().equals(name)) result.add(e);
        }
        return result;
    }

    private static Element one(Element parent, String field) throws IOException {
        var list = children(parent, field);
        if (list.size() != 1) throw new IOException("Expected exactly one ChemStation " + field);
        return list.get(0);
    }

    private static String value(Element parent, String field) throws IOException {
        Element e = one(parent, field);
        if (e.getElementsByTagName("*").getLength() != 0)
            throw new IOException("Unexpected nested value in ChemStation " + field);
        return e.getTextContent().strip();
    }

    private static double number(Element row, String field) throws IOException {
        return number(value(row, field), field);
    }

    private static ChemReport xml(Path path) throws IOException {
        var doc = parse(path);
        if (!doc.getTagName().equals("ChemStationResult")) throw new IOException("Expected ChemStationResult XML");
        Element fid = null;
        for (Element signal : children(one(doc, "Chromatograms"), "Signal")) {
            boolean label = FID.matcher(value(signal, "Description")).matches();
            boolean id = value(signal, "Detector").equalsIgnoreCase("FID1")
                    && value(signal, "SignalId").equalsIgnoreCase("A");
            if (label != id) throw new IOException("Conflicting FID1 A detector and description");
            if (!id) continue;
            if (fid != null) throw new IOException("Ambiguous FID1 A signal in XML");
            fid = signal;
        }
        if (fid == null) throw new IOException("Missing FID1 A signal in XML");
        if (!value(fid, "XUnits").equals("min") || !value(fid, "YUnits").equals("pA"))
            throw new IOException("Expected FID1 A in min and pA");
        double start = number(fid, "Start"), end = number(fid, "End");
        if (start >= end) throw new IOException("Expected an increasing FID1 A acquisition interval");
        var peaks = new ArrayList<Peak>();
        double sum = Double.NaN;
        for (Element row : children(fid, "IntegrationResults")) {
            double total = number(row, "AreaSum");
            if (!peaks.isEmpty() && total != sum) throw new IOException("Inconsistent FID1 A AreaSum");
            sum = total;
            Peak p = new Peak(number(row, "RetTime"), number(row, "Area"), number(row, "AreaPercent"),
                    number(row, "Height"), number(row, "Width"), number(row, "TimeStart"), number(row, "TimeEnd"),
                    number(row, "BaselineStart"), number(row, "BaselineEnd"));
            if (p.start < start || p.end > end || p.start >= p.end || p.rt < p.start || p.rt > p.end)
                throw new IOException("Check FID1 A peak boundaries and retention time");
            peaks.add(p);
        }
        return checked("XML", sum, peaks, start, end);
    }

    private static ChemReport text(Path path) throws IOException {
        int bom;
        try (var in = Files.newInputStream(path)) {
            bom = (in.read() << 8) | in.read();
        }
        var encoding = bom == 0xfffe || bom == 0xfeff ? StandardCharsets.UTF_16 : StandardCharsets.UTF_8;
        var lines = Files.readAllLines(path, encoding);
        boolean areaReport = false;
        ChemReport fid = null;
        for (int i = 0; i < lines.size(); i++) {
            String line = lines.get(i).replace("\uFEFF", "").strip();
            if (line.equals("Area Percent Report")) areaReport = true;
            // Summed Peaks sections repeat detector names with no integration table.
            if (line.equals("Summed Peaks Report") || line.equals("Final Summed Peaks Report")) areaReport = false;
            if (!areaReport) continue;
            var match = SIGNAL.matcher(line);
            if (!match.matches() || !FID.matcher(match.group(1)).matches()) continue;
            if (fid != null) throw new IOException("Ambiguous FID1 A table in area percent report");
            int first = i + 1;
            while (first < lines.size() && lines.get(first).isBlank()) first++;
            fid = areaTable(lines, first);
        }
        if (fid == null) throw new IOException("Expected FID1 A in a ChemStation Area Percent Report");
        return fid;
    }

    private static ChemReport areaTable(List<String> lines, int first) throws IOException {
        if (first + 3 >= lines.size()
                || !lines.get(first).strip().replaceAll("\\s+", " ").equals("Peak RetTime Type Width Area Height Area")
                || !lines.get(first+1).strip().replaceAll("\\s+", " ").equals("# [min] [min] [pA*s] [pA] %")
                || !lines.get(first+2).strip().matches("(?:-+\\|){7}"))
            throw new IOException("Expected FID1 A peak table in min, pA*s, pA and percent");
        var peaks = new ArrayList<Peak>();
        for (int i = first + 3; i < lines.size(); i++) {
            String line = lines.get(i).strip();
            if (line.startsWith("Totals")) {
                String[] totals = line.split("\\s*:\\s*", -1);
                if (totals.length != 2 || !totals[0].equals("Totals")) break;
                String[] fields = totals[1].split("\\s+");
                if (fields.length != 2) break;
                number(fields[1], "total height");
                return checked("TXT", number(fields[0], "total area"), peaks, Double.NaN, Double.NaN);
            }
            // Type may include one separate modifier (e.g. BB S).
            String[] f = line.split("\\s+");
            int n = f.length;
            if ((n != 7 && n != 8) || !f[0].equals(Integer.toString(peaks.size() + 1))
                    || !f[2].matches("[A-Za-z]+") || (n == 8 && !f[3].matches("[A-Za-z]")))
                throw new IOException("Malformed FID1 A peak row at line " + (i + 1));
            peaks.add(new Peak(number(f[1], "RetTime"), number(f[n-3], "Area"), number(f[n-1], "Area %"),
                    number(f[n-2], "Height"), number(f[n-4], "Width"),
                    Double.NaN, Double.NaN, Double.NaN, Double.NaN));
        }
        throw new IOException("Incomplete FID1 A totals in area percent report");
    }
}

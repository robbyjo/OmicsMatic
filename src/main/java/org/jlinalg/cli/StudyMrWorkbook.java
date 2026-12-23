/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.ZipFile;
import javax.xml.stream.*;

import static org.jlinalg.cli.StudyMrReplication.*;

/** Reads only the pinned R053 release, whose tab numbers and column positions are fixed. */
final class StudyMrWorkbook {
    private StudyMrWorkbook() {}
    static final String SHA = "0660d0d26ff2803b9795c9956c006da81c99f506b3d1adc429d4a9349d83beb7";
    private static final String[] OUTCOMES = {"CAD", "LAS", "PAD"};
    private static final int[] ROWS = {0,19308,18479,18588,11671,11400,11276,45,41,38};

    static void read(Path file, StudyMrReplication study) throws IOException {
        String[][] families = {{"B","B","BM","Plasma"}, {"CD4","CD4ET","CD4NC","CD4S"},
                {"CD8","CD8ET","CD8NC","CD8S"}, {"Mono","MonoC","MonoNC"}, {"DC","DC"}, {"NK","NK","NKR"}};
        for (String[] f : families) for (int i=1; i<f.length; i++) study.mapping.put(f[i], f[0]);
        var factory = XMLInputFactory.newDefaultFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD, false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES, false);
        try (var z = new ZipFile(file.toFile())) {
            List<String> labels = strings(factory, z);
            for (int n = 1; n <= 9; n++) {
                try (var in = part(z, "xl/worksheets/sheet" + n + ".xml")) {
                    XMLStreamReader parser = factory.createXMLStreamReader(in);
                    try {
                        sheet(n, parser, labels, study);
                    } finally { parser.close(); }
                }
            }
        } catch (XMLStreamException | IndexOutOfBoundsException | NumberFormatException e) {
            throw new IOException("Check the R053 supplemental workbook and worksheet encoding");
        }
    }

    private static InputStream part(ZipFile z, String name) throws IOException {
        var entry = z.getEntry(name);
        if (entry == null || entry.getSize() < 1 || entry.getSize() > 20_000_000)
            throw new IOException("Missing or oversized R053 worksheet part");
        return z.getInputStream(entry);
    }

    private static List<String> strings(XMLInputFactory factory, ZipFile z) throws IOException, XMLStreamException {
        var labels = new ArrayList<String>();
        try (var in = part(z, "xl/sharedStrings.xml")) {
            XMLStreamReader parser = factory.createXMLStreamReader(in);
            var text = new StringBuilder();
            try {
                while (parser.hasNext()) {
                    int event = parser.next();
                    if (event == XMLStreamConstants.START_ELEMENT && parser.getLocalName().equals("t"))
                        text.append(parser.getElementText());
                    if (event == XMLStreamConstants.END_ELEMENT && parser.getLocalName().equals("si")) {
                        labels.add(text.toString());
                        text.setLength(0);
                    }
                }
            } finally { parser.close(); }
        }
        return labels;
    }

    private static void sheet(int n, XMLStreamReader parser, List<String> labels, StudyMrReplication study)
            throws IOException, XMLStreamException {
        int row = 0, col = -1;
        boolean string = false;
        String[] fields = new String[18];
        while (parser.hasNext()) {
            int event = parser.next();
            if (event == XMLStreamConstants.START_ELEMENT) {
                switch (parser.getLocalName()) {
                    case "row" -> {
                        row++;
                        Arrays.fill(fields, "");
                    }
                    case "c" -> {
                        col = parser.getAttributeValue(null, "r").charAt(0) - 'A';
                        string = "s".equals(parser.getAttributeValue(null, "t"));
                    }
                    case "v" -> {
                        String v = parser.getElementText();
                        if (col >= 0 && col < fields.length)
                            fields[col] = string ? labels.get(Integer.parseInt(v)) : v;
                    }
                }
            } else if (event == XMLStreamConstants.END_ELEMENT && parser.getLocalName().equals("row") && row > 2) {
                accept(n, fields, study);
            }
        }
        if (row != ROWS[n]+2) throw new IOException("Unexpected number of rows in R053 Table S" + n);
    }

    private static void accept(int n, String[] v, StudyMrReplication study) throws IOException {
        if (n <= 3 || n == 7) {
            boolean rep = n == 7;
            Key key = rep ? new Key(v[0],v[1],v[2]) : new Key(OUTCOMES[n-1],v[0],v[1]);
            int j = rep ? 3 : 2;
            // LAS omits sample size. PAD includes position. Replication has its own schema.
            int sx = n == 2 ? 14 : rep ? 16 : 15;
            int sy = n == 3 || rep ? 12 : 11;
            int px = rep ? 14 : sx+1;
            study.add(rep, key, v[j], v[j+1], v[j+2], v[j+3], v[j+4], v[j+5],
                    v[sx].isEmpty() ? "-" : v[sx], v[j+6], v[sy], v[px], rep ? "aligned" : "effect_only");
        } else if (n <= 6 || n == 8) {
            boolean rep = n == 8;
            Key key = rep ? new Key(v[0],v[1],v[2]) : new Key(OUTCOMES[n-4],v[0],v[1]);
            int j = rep ? 3 : 2;
            var expected = new Report(v[j], Integer.parseInt(v[j+1]), Double.parseDouble(v[j+2]),
                    Double.parseDouble(v[j+3]), Double.parseDouble(v[j+4]), Double.parseDouble(v[j+5]));
            if (study.reports.put(new Test(rep,key), expected) != null)
                throw new IOException("Duplicate reported MR result in Table S" + n);
        } else {
            // LAS/LIPA is the sole S9 parent label. S4-S6 have exactly one replicated child for it.
            boolean parent = v[0].equals("LAS") && v[1].equals("Mono") && v[2].equals("LIPA");
            Key key = new Key(v[0],parent ? "MonoC" : v[1],v[2]);
            study.signal(key, v[1], "S9", v[3]);
        }
    }
}

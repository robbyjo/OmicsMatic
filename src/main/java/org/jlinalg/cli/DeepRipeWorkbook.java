/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamConstants;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.XMLStreamReader;

/** Read worksheet cells in source order, including shared strings, inline strings and sparse columns. */
final class DeepRipeWorkbook implements AutoCloseable {
    @FunctionalInterface
    interface Rows { void accept(int number, List<String> values) throws IOException; }
    @FunctionalInterface
    private interface Elements { void accept(XMLStreamReader xml) throws XMLStreamException, IOException; }

    private final ZipFile archive;
    private final Map<String,String> sheets = new HashMap<>();
    private final List<String> strings = new ArrayList<>();

    DeepRipeWorkbook(Path path) throws IOException {
        archive = new ZipFile(path.toFile());
        try {
            var targets = new HashMap<String,String>();
            var types = new HashMap<String,String>();
            elements("xl/_rels/workbook.xml.rels", xml -> {
                if (xml.getLocalName().equals("Relationship") && !"External".equals(attr(xml,"TargetMode"))) {
                    String id = attr(xml,"Id");
                    String target = attr(xml,"Target");
                    String member = target.startsWith("/") ? target.substring(1) : "xl/" + target;
                    targets.put(id,member);
                    types.put(id,attr(xml,"Type"));
                }
            });
            for (var entry : types.entrySet()) {
                if (entry.getValue().endsWith("/sharedStrings"))
                    elements(targets.get(entry.getKey()), xml -> {
                        if (xml.getLocalName().equals("si")) strings.add(richString(xml,"si"));
                    });
            }
            elements("xl/workbook.xml", xml -> {
                if (!xml.getLocalName().equals("sheet")) return;
                String id = attr(xml,"id");
                if (types.getOrDefault(id,"").endsWith("/worksheet"))
                    sheets.put(attr(xml,"name"),targets.get(id));
            });
        } catch (IOException | RuntimeException error) {
            archive.close();
            throw error;
        }
    }

    void rows(String sheet, Rows consumer) throws IOException {
        if (!sheets.containsKey(sheet)) throw new IOException("Missing worksheet " + sheet);
        elements(sheets.get(sheet), xml -> {
            if (!xml.getLocalName().equals("row")) return;
            int row = Integer.parseInt(attr(xml,"r"));
            var values = new ArrayList<String>();
            while (xml.hasNext()) {
                int event = xml.next();
                if (event == XMLStreamConstants.END_ELEMENT && xml.getLocalName().equals("row")) break;
                if (event != XMLStreamConstants.START_ELEMENT || !xml.getLocalName().equals("c")) continue;
                String address = attr(xml,"r");
                int column = 0;
                for (int i=0; i<address.length() && address.charAt(i)>='A' && address.charAt(i)<='Z'; i++)
                    column = Math.addExact(Math.multiplyExact(column,26),address.charAt(i)-'A'+1);
                if (column <= values.size() || column>16_384)
                    throw new IOException("Invalid worksheet cell "+sheet+"!"+address);
                while (values.size()<column-1) values.add("");
                String type = attr(xml,"t");
                String value = "";
                while (xml.hasNext()) {
                    event=xml.next();
                    if (event==XMLStreamConstants.END_ELEMENT && xml.getLocalName().equals("c")) break;
                    if (event!=XMLStreamConstants.START_ELEMENT) continue;
                    if (xml.getLocalName().equals("v")) value=xml.getElementText();
                    else if (xml.getLocalName().equals("is")) value=richString(xml,"is");
                }
                if (type.equals("e")) throw new IOException("Excel error at "+sheet+"!"+address+": "+value);
                if (type.equals("s") && !value.isEmpty()) value=strings.get(Integer.parseInt(value));
                values.add(value);
            }
            consumer.accept(row,values);
        });
    }

    private static String attr(XMLStreamReader xml,String name) {
        for (int i=0; i<xml.getAttributeCount(); i++)
            if (xml.getAttributeLocalName(i).equals(name)) return xml.getAttributeValue(i);
        return "";
    }

    private static String richString(XMLStreamReader xml,String end) throws XMLStreamException {
        var value = new StringBuilder();
        while (xml.hasNext()) {
            int event=xml.next();
            if (event==XMLStreamConstants.END_ELEMENT && xml.getLocalName().equals(end)) break;
            if (event==XMLStreamConstants.START_ELEMENT && xml.getLocalName().equals("t")) value.append(xml.getElementText());
        }
        return value.toString();
    }

    private void elements(String name,Elements visitor) throws IOException {
        ZipEntry member=archive.getEntry(name);
        if (member==null) throw new IOException("Missing workbook part "+name);
        var factory=XMLInputFactory.newDefaultFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD,false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES,false);
        try (InputStream stream=archive.getInputStream(member)) {
            XMLStreamReader xml=factory.createXMLStreamReader(stream);
            try {
                while (xml.hasNext()) if (xml.next()==XMLStreamConstants.START_ELEMENT) visitor.accept(xml);
            } finally { xml.close(); }
        } catch (XMLStreamException | IndexOutOfBoundsException | NumberFormatException invalid) {
            throw new IOException("Invalid worksheet XML in "+name+": "+invalid.getMessage(),invalid);
        }
    }

    @Override public void close() throws IOException { archive.close(); }
}

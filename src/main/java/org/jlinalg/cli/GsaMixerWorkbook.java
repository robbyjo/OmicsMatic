/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import javax.xml.stream.*;

/** Three worksheet result export, preserving the upstream string precision and numeric ranks. */
final class GsaMixerWorkbook {
    private static final String MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main";
    private static final String REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships";
    private static final String PKG = "http://schemas.openxmlformats.org/package/2006/relationships";
    private static final List<String> SHEETS = List.of("ST5","ST7","ST9");
    private static final Set<String> NUMERIC = Set.of("NGENES","MAGMA_RANK","loglike_df");

    private GsaMixerWorkbook() { }

    static void write(Path dir) throws IOException {
        try (var zip = new ZipOutputStream(Files.newOutputStream(dir.resolve("SupplementaryTables.xlsx")))) {
            StringBuilder types = new StringBuilder("<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\"><Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/><Default Extension=\"xml\" ContentType=\"application/xml\"/><Override PartName=\"/xl/workbook.xml\" ContentType=\"application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml\"/>");
            StringBuilder book = new StringBuilder("<workbook xmlns=\"" + MAIN + "\" xmlns:r=\"" + REL + "\"><sheets>");
            StringBuilder relations = new StringBuilder("<Relationships xmlns=\"" + PKG + "\">");
            for (int i = 1; i <= SHEETS.size(); i++) {
                String part = "worksheets/sheet" + i + ".xml";
                types.append("<Override PartName=\"/xl/").append(part).append("\" ContentType=\"application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml\"/>");
                book.append("<sheet name=\"").append(SHEETS.get(i-1)).append("\" sheetId=\"").append(i).append("\" r:id=\"rId").append(i).append("\"/>");
                relations.append("<Relationship Id=\"rId").append(i).append("\" Type=\"").append(REL).append("/worksheet\" Target=\"").append(part).append("\"/>");
                sheet(zip,"xl/" + part,dir.resolve(SHEETS.get(i-1) + ".tsv"));
            }
            part(zip,"[Content_Types].xml",types + "</Types>");
            part(zip,"xl/workbook.xml",book + "</sheets></workbook>");
            part(zip,"xl/_rels/workbook.xml.rels",relations + "</Relationships>");
            part(zip,"_rels/.rels","<Relationships xmlns=\"" + PKG + "\"><Relationship Id=\"rId1\" Type=\"" + REL + "/officeDocument\" Target=\"xl/workbook.xml\"/></Relationships>");
        } catch (XMLStreamException error) { throw new IOException("Failed to write result workbook",error); }
    }

    private static void part(ZipOutputStream zip, String name, String xml) throws IOException {
        zip.putNextEntry(new ZipEntry(name));
        zip.write(xml.getBytes(StandardCharsets.UTF_8)); zip.closeEntry();
    }

    private static void sheet(ZipOutputStream zip, String name, Path path) throws IOException, XMLStreamException {
        zip.putNextEntry(new ZipEntry(name));
        var xml = XMLOutputFactory.newFactory().createXMLStreamWriter(zip,"UTF-8");
        xml.writeStartElement("worksheet"); xml.writeDefaultNamespace(MAIN); xml.writeStartElement("sheetData");
        try (var reader = Files.newBufferedReader(path)) {
            int row = 0;
            List<String> header = List.of();
            for (String line; (line = reader.readLine()) != null;) {
                row++;
                var fields = DelimitedData.parse(line,'\t',row,path);
                if (row == 1) header = fields;
                xml.writeStartElement("row"); xml.writeAttribute("r",Integer.toString(row));
                for (int i = 0; i < fields.size(); i++) {
                    String text = fields.get(i);
                    if (text.isEmpty()) continue;
                    xml.writeStartElement("c"); xml.writeAttribute("r",column(i) + row);
                    if (row > 1 && NUMERIC.contains(header.get(i)) && Double.isFinite(GsaMixerTable.numberValue(text))) {
                        xml.writeStartElement("v"); xml.writeCharacters(text); xml.writeEndElement();
                    } else {
                        xml.writeAttribute("t","inlineStr"); xml.writeStartElement("is"); xml.writeStartElement("t");
                        xml.writeCharacters(text); xml.writeEndElement(); xml.writeEndElement();
                    }
                    xml.writeEndElement();
                }
                xml.writeEndElement();
            }
        }
        xml.writeEndElement(); xml.writeEndElement(); xml.flush(); xml.close(); zip.closeEntry();
    }

    private static String column(int index) {
        StringBuilder name = new StringBuilder();
        for (int n = index+1; n > 0; n = (n-1)/26) name.append((char)('A' + (n-1)%26));
        return name.reverse().toString();
    }
}

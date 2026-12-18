/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import javax.xml.XMLConstants;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamConstants;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.XMLStreamReader;

/** Structural QC of original reports. This does not recompute discovery or significance. */
final class ChipMotifXml {
    private ChipMotifXml() { }

    static long summarize(Path xml, String tool, Path destination) throws IOException {
        if (!"dreme".equals(tool) && !"streme".equals(tool))
            throw new IOException("Expected dreme or streme for motif XML");
        if (!Files.isRegularFile(xml, LinkOption.NOFOLLOW_LINKS) || Files.size(xml) > 64L * 1024 * 1024)
            throw new IOException("Expected a regular motif XML file of at most 64 MiB");
        var factory = XMLInputFactory.newDefaultFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD, false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES, false);
        factory.setProperty(XMLInputFactory.IS_REPLACING_ENTITY_REFERENCES, false);
        factory.setProperty(XMLConstants.ACCESS_EXTERNAL_DTD, "");
        factory.setXMLResolver((publicId, systemId, base, namespace) -> {
            throw new XMLStreamException("External motif XML resource forbidden");
        });
        var report = new Report(tool.equals("streme"));
        try (var input = new BufferedInputStream(Files.newInputStream(xml, LinkOption.NOFOLLOW_LINKS))) {
            var reader = factory.createXMLStreamReader(input, "UTF-8");
            try {
                report.parse(reader);
            } finally {
                reader.close();
            }
        } catch (XMLStreamException failure) {
            throw new IOException("Malformed or incomplete " + tool + " XML", failure);
        }
        Files.writeString(destination, report.tsv, StandardOpenOption.CREATE_NEW);
        return report.ids.size();
    }

    private static final class Report {
        final boolean streme;
        final String root;
        final List<String> sections;
        final StringBuilder tsv = new StringBuilder("motif_id\twidth\tsignificance_source\tpvalue\tevalue\n");
        final Set<String> ids = new HashSet<>();
        int section = -1;
        int depth;
        int width;
        int positions;
        boolean matches;
        boolean dtd;
        Boolean holdout;

        Report(boolean streme) {
            this.streme = streme;
            root = streme ? "STREME" : "dreme";
            sections = streme ? List.of("model", "motifs", "reason_for_stopping", "run_time")
                              : List.of("model", "motifs", "run_time");
        }

        void parse(XMLStreamReader reader) throws XMLStreamException, IOException {
            while (reader.hasNext()) {
                switch (reader.next()) {
                    case XMLStreamConstants.DTD -> {
                        // Like MemeXml, keep DTD processing off. Allow only the producer's
                        // inline declarations, never an external subset or entity definitions.
                        String declaration = reader.getText();
                        require(!dtd && depth == 0 && section == -1 && declaration != null
                                && declaration.matches("(?s)<!DOCTYPE\\s+" + root + "\\s*\\[.*]>")
                                && !declaration.contains("<!ENTITY"), "Forbidden motif XML DTD");
                        dtd = true;
                    }
                    case XMLStreamConstants.ENTITY_REFERENCE, XMLStreamConstants.PROCESSING_INSTRUCTION ->
                        throw new IOException("Forbidden motif XML entity or processing instruction");
                    case XMLStreamConstants.START_ELEMENT -> start(reader);
                    case XMLStreamConstants.END_ELEMENT -> {
                        if (depth == 3 && section == 1)
                            require(positions == width, "Motif position count differs from width");
                        depth--;
                    }
                    case XMLStreamConstants.CHARACTERS, XMLStreamConstants.CDATA -> {
                        if (depth <= 1 || section == 1 || section == sections.size() - 1)
                            require(reader.isWhiteSpace(), "Unexpected text in motif report");
                    }
                    default -> { }
                }
            }
            require(depth == 0 && section == sections.size() - 1, "Incomplete motif XML report");
        }

        void start(XMLStreamReader reader) throws IOException {
            String name = reader.getLocalName();
            require(++depth <= 32 && reader.getAttributeCount() <= 128 && reader.getNamespaceCount() == 0
                    && unqualified(reader.getNamespaceURI()), "Unsupported motif XML depth, attributes or namespace");
            for (int i = 0; i < reader.getAttributeCount(); i++)
                require(unqualified(reader.getAttributeNamespace(i)), "Qualified motif attribute");
            if (depth == 1) {
                require(name.equals(root) && attr(reader, "version").equals(streme ? "5.5.4" : "4.12.0"),
                        "Expected " + root + " " + (streme ? "5.5.4" : "4.12.0") + " XML");
            } else if (depth == 2) {
                require(++section < sections.size() && name.equals(sections.get(section)),
                        "Missing, unexpected or duplicated motif XML section");
                if (name.equals("motifs")) require(!streme || holdout != null, "Missing STREME test population");
                if (name.equals("run_time")) number(reader, "cpu", false);
            } else if (section == 0) {
                require(!name.equals("motif") && !sections.contains(name), "Misplaced motif report element");
                if (streme && name.equals("test_positives")) {
                    String count = attr(reader, "count");
                    require(depth == 3 && holdout == null && count.matches("0|[1-9][0-9]{0,9}"),
                            "Invalid STREME test population");
                    holdout = !count.equals("0");
                }
            } else if (section == 1 && depth == 3 && name.equals("motif")) {
                motif(reader);
            } else if (section == 1 && depth == 4 && name.equals("pos") && !matches) {
                positions++;
            } else if (section == 1 && depth == 4 && !streme && name.equals("match")) {
                matches = true;
            } else {
                throw new IOException("Unexpected element in " + root + " report");
            }
        }

        void motif(XMLStreamReader reader) throws IOException {
            String id = attr(reader, "id");
            require(id.matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,511}") && ids.add(id),
                    "Invalid or duplicate motif identifier");
            String length = attr(reader, streme ? "width" : "length");
            require(length.matches("[1-9][0-9]{0,6}"), "Invalid motif width");
            width = Integer.parseInt(length);
            positions = 0;
            matches = false;
            String p = number(reader, streme ? "test_pvalue" : "pvalue", true);
            String e = number(reader, streme ? "test_evalue" : "evalue", false);
            tsv.append(id).append('\t').append(length).append('\t');
            // Without a holdout, STREME prints sentinel test values. Its training
            // score cannot substitute for held-out significance.
            if (streme && !holdout) tsv.append("streme_no_holdout\tNA\tNA\n");
            else tsv.append(streme ? "streme_holdout" : "dreme").append('\t').append(p).append('\t').append(e).append('\n');
        }
    }

    private static boolean unqualified(String namespace) {
        return namespace == null || namespace.isEmpty();
    }

    private static String attr(XMLStreamReader reader, String key) throws IOException {
        String value = reader.getAttributeValue(null, key);
        require(value != null, "Missing motif XML attribute " + key);
        return value;
    }

    private static String number(XMLStreamReader reader, String key, boolean probability) throws IOException {
        String value = attr(reader, key);
        require(value.length() <= 128 && value.matches("[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]{1,7})?"),
                "Invalid motif XML number " + key);
        require(!probability || new BigDecimal(value).compareTo(BigDecimal.ONE) <= 0, "Motif P-value exceeds one");
        return value;
    }

    private static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }
}

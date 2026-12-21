/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class UkbEfoTest {
    @TempDir Path dir;

    private static final String HEADER="format-version: 1.2\ndata-version: fixture-1\n";
    private static final String TOP="[Term]\nid: EFO:0000001\n";

    private UkbEfo graph(String body) throws IOException {
        return UkbEfo.load(Files.writeString(dir.resolve("test.obo"),HEADER+body));
    }

    @Test void uriFormsPreserveNamespaceAndDigits() throws Exception {
        for (String name : new String[]{"EFO:0004611","EFO_0004611","http://www.ebi.ac.uk/efo/EFO_0004611",
                "https://www.ebi.ac.uk/efo/EFO_0004611","http://purl.obolibrary.org/obo/EFO_0004611"})
            assertEquals("EFO:0004611",UkbEfo.normalize(name));
        assertEquals("MONDO:0005148",UkbEfo.normalize("https://purl.obolibrary.org/obo/MONDO_0005148"));
        assertEquals("BAO:0000875",UkbEfo.normalize("BAO_0000875"));
        assertEquals("PR:O95467-1",UkbEfo.normalize("PR:O95467-1"));
        assertEquals("NCBITaxon:9606",UkbEfo.normalize("NCBITaxon_9606"));
        String resource="http://dbpedia.org/resource/Republic_of_Ireland";
        assertEquals(resource,UkbEfo.normalize(resource));
        for (String bad : new String[]{"", " EFO:0001","EFO:","EFO:0001,EFO:0002","EFO_A",
                "http://example.org/efo/EFO_0004611","https://www.ebi.ac.uk/efo/EFO_0004611?x=2"})
            assertThrows(IOException.class,()->UkbEfo.normalize(bad),bad);
    }

    @Test void breadthFirstDepthAndMultipleParents() throws Exception {
        var efo=graph("""
                [Term]
                id: MONDO:5
                is_a: EFO:3
                is_a: EFO:4 {source="x"} ! another parent
                is_a: EFO:4 ! duplicate assertion

                [Term]
                id: EFO:3
                is_a: EFO:2

                [Term]
                id: EFO:2
                is_a: EFO:1

                [Term]
                id: EFO:4
                is_a: EFO:1

                [Term]
                id: EFO:1
                """);
        assertEquals("fixture-1",efo.version());
        assertEquals(5,efo.liveTerms());
        assertEquals(5,efo.edges());
        assertEquals(Map.of("EFO:1",0,"EFO:2",1,"EFO:3",2,"EFO:4",1,"MONDO:5",2),efo.descendants("EFO_1"));
        assertEquals(Map.of("EFO:2",0,"EFO:3",1,"MONDO:5",2),efo.descendants("EFO:2"));
        assertEquals(Map.of("MONDO:5",0),efo.descendants("MONDO:5"));
    }

    @Test void gzipTypedefsAndObsolescence() throws Exception {
        String body=HEADER+TOP+"""
                [Term]
                id: EFO:10
                relationship: part_of EFO:0000001
                intersection_of: EFO:0000001
                alt_id: EFO:11

                [Term]
                id: EFO:12
                is_obsolete: true
                replaced_by: EFO:10

                [Typedef]
                id: part_of
                is_a: other_relation
                """;
        Path file=dir.resolve("fixture.obo.gz");
        try (var zip=new GZIPOutputStream(Files.newOutputStream(file))) {
            zip.write(body.getBytes(StandardCharsets.UTF_8));
        }
        var efo=UkbEfo.load(file);
        assertEquals(2,efo.liveTerms());
        assertEquals(0,efo.edges());
        assertTrue(efo.live("EFO:10"));
        assertFalse(efo.live("EFO:12"));
        assertFalse(efo.live("EFO:11"));
        assertEquals(Map.of("EFO:0000001",0),efo.descendants("EFO:0000001"));
        assertThrows(IOException.class,()->efo.descendants("EFO:12"));
        assertThrows(IOException.class,()->efo.descendants("MONDO:9999"));
    }

    @Test void invalidGraphAndMissingProvenance() throws Exception {
        for (String malformed : new String[]{"", "[Term]\nid: EFO:1\nis_obsolete: true\n",
                "id: EFO:1\n", TOP+"[Term]\nname: missing\n", TOP+"id: EFO:2\n",
                TOP+"[Term]\nid: EFO_0000001\n", TOP+"is_a: MONDO:1\n",
                TOP+"is_a: EFO:0000001\n", TOP+"is_a: EFO:3\n[Term]\nid: EFO:3\nis_obsolete: true\n",
                TOP+"[Term]\nid: EFO:2\nis_a: EFO:3\n[Term]\nid: EFO:3\nis_a: EFO:2\n",
                TOP+"is_obsolete: yes\n", TOP+"is_a: EFO:1 EFO:2\n", HEADER+TOP})
            assertThrows(IOException.class,()->graph(malformed),malformed);
        assertThrows(IOException.class,()->UkbEfo.load(Files.writeString(dir.resolve("noversion.obo"),TOP)));
    }
}

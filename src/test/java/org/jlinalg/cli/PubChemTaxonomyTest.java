/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class PubChemTaxonomyTest {
    private static final String URL = "https://pubchem.ncbi.nlm.nih.gov/taxonomy/321#section=Natural-Products";
    private static final String REFS = """
            {"ReferenceNumber":8,"SourceName":"Second"},
            {"ReferenceNumber":3,"SourceName":"First","SourceID":"X1","URL":"https://example.org/entry"}
            """;
    private static final String TAX = """
            {"TOCHeading":"Taxonomy","Information":[
              {"ReferenceNumber":3,"Value":{"ExternalTableName":"table"}},
              {"ReferenceNumber":8},{"ReferenceNumber":3}]}
            """;
    private static final String LINK = "{\"URL\":\"" + URL + "\",\"Start\":5,\"Length\":6}";

    private static JsonObject doc(String sections, String refs) {
        return JsonParser.parseString("""
                {"Record":{"RecordType":"CID","RecordNumber":42,"Section":[%s],"Reference":[%s]}}
                """.formatted(sections, refs)).getAsJsonObject();
    }

    private static String description(int reference, String markup) {
        return """
                {"TOCHeading":"Names and Identifiers","Section":[
                  {"TOCHeading":"Record Description","Information":[
                    {"ReferenceNumber":%d,"Value":{"StringWithMarkup":[
                      {"String":"From TaxonX and TaxonY.","Markup":[%s]}]}}]}]}
                """.formatted(reference, markup);
    }

    @Test void absentSectionAndUnlinkedTextGiveNoEvidence() throws IOException {
        var empty = doc("", "");
        empty.getAsJsonObject("Record").remove("Section");
        assertEquals(new PubChemTaxonomy.Review(false, false, List.of(), List.of()),
                PubChemTaxonomy.review("42", empty));
        var other = description(3, LINK.replace("Natural-Products", "Other") + ","
                + LINK.replace("pubchem.ncbi.nlm.nih.gov", "example.org") + ",{\"URL\":\"#section=Taxonomy\"}");
        assertEquals(List.of(), PubChemTaxonomy.review("42", doc(other, REFS)).organisms());
    }

    @Test void citationsAndExternalTableAreSeparateFromOrganisms() throws IOException {
        var citations = PubChemTaxonomy.review("42", doc(
                "{\"TOCHeading\":\"Taxonomy\",\"Information\":[{\"ReferenceNumber\":8}]}", REFS));
        assertTrue(citations.hasSection());
        assertFalse(citations.externalTable());
        assertEquals(List.of(new PubChemTaxonomy.Source(8, "Second", "", "")), citations.sources());
        var review = PubChemTaxonomy.review("42", doc(TAX, REFS));
        assertTrue(review.externalTable());
        assertTrue(review.organisms().isEmpty());
        assertEquals(List.of(new PubChemTaxonomy.Source(3, "First", "X1", "https://example.org/entry"),
                citations.sources().get(0)), review.sources());
    }

    @Test void explicitLinksRetainNamesAndCitationsWithoutDoubleCounting() throws IOException {
        String other = LINK.replace("/321#", "/654#").replace(":5,", ":16,");
        var review = PubChemTaxonomy.review("42", doc(TAX + "," + description(3, LINK + "," + LINK + "," + other)
                + "," + description(8, LINK), REFS));
        assertEquals(List.of(new PubChemTaxonomy.Organism(3, "321", "TaxonX", URL),
                new PubChemTaxonomy.Organism(3, "654", "TaxonY", URL.replace("/321#", "/654#")),
                new PubChemTaxonomy.Organism(8, "321", "TaxonX", URL)), review.organisms());
        assertThrows(UnsupportedOperationException.class, () -> review.organisms().clear());
    }

    @Test void linksNeedTheExactDescriptionPathButNoExternalTable() throws IOException {
        var linked = description(3, LINK);
        var review = PubChemTaxonomy.review("42", doc(linked, REFS));
        assertFalse(review.hasSection());
        assertEquals("TaxonX", review.organisms().get(0).name());
        assertTrue(review.sources().isEmpty());
        for (String unrelated : List.of(linked.replace("Record Description", "Other"),
                linked.replace("Names and Identifiers", "Other")))
            assertTrue(PubChemTaxonomy.review("42", doc(unrelated, REFS)).organisms().isEmpty());
    }

    @Test void rejectsMismatchedRecordOrMalformedReferences() {
        assertThrows(IOException.class, () -> PubChemTaxonomy.review("41", doc(TAX, REFS)));
        var substance = doc(TAX, REFS);
        substance.getAsJsonObject("Record").addProperty("RecordType", "SID");
        assertThrows(IOException.class, () -> PubChemTaxonomy.review("42", substance));
        for (var malformed : List.of(doc(TAX, ""), doc(TAX, REFS + "," + REFS),
                doc(description(19, LINK), REFS), doc(TAX, REFS.replace("SourceName","Other")),
                doc(TAX.replace("ReferenceNumber", "Other"), REFS), doc(TAX.replace(":3,", ":3.7,"), REFS)))
            assertThrows(IOException.class, () -> PubChemTaxonomy.review("42", malformed));
    }

    @Test void rejectsOutOfRangeOrConflictingMarkup() {
        for (String bad : List.of(LINK.replace(":5,", ":-1,"), LINK.replace(":6}", ":0}"),
                LINK.replace(":5,", ":2147483647,"), LINK.replace(":6}", ":2147483648}"),
                LINK.replace(":6}", ":19}"), LINK.replace("Length", "Other"),
                LINK + "," + LINK.replace(":5,", ":16,")))
            assertThrows(IOException.class, () -> PubChemTaxonomy.review("42", doc(description(3, bad), REFS)));
    }
}

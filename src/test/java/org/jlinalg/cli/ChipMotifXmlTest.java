/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ChipMotifXmlTest {
    private static final String HEADER = "motif_id\twidth\tsignificance_source\tpvalue\tevalue\n";
    private static final String MOTIF = """
            <motif id="m01" length="2" pvalue="1.8e-401" evalue="7.6e-397">
              <pos A="1" C="0" G="0" T="0"/><pos A="0" C="1" G="0" T="0"/>
              <match seq="AC" p="2" n="0" pvalue="0.1" evalue="1.0"/>
            </motif>
            """;
    private static final String DREME = """
            <dreme version="4.12.0">
              <model><command_line>dreme &amp; example</command_line><positives count="10"/></model>
              <motifs>%s</motifs>
              <run_time cpu="0.20" real="0.21" stop="evalue"/>
            </dreme>
            """;
    @TempDir Path temporary;

    @Test void dremePreservesTinyNumbersAndAcceptsInlineDeclarations() throws IOException {
        String xml = "<?xml version='1.0' encoding='UTF-8'?>\n"
                + "<!DOCTYPE dreme[\n<!ELEMENT dreme (model,motifs,run_time)>\n]>\n"
                + DREME.formatted(MOTIF);
        Path input = Files.writeString(temporary.resolve("dreme.xml"), xml);
        Path output = temporary.resolve("summary.tsv");
        assertEquals(1, ChipMotifXml.summarize(input, "dreme", output));
        String expected = HEADER + "m01\t2\tdreme\t1.8e-401\t7.6e-397\n";
        assertEquals(expected, Files.readString(output));
        assertThrows(IOException.class, () -> ChipMotifXml.summarize(input, "dreme", output));
        assertEquals(expected, Files.readString(output));
    }

    @Test void realStremeResultsDistinguishTrainingAndHoldout() throws IOException {
        var archive = StremeEnrichmentTest.archive();
        Path input = Files.write(temporary.resolve("streme.xml"), archive.get("5.5.4/streme-supplied.xml"));
        Path output = temporary.resolve("heldout.tsv");
        assertEquals(2, ChipMotifXml.summarize(input, "streme", output));
        assertEquals(HEADER + "1-NKACGTMN\t8\tstreme_holdout\t2.0e-007\t4.1e-007\n"
                + "2-CTCGTCG\t7\tstreme_holdout\t1.0e+000\t2.0e+000\n", Files.readString(output));
        Files.write(input, archive.get("5.5.4/streme-no-holdout.xml"));
        Path training = temporary.resolve("training.tsv");
        assertEquals(2, ChipMotifXml.summarize(input, "streme", training));
        assertEquals(HEADER + "1-VKACGTMB\t8\tstreme_no_holdout\tNA\tNA\n"
                + "2-CAGTCAA\t7\tstreme_no_holdout\tNA\tNA\n", Files.readString(training));
    }

    @Test void completeEmptyReportsProduceHeaderOnly() throws IOException {
        Path dreme = Files.writeString(temporary.resolve("dreme.xml"), DREME.formatted(""));
        Path streme = Files.writeString(temporary.resolve("streme.xml"), """
                <STREME version="5.5.4">
                  <model><test_positives count="20"/></model><motifs/>
                  <reason_for_stopping>Stopped after threshold.</reason_for_stopping>
                  <run_time cpu="0.08"/>
                </STREME>
                """);
        for (String tool : List.of("dreme", "streme")) {
            Path output = temporary.resolve(tool + ".tsv");
            assertEquals(0, ChipMotifXml.summarize(tool.equals("dreme") ? dreme : streme, tool, output));
            assertEquals(HEADER, Files.readString(output));
        }
    }

    @Test void rejectsEntityDefinitionsAndExternalSubsets() throws IOException {
        String xml = DREME.formatted(MOTIF);
        String system = "SYSTEM '" + temporary.resolve("unreadable.dtd").toUri() + "'";
        reject("<!DOCTYPE dreme " + system + ">" + xml, "dreme");
        reject("<!DOCTYPE dreme [<!ENTITY x " + system + ">]>" + xml.replace("example", "&x;"), "dreme");
        reject("<!DOCTYPE dreme [<!ENTITY % x " + system + ">%x;]>" + xml, "dreme");
        reject("<!DOCTYPE dreme [<!ENTITY x 'text'>]>" + xml, "dreme");
        reject("<!DOCTYPE STREME [<!ELEMENT STREME ANY>]>" + xml, "dreme");
    }

    @Test void incompleteOrInconsistentInputsNeverCreateASummary() throws IOException {
        String xml = DREME.formatted(MOTIF);
        reject(xml, "streme");
        reject(xml, "other");
        for (String invalid : List.of(
                xml.replace("4.12.0", "5.5.9"), xml.replace("</dreme>", ""), xml + "<extra/>",
                xml.replace("<run_time", "<motifs/><run_time"), xml.replace("<run_time", "<broken"),
                xml.replace("length=\"2\"", "length=\"1\""), xml.replace("length=\"2\"", "length=\"0\""),
                xml.replace("m01", "m&#9;01"), xml.replace("m01", "=formula"),
                xml.replace("1.8e-401", "NaN"), xml.replace("1.8e-401", "1.01"),
                xml.replace("7.6e-397", "-1"), xml.replace("7.6e-397", "Inf"),
                xml.replace("pvalue=", "missing="), DREME.formatted(MOTIF + MOTIF),
                DREME.formatted("<wrapper>" + MOTIF + "</wrapper>"),
                xml.replace("<model>", "<model><motif/>"))) reject(invalid, "dreme");
    }

    private void reject(String text, String tool) throws IOException {
        Path input = Files.writeString(temporary.resolve("invalid.xml"), text);
        Path output = temporary.resolve("invalid.tsv");
        assertThrows(IOException.class, () -> ChipMotifXml.summarize(input, tool, output));
        assertFalse(Files.exists(output));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AtlasDiagramCliTest {
    @TempDir Path dir;
    static final String DATA = """
            role\tlabel\ttissue\tcondition\tcells\tsamples\tparticipants\tmapped
            reference\tBase & controls\tgut\tcontrol\t50\t10\t9\tNA
            query\tNew <series>\tgut\tmixed\t40\t8\t6\t30
            atlas\tJoint\tgut\tall\t~80\tNA\t14\tNA
            """;

    Path run(String rows, String name, int code, String... extra) throws Exception {
        Path table = dir.resolve(name+".tsv"), out = dir.resolve(name);
        if (rows != null) Files.writeString(table,rows);
        var args = new ArrayList<>(List.of("draw","--input",table.toString(),"--out",out.toString()));
        args.addAll(List.of(extra));
        var capture = new ByteArrayOutputStream();
        try (var stream = new PrintStream(capture)) {
            int actual = AtlasDiagramCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(code,actual,capture::toString);
        }
        if (code > 0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("atlas.svg")));
            assertFalse(Files.exists(out.resolve("studies.svg")));
        }
        return out;
    }

    @Test void escapesLabelsAndPreservesIndependentTotals() throws Exception {
        Path out = run(DATA,"ok",0,"--title","T <script> & λ","--source","Results","--method","Projection");
        var dom = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(out.resolve("atlas.svg").toFile());
        assertEquals(0,dom.getElementsByTagName("script").getLength());
        var text = dom.getDocumentElement().getTextContent();
        assertTrue(text.contains("Base & controls") && text.contains("New <series>"));
        assertTrue(text.contains("≈80 cells") && text.contains("75.0% of query"));
        assertFalse(Files.exists(out.resolve("WARNINGS.md")));
    }

    @Test void estimatesSuppressPercentagesAndMissingSourceWarns() throws Exception {
        Path out = run(DATA.replace("\t30\n","\t~30\n"),"estimated",0);
        assertFalse(Files.readString(out.resolve("atlas.svg")).contains("% of query"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--source"));
    }

    @Test void studySumsAreSeparateAndCanBeChecked() throws Exception {
        Path studies = dir.resolve("studies.tsv");
        Files.writeString(studies,"study\ttissue\tcondition\tcells\tsamples\tparticipants\n"
                + "A\tgut\tmixed\t24\t3\t2\nB\tgut\tother\t60\t4\t3\n");
        Path out = run(DATA,"sum",0,"--studies",studies.toString(),"--study-totals","84,7,5");
        assertTrue(Files.readString(out.resolve("study-sums.tsv")).contains("2\t84\t7\t5"));
        assertTrue(Files.exists(out.resolve("studies.svg")));
        run(DATA,"bad",2,"--studies",studies.toString(),"--study-totals","84,7,4");
    }

    @Test void invalidCountsRolesAndUnavailableInputs() throws Exception {
        run(null,"skip",3);
        run(DATA,"skipStudy",3,"--studies",dir.resolve("missing.tsv").toString());
        run(DATA.replace("\t30\n","\t41\n"),"mapped",2);
        run(DATA.replace("atlas\t","reference\t"),"duplicate",2);
        run(DATA.replace("\t10\t","\t-1\t"),"invalid",2);
        run(DATA,"palette",2,"--palette","bad");
    }
}

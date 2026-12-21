/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BurdenSymbolsTest {
    private static final String HEADER = "Symbol\tApproved.Symbol\n";
    @TempDir Path tmp;

    private BurdenSymbols read(String content) throws IOException {
        return BurdenSymbols.read(Files.writeString(tmp.resolve("map.tsv"), content));
    }

    @Test
    void exactApprovalWinsButCorrectedAliasesKeepMapOrderAndRepeats() throws IOException {
        var symbols = read(HEADER + "OLD\tGENE\nGENE\tZED\nOTHER\tB\nGENE\tALPHA\nGENE\tZED\n");
        assertEquals(new BurdenSymbols.Result(true, "GENE"), symbols.check("GENE"));
        assertEquals(new BurdenSymbols.Result(false, "ZED /// ALPHA /// ZED"), symbols.check("Gene"));
        assertEquals(new BurdenSymbols.Result(false, "GENE"), symbols.check("OLD"));
        assertEquals(new BurdenSymbols.Result(false, "GENE"), symbols.check("old"));
        assertEquals(new BurdenSymbols.Result(false, "ALPHA"), symbols.check("alpha"));
    }

    @Test
    void humanOrfRuleRequiresChromosomeAndSuffixAndAlsoAppliesToAliases() throws IOException {
        var symbols = read(HEADER + "OLD\tC12orf34\nCXorf1\tXGENE\nOLD2\tPRE-CYorf2\n"
                + "OLD3\tC1ORF\nOLD4\tCAORF2\n");
        assertEquals(new BurdenSymbols.Result(true, "C12orf34"), symbols.check("C12orf34"));
        assertEquals(new BurdenSymbols.Result(false, "C12orf34"), symbols.check("c12ORF34"));
        assertEquals(new BurdenSymbols.Result(false, "XGENE"), symbols.check("cxORF1"));
        assertEquals(new BurdenSymbols.Result(false, "PRE-CYorf2"), symbols.check("pre-cyorf2"));
        assertEquals(new BurdenSymbols.Result(false, "C1ORF"), symbols.check("c1orf"));
        assertEquals(new BurdenSymbols.Result(false, "CAORF2"), symbols.check("caorf2"));
    }

    @Test
    void unmappedIdentifiersStayUnmappedWithoutTrimmingOrRewritingMapKeys() throws IOException {
        var symbols = read(HEADER + "OLD\tGENE\nMixed\tTARGET\nNA\tXK\n");
        assertEquals(new BurdenSymbols.Result(false, "XK"), symbols.check("NA"));
        for (String gene : new String[]{null, "", "UNKNOWN", " GENE", "OLD ", "GENE.1", "Mixed"}) {
            assertEquals(new BurdenSymbols.Result(false, null), symbols.check(gene));
        }
    }

    @Test
    void rejectsMissingOrInexactHeadersAndMalformedRows() {
        for (String content : new String[]{"", HEADER, "Approved.Symbol\tSymbol\nA\tB\n",
                "Symbol\tApproved.Symbol\tchromosome\nA\tB\t1\n", HEADER + "A\n",
                HEADER + "A\tB\tC\n", HEADER + "A\tB\n\n", HEADER + "\tB\n",
                HEADER + "A\t\n", HEADER + "A\t \n", HEADER + " A\tB\n",
                HEADER + "\"A\"\tB\n", HEADER + "A\t\"B\"\n", HEADER + "A\tB\0C\n"}) {
            assertThrows(IOException.class, () -> read(content), content);
        }
    }
}

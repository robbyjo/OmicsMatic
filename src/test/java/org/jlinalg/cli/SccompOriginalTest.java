package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SccompOriginalTest {
    @TempDir Path temp;

    @Test void sourceDefaultsAndSupportedPairedDesign() {
        var params=SccompOriginal.settings(Map.of("composition","~ donor + condition","variability","~condition"));
        assertEquals("~ donor + condition",params.get("composition"));
        assertEquals("pathfinder",params.get("method"));
        assertEquals("0.1",params.get("threshold"));
        assertEquals("0.05",params.get("false-positive-rate"));
        assertEquals("false",params.get("remove-outliers"));
        assertEquals("20000",params.get("max-sampling-iterations"));
    }

    @Test void rejectsInvalidModelsAndNonfiniteCutoffs() {
        Map.of("method","random","composition","~system('embedded command')","false-positive-rate","1",
            "threshold","NaN","max-sampling-iterations","0","seed","0").forEach((k,v)->
                assertThrows(IllegalArgumentException.class,()->SccompOriginal.settings(Map.of(k,v))));
    }

    @Test void missingCountsAndMissingRuntimePublishActionableSkip() throws Exception {
        var out=temp.resolve("missing-data");
        assertEquals(3,SccompOriginal.run("original",new String[]{"--counts",temp.resolve("missing").toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("sample,cell_group,count"));
        var counts=Files.writeString(temp.resolve("counts.tsv"),"sample\tcell_group\tcount\n");
        var retry=temp.resolve("missing-runtime");
        assertEquals(3,SccompOriginal.run("original",new String[]{"--counts",counts.toString(),"--rscript",temp.resolve("absent-R").toString(),"--out",retry.toString()},System.out,System.err));
        assertTrue(Files.readString(retry.resolve("WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(retry.resolve("results.tsv")));
    }

    @Test void warningsCountRawStanProposalMessagesWithoutObservationIdentifiers() throws Exception {
        var log=Files.writeString(temp.resolve("caller.log"),
            "Chain 1 Informational Message: The current Metropolis proposal is about to be rejected because of the following issue:\n"+
            "Exception: private cell-group/example\nChain 2 Informational Message: The current Metropolis proposal is about to be rejected\n");
        assertEquals(2,SccompOriginal.rejectedProposals(log));
    }

    @Test void helpDocumentsTheInputUnitAndRecoverableDraws() {
        var text=new ByteArrayOutputStream();
        assertEquals(0,SccompOriginal.run("original",new String[]{"--help"},new PrintStream(text),System.err));
        assertTrue(text.toString().contains("sample,cell_group,count"));
        assertTrue(text.toString().contains("posterior-draws.tsv.gz"));
        assertTrue(text.toString().contains("--proportions"));
    }

    @Test void ambiguousAbundanceUnitsCannotSelectTheWrongLikelihood() throws Exception {
        var out=temp.resolve("both");
        assertEquals(2,SccompOriginal.run("original",new String[]{"--counts","a.tsv","--proportions","b.tsv","--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("exactly one"));
        assertFalse(Files.exists(out.resolve("results.tsv")));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AshrCliTest {
    @TempDir Path temp;

    private int run(String... args) {
        var buffer = new ByteArrayOutputStream();
        var stream = new PrintStream(buffer);
        return AshrCli.run(args,stream,stream);
    }
    @Test void conditionalFisherEffectsAgreeWithRIncludingBoundaryRows() throws Exception {
        Path input = Files.writeString(temp.resolve("counts.tsv"),
                "id\ttop_in\ttop_out\tbackground_in\tbackground_out\n9\t9\t17\t21\t104\nzero\t0\t8\t2\t41\n");
        Path output = temp.resolve("fit");
        assertEquals(0,run("fisher","--input",input.toString(),"--out",output.toString()));
        var effects = Files.readAllLines(output.resolve("effects.tsv"));
        assertEquals(.956234461756466536, Double.parseDouble(effects.get(1).split("\t")[1]),2e-13);
        assertEquals(.476622568451503414, Double.parseDouble(effects.get(1).split("\t")[2]),1e-15);
        assertEquals("zero\t-Inf\tNA",effects.get(2));
        var full = Files.readAllLines(output.resolve("fisher.tsv")).get(1).split("\t");
        assertEquals(.056177878363686429, Double.parseDouble(full[5]),1e-14);
        assertEquals(.896024285269519827, Double.parseDouble(full[7]),2e-13);
        assertEquals(7.225829089605173117, Double.parseDouble(full[8]),2e-12);
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("zero cell"));
        Path plusOne = temp.resolve("plus-one");
        assertEquals(0,run("fisher","--input",input.toString(),"--out",plusOne.toString(),"--pseudocount","1"));
        assertTrue(Double.isFinite(Double.parseDouble(Files.readAllLines(plusOne.resolve("effects.tsv")).get(2).split("\t")[2])));
    }
    @Test void rejectsDuplicateRowsAndDiscardsPartialScientificProducts() throws Exception {
        var counts = Files.writeString(temp.resolve("bad.tsv"),
                "id\ttop_in\ttop_out\tbackground_in\tbackground_out\nF\t1\t2\t3\t4\nF\t2\t3\t4\t5\n");
        Path out = temp.resolve("failed");
        assertEquals(2,run("fisher","--input",counts.toString(),"--out",out.toString()));
        assertFalse(Files.exists(out.resolve("effects.tsv")));
        assertFalse(Files.exists(out.resolve("fisher.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("unique"));
    }
    @Test void unavailableInputOrRuntimeWritesProminentSkip() throws Exception {
        Path absent = temp.resolve("absent");
        Path out = temp.resolve("skipped");
        assertEquals(3,run("original","--input",absent.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
        Path input = Files.writeString(temp.resolve("input.tsv"),"id\tbetahat\tsebetahat\n1\t2\t1\n");
        Path noR = temp.resolve("no-r");
        assertEquals(3,run("original","--input",input.toString(),"--rscript",absent.toString(),"--out",noR.toString()));
        assertTrue(Files.readString(noR.resolve("WARNINGS.md")).contains("Rscript"));
        assertFalse(Files.exists(noR.resolve("results.tsv")));
    }
    @Test void enforcesDependentOptionsAndPreservesPreexistingOutput() throws Exception {
        Path input = Files.writeString(temp.resolve("input.tsv"),"id\tbetahat\tsebetahat\n1\t2\t1\n");
        Path out = temp.resolve("failed");
        assertEquals(2,run("original","--input",input.toString(),"--out",out.toString(),"--fix-g","true"));
        String expected = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(expected.contains("prior-file"));
        assertEquals(2,run("original","--input",input.toString(),"--out",out.toString()));
        assertEquals(expected,Files.readString(out.resolve("WARNINGS.md")));
    }
    @Test void scientificAdmissionRequiresRetainedOrderDomainAndDimensions() throws Exception {
        String head = "id\tbetahat\tsebetahat\tNegativeProb\tPositiveProb\tlfsr\tsvalue\tlfdr\tqvalue\tPosteriorMean\tPosteriorSD\n";
        String row = "01\t0.25\t0.1\t0.05\t0.8\t0.2\t0.1\t0.15\t0.1\t0.2\t0.092\n";
        Path input = Files.writeString(temp.resolve("input.tsv"),"id\tbetahat\tsebetahat\n01\t0.25\t0.1\n");
        Files.writeString(temp.resolve("prior.tsv"),"component\tweight\tmean\tsd\n1\t1\t0\t1\n");
        Files.writeString(temp.resolve("credible-intervals.tsv"),"id\tlower\tupper\n01\t0\t0.4\n");
        Files.writeString(temp.resolve("posterior-weights.tsv"),"id\tcomponent_1\n01\t1\n");
        Path res = Files.writeString(temp.resolve("results.tsv"),head+row);
        var details = new LinkedHashMap<String,Object>();
        var warnings = new ArrayList<String>();
        AshrOriginalResults.check(input,temp,true,true,details,warnings);
        assertEquals(1,details.get("observations"));
        assertTrue(warnings.isEmpty());
        for (String malformed : List.of(head,head+row.replace("01\t","02\t"),head+row.replace("0.8\t","1.2\t"),head+row+row)) {
            Files.writeString(res,malformed);
            assertThrows(java.io.IOException.class,()->AshrOriginalResults.check(input,temp,true,true,details,warnings));
        }
    }
    @Test void preservesNonunitOriginalWeightsForAnExcludedObservation() throws Exception {
        Path input = Files.writeString(temp.resolve("input.tsv"),"id\tbetahat\tsebetahat\nX\tNA\t1\n");
        Files.writeString(temp.resolve("results.tsv"),
                "id\tbetahat\tsebetahat\tNegativeProb\tPositiveProb\tlfsr\tsvalue\tlfdr\tqvalue\tPosteriorMean\tPosteriorSD\nX\tNA\t1\t0.75\t0\t0.25\t0.25\t0.5\t0.5\t0\t0.7071\n");
        Files.writeString(temp.resolve("prior.tsv"),"component\tweight\ta\tb\n1\t0.5\t0\t0\n2\t0.5\t-1\t1\n");
        Files.writeString(temp.resolve("posterior-weights.tsv"),"id\tcomponent_1\tcomponent_2\nX\t0.5\t0.1\n");
        var w = new ArrayList<String>();
        var d = new LinkedHashMap<String,Object>();
        AshrOriginalResults.check(input,temp,true,false,d,w);
        assertEquals(1,d.get("excluded_nonunit_posterior_weight_rows"));
        assertTrue(w.stream().anyMatch(s -> s.contains("do not sum to one")));
        Files.writeString(input,Files.readString(input).replace("NA","0"));
        Path results = temp.resolve("results.tsv");
        Files.writeString(results,Files.readString(results).replace("NA","0"));
        assertThrows(java.io.IOException.class,()->AshrOriginalResults.check(input,temp,true,false,d,w));
    }
    @Test void publicHelpIncludesOriginalAndNativeAnalyses() {
        var buf = new ByteArrayOutputStream();
        var stream = new PrintStream(buf);
        assertEquals(0,AshrCli.run(new String[]{"--help"},stream,stream));
        for (String op : List.of("original","fisher","fit","posterior"))
            assertTrue(buf.toString().contains("ashr " + op));
    }
}

/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CibersortxNativeTest {
    @TempDir Path home;
    private Path input(String name,String contents) throws IOException {
        return Files.writeString(home.resolve(name),contents);
    }
    private Path output(String name) throws IOException { return Files.createDirectory(home.resolve(name)); }

    @Test void mapsByCellAndKeepsDuplicateGeneSymbolsAndClassLabels() throws IOException {
        Path expr=input("expr.tsv","gene\tc2\tc1\tc3\nc|G\t4\t3\t2\nd|G\t0\t4\t1\n");
        Path labels=input("cells.tsv","Cell\tWGCNAcluster\nc3\tother\nc1\tRG\nc2\tRG\n");
        Path classes=input("class.tsv","source\tphenotype\nRG\tRadial glia\n");
        Path out=output("reference");
        var result=CibersortxNative.run("prepare-reference",Map.of("expression",expr.toString(),"labels",labels.toString(),
                "classes",classes.toString(),"cell-column","Cell","label-column","WGCNAcluster","gene-id","after-pipe"),out);
        assertEquals("GeneSymbol\tRadial glia\tRadial glia\nG\t4\t3\nG\t0\t4\n",Files.readString(out.resolve("reference.tsv")));
        assertEquals(1,result.get("duplicate_gene_rows"));
        assertTrue(Files.readString(out.resolve("cells.tsv")).contains("c3\tother\t\texcluded_by_class_map\tNA"));
    }

    @Test void strictPaperQualityCutoffRetainsRealRoundingAndMissingFitDiagnostics() throws IOException {
        Path path=input("reported.csv","Mixture,A,B,P-value,Correlation,RMSE\npass,0.57,0.42,0,0.6,0.1\nborder,0.35,0.65,0.05,0.8,0.3\nunknown,0,1,NA,0.4,0.4\n");
        Path out=output("summary");
        var result=CibersortxNative.run("summarize-fractions",Map.of("fractions",path.toString(),"p-below","0.05"),out);
        assertEquals(1,result.get("retained_mixtures"));
        assertEquals(1,result.get("nonunit_relative_sums"));
        assertTrue(Files.readString(out.resolve("fractions.tsv")).contains("pass\t0.57\t0.42\t0"));
        String audit=Files.readString(out.resolve("mixtures.tsv"));
        assertTrue(audit.contains("p_at_or_above_threshold")); assertTrue(audit.contains("missing_p_value"));
    }

    @Test void explicitDirectionsUseUntiedExactAndTiedApproximation() throws IOException {
        Path path=input("f.tsv","Mixture\tA\tB\na\t0.1\t0\nb\t0.2\t0\nc\t0.7\t0\nd\t0.9\t1\n");
        Path group=input("groups.tsv","mixture\tgroup\nd\tT\na\tN\nb\tN\nc\tT\n");
        Path contrast=input("contrasts.tsv","first\tsecond\talternative\nN\tT\tless\nT\tN\tgreater\n");
        Path out=output("tests");
        CibersortxNative.run("summarize-fractions",Map.of("fractions",path.toString(),"groups",group.toString(),
                "contrasts",contrast.toString(),"omnibus","true"),out);
        List<String> lines=Files.readAllLines(out.resolve("contrasts.tsv"));
        assertEquals(1.0/6,Double.parseDouble(lines.get(1).split("\t")[7]),1e-12);
        assertEquals(1.0/6,Double.parseDouble(lines.get(2).split("\t")[8]),1e-12);
        assertTrue(lines.get(3).endsWith("asymptotic_tie_corrected_continuity"));
        assertEquals(2.4,Double.parseDouble(Files.readAllLines(out.resolve("omnibus.tsv")).get(1).split("\t")[3]),1e-12);
    }

    @Test void absoluteAndUnscoredTablesRequireExplicitInterpretation() throws IOException {
        Path f=input("abs.tsv","Mixture\tB cells\tAbsolute score (sig.score)\nx\t2.5\t2.5\n");
        var opts=new HashMap<>(Map.of("fractions",f.toString()));
        assertThrows(IOException.class,()->CibersortxNative.run("summarize-fractions",opts,output("wrong")));
        opts.put("mode","absolute");
        assertEquals(1,CibersortxNative.run("summarize-fractions",opts,output("abs")).get("retained_mixtures"));
        opts.put("p-below","0.05");
        assertThrows(IOException.class,()->CibersortxNative.run("summarize-fractions",opts,output("missing")));
    }

    @Test void authenticNoPermutationSentinelIsUnavailableAndSurvivesUnfilteredExport() throws IOException {
        Path f=input("noperm.tsv","Mixture\tA\tP-value\nx\t1\t9999.00000000000000000\n");
        Path out=output("kept");
        assertEquals(1,CibersortxNative.run("summarize-fractions",Map.of("fractions",f.toString()),out).get("retained_mixtures"));
        assertTrue(Files.readString(out.resolve("fractions.tsv")).contains("9999.00000000000000000"));
        assertTrue(Files.readString(out.resolve("mixtures.tsv")).contains("original_9999_unavailable"));
        assertEquals(0,CibersortxNative.run("summarize-fractions",Map.of("fractions",f.toString(),"p-below","0.05"),output("dropped")).get("retained_mixtures"));
    }

    @Test void zeroExpressionCellHasActionableFailure() throws IOException {
        Path expr=input("expr.tsv","gene\ta\tb\nX\t0\t3\n");
        Path labels=input("labels.tsv","cell\tphenotype\na\tA\nb\tB\n");
        IOException e=assertThrows(IOException.class,()->CibersortxNative.run("prepare-reference",
                Map.of("expression",expr.toString(),"labels",labels.toString()),output("zero")));
        assertTrue(e.getMessage().contains("a"));
    }
}

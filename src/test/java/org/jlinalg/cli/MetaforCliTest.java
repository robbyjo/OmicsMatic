/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MetaforCliTest {
    @TempDir Path dir;

    private int fit(String output, String contents, String... extra) throws IOException {
        Path table = dir.resolve(output + ".tsv");
        Files.writeString(table, contents);
        var args = new ArrayList<>(List.of("fit","--input",table.toString(),"--out",dir.resolve(output).toString()));
        args.addAll(List.of(extra));
        try (var log = new PrintStream(OutputStream.nullOutputStream())) {
            return MetaforCli.run(args.toArray(String[]::new),log,log);
        }
    }

    @Test void separatedGroupsAndMissingObservationsKeepSourceRowNumbers() throws IOException {
        String data = "id\tyi\tvi\nA\t1\t.25\nB\t2\t1\nA\tNA\t1\nA\t3\t1\nB\t2\t1\n";
        assertEquals(0,fit("groups",data,"--group-by","id","--method","FE"));
        var coeff = Files.readAllLines(dir.resolve("groups/coefficients.tsv"));
        assertEquals("group.id\tterm\testimate\tse\tstatistic\tp\tci_lower\tci_upper",coeff.get(0));
        assertEquals(1.4,Double.parseDouble(coeff.get(1).split("\t")[2]),1e-12);
        assertTrue(Files.readString(dir.resolve("groups/weights.tsv")).contains("A\t4\t4\t3.0\t"));
        assertTrue(Files.readString(dir.resolve("groups/WARNINGS.md")).contains("Omitted 1"));
        assertEquals(2,fit("order",data,"--group-by","id","--contiguous-groups","true"));
        assertFalse(Files.exists(dir.resolve("order/coefficients.tsv")));
    }

    @Test void treatmentLevelsAndNumericModeratorsPreserveSourceLabels() throws IOException {
        String data = "yi\tvi\tdose\tcohort\n1\t1\t0\tA\n2\t1\t1\tA\n3\t1\t2\tA\n"
                + "4\t1\t0\tB\n5\t1\t1\tB\n6\t1\t2\tB\n";
        assertEquals(0,fit("dose",data,"--method","FE","--moderators","dose","--factors","cohort","--reference-levels","cohort=B"));
        var lines=Files.readAllLines(dir.resolve("dose/coefficients.tsv"));
        assertEquals(List.of("intrcpt","dose","cohortA"),lines.subList(1,4).stream().map(s -> s.split("\t")[0]).toList());
        for (int i=0;i<3;i++) assertEquals(new double[]{4,1,-3}[i],Double.parseDouble(lines.get(i+1).split("\t")[1]),1e-11);
    }

    @Test void moderatedTUsesSquaredRatioAndRejectsAmbiguousUncertainty() throws IOException {
        String data="logFC\tt\n1\t2\n-2\t-2\n0\t0\n";
        assertEquals(0,fit("dreamlet",data,"--effect","logFC","--moderated-t","t","--method","FE"));
        double estimate=Double.parseDouble(Files.readAllLines(dir.resolve("dreamlet/coefficients.tsv")).get(1).split("\t")[1]);
        assertEquals(.4,estimate,1e-12);
        assertEquals(2,fit("strict",data,"--effect","logFC","--moderated-t","t","--na-action","fail"));
        assertEquals(2,fit("ambiguous",data,"--moderated-t","t","--se","t"));
    }

    @Test void incompleteModelsAndBadValuesGiveActionableDiagnostics() throws IOException {
        String table="key\tyi\tvi\nA\tNA\t1\nB\t1\t1\nB\t2\t1e8\n";
        assertEquals(0,fit("limited",table,"--group-by","key","--method","FE"));
        assertTrue(Files.readString(dir.resolve("limited/skipped-groups.tsv")).contains("No complete effects"));
        assertTrue(Files.readString(dir.resolve("limited/diagnostics.tsv")).contains("sampling-variance-ratio"));
        assertEquals(2,fit("invalid","yi\tvi\nwrong\tNA\n"));
        assertTrue(Files.readString(dir.resolve("invalid/WARNINGS.md")).contains("yi"));
    }

    @Test void qProfileBoundsAndFixedEffectFailureAreVisible() throws IOException {
        String table="yi\tvi\n.2\t.04\n-.8\t.08\n1.2\t.12\n.5\t.1\n";
        assertEquals(0,fit("profile",table,"--heterogeneity-ci","true","--method","REML"));
        assertEquals(5,Files.readAllLines(dir.resolve("profile/heterogeneity-ci.tsv")).size());
        assertEquals(2,fit("fixed",table,"--method","FE","--heterogeneity-ci","true"));
    }
}

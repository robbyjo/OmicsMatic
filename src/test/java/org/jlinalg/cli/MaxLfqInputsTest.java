/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class MaxLfqInputsTest {
    @TempDir Path root;
    private Path peptides,evidence,dest;
    private static final String HEAD = "id\tRaw file\tExperiment\tProtein group IDs\tPeptide ID\tModified sequence"
            +"\tCharge\tMS/MS Count\tIntensity\tReverse\tPotential contaminant\n";
    private static final String INDEX = "id\tProtein group IDs\tUnique (Groups)\tReverse\tPotential contaminant\n";
    private static final String PEPS = INDEX+"0\t5\tyes\t\t\n1\t3;4\tno\t\t\n"
            +"2\t7\tyes\t+\t\n3\t8\tyes\t\t+\n4\t9\tno\t\t\n";
    private static final String ROWS =
            "1\trA\tA\t5\t0\tX\t2\t1\t10\t\t\n2\trB\tB\t5\t0\tX\t2\t1\t20\t\t\n"
            +"3\trA\tA\t5\t0\tX\t3\t0\t6\t\t\n4\trB\tB\t5\t0\tX\t3\t0\t12\t\t\n";

    @BeforeEach void create() throws IOException {
        peptides=Files.writeString(root.resolve("peptides.txt"),PEPS);
        evidence=Files.writeString(root.resolve("evidence.txt"),HEAD+ROWS);
    }

    private String run(int expected,String... more) throws IOException {
        dest=root.resolve(UUID.randomUUID().toString());
        List<String> args=new ArrayList<>(List.of("evidence","--input",evidence.toString(),
                "--peptides",peptides.toString(),"--out",dest.toString(),"--normalization","none"));
        args.addAll(List.of(more));
        var buf=new ByteArrayOutputStream();
        try (var io=new PrintStream(buf)) {
            assertEquals(expected,MaxLfqCli.run(args.toArray(String[]::new),io,io),buf::toString);
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertEquals(expected==0,Files.exists(dest.resolve("profiles.tsv")));
        return Files.readString(dest.resolve("WARNINGS.md"));
    }

    @Test void chargesSeparateAndOptionalMsms() throws IOException {
        run(0);
        List<String> lines=Files.readAllLines(dest.resolve("profiles.tsv"));
        assertEquals(3,lines.size());
        assertEquals(16,Double.parseDouble(lines.get(1).split("\t")[4]),1e-10);
        assertEquals(32,Double.parseDouble(lines.get(2).split("\t")[4]),1e-10);
        assertTrue(run(0,"--msms","required").contains("NO_RESULT"));
        assertEquals(1,Files.readAllLines(dest.resolve("edges.tsv")).size());
    }

    @Test void sumPeakSplitsWithinRun() throws IOException {
        Files.writeString(evidence,"5\trA\tA\t5\t0\tX\t2\t0\t5\t\t\n",StandardOpenOption.APPEND);
        assertTrue(run(0).contains("repeated positive"));
        assertEquals(21,Double.parseDouble(Files.readAllLines(dest.resolve("profiles.tsv")).get(1).split("\t")[3]));
        run(2,"--duplicates","reject");
    }

    @Test void uniqueAndFlagPolicies() throws IOException {
        Files.writeString(evidence,"5\trA\tA\t3;4\t1\tQ\t2\t1\t15\t\t\n"
                +"6\trA\tA\t7\t2\tW\t2\t1\t15\t\t\n7\trA\tA\t8\t3\tZ\t2\t1\t15\t\t\n"
                +"8\trA\tA\t9\t4\tY\t2\t1\t25\t\t\n9\trA\tA\t5\t0\tR\t2\t1\t15\t+\t\n",
                StandardOpenOption.APPEND);
        String warn=run(0);
        assertTrue(warn.contains("3 reverse or contaminant rows and 2 nonunique rows"));
        assertEquals(2,Files.readAllLines(dest.resolve("proteins.tsv")).size());
    }

    @Test void missingEvidenceIntensityIsNotImputed() throws IOException {
        Files.writeString(evidence,HEAD+ROWS.replace("\t10\t","\t\t"));
        String warn=run(0);
        assertTrue(warn.contains("NO_RESULT"));
        assertTrue(warn.contains("absent measurements"));
    }

    @Test void rejectWrongAssignmentsAndDuplicateIds() throws IOException {
        Files.writeString(peptides,PEPS.replace("0\t5\t","0\t7\t"));
        run(2);
        Files.writeString(peptides,PEPS+"0\t5\tyes\t\t\n");
        run(2);
        Files.writeString(peptides,PEPS);
        Files.writeString(evidence,HEAD+ROWS+ROWS);
        run(2);
        Files.writeString(evidence,HEAD+ROWS.replace("\t5\t0\t","\t5\t99\t"));
        run(2);
    }

    @Test void requireValidNumericColumnsAndFlags() throws IOException {
        for (String changed : List.of(ROWS.replace("X\t2","X\t0"),ROWS.replace("\t1\t10","\t-1\t10"),
                ROWS.replace("10\t\t","10\tbad\t"),ROWS.replace("\t10\t","\tNaN\t"))) {
            Files.writeString(evidence,HEAD+changed);
            run(2);
        }
    }

    @Test void absentPeptidesSkips() throws IOException {
        peptides=root.resolve("not-present");
        assertTrue(run(3).contains("SKIP3"));
    }
}

/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ConsensusClusterPlusCliTest {
    @TempDir Path tmp;
    private static final String HEADER = "id\ta\tb\tc\td\n";
    private static final String DATA = HEADER+"x\t1\t2\t3\t4\ny\t4\t1\t0\t3\nz\t2\t3\t1\t1\n";
    private static final List<String> ITEMS = List.of("Murder","Assault","UrbanPop","Rape");
    // Direct R fixture, USArrests, seed 2001, 50 draws of 3 items, Ward.D2 at both stages.
    private static final String DRAWS = "36\t24\t20\t28\n24\t38\t22\t30\n20\t22\t34\t26\n28\t30\t26\t42\n";
    private static final String K2 = "1\t3\t1\t1\t0\t0.428571428571429\n"
            +"1\t4\t1\t1\t0\t0.466666666666667\n2\t1\t0\t0\t1\t0\n"
            +"1\t2\t0.428571428571429\t0.466666666666667\t0\t1\n";
    private static final String K3 = "1\t3\t1\t0\t0\t0\n1\t4\t0\t1\t0\t0\n2\t1\t0\t0\t1\t0\n3\t2\t0\t0\t0\t1\n";

    private void problem(String panel,int code,String message,String... options) throws IOException {
        Path dir = Files.createTempDirectory(tmp,"fit"), input = dir.resolve("input.tsv"), out = dir.resolve("out");
        if (panel!=null) Files.writeString(input,panel);
        var args = new ArrayList<>(List.of("--input",input.toString(),"--out",out.toString(),"--max-k","3"));
        args.addAll(Arrays.asList(options));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,ConsensusClusterPlusCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(bytes.toString().contains(code==3 ? "SKIP3" : "FAIL2"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(message),bytes::toString);
        assertFalse(Files.exists(out.resolve("assignments.tsv")));
        assertFalse(Files.exists(out.resolve("fit")));
    }

    @Test void missingRequirementsAreSkips() throws IOException {
        problem(null,3,"Restore");
        problem(DATA,3,"ConsensusClusterPlus 1.50.0");
    }

    @Test void noSilentImputationRecodingOrExclusion() throws IOException {
        problem(DATA.replace("x\t1","x\tNA"),2,"finite");
        problem(DATA.replace("x\t1","y\t1"),2,"Duplicate id");
        problem(DATA.replace("4\t1\t0","1\t1\t0").replace("2\t3\t1","1\t3\t1"),2,"Constant column");
        problem(DATA,2,"Choose an exact","--reverse","unknown");
        problem(DATA,2,"Begin the header","--adjust","age-sex");
        problem(DATA.replace("id\t","id\tage\tsex\t").replace("\nx\t","\nx\t40\t2\t"),2,"Encode sex","--adjust","age-sex");
    }

    @Test void checksResamplingAndPcOptions() throws IOException {
        problem(DATA,2,"Reduce --max-k","--item-fraction","0.5");
        problem(DATA,2,"scores-k must be in","--scores-k","4");
        problem(DATA,2,"--adjust","--scores-k","2","--pc-source","residuals");
        problem(DATA,2,"--inner","--inner","ward");
        problem(DATA,2,"--item-fraction","--item-fraction","1.1");
        problem(DATA,2,"reps must be in","--reps","0");
    }

    private void fixture() throws IOException {
        Files.writeString(tmp.resolve("draws.txt"),DRAWS);
        Files.writeString(tmp.resolve("k2.txt"),K2);
        Files.writeString(tmp.resolve("k3.txt"),K3);
    }

    private Path audit() throws IOException {
        Path output = Files.createTempDirectory(tmp,"results");
        ConsensusClusterPlusAudit.read(tmp,output,ITEMS,List.of(),3,50,3,0,new ArrayList<>());
        return output;
    }

    @Test void reproducesReferenceAreaAndAssignments() throws IOException {
        fixture();
        var output = audit();
        var areas = Files.readAllLines(output.resolve("area.tsv"));
        assertEquals(0.6883333333333334,Double.parseDouble(areas.get(1).split("\t")[1]),1e-14);
        assertEquals(0.452784503631961,Double.parseDouble(areas.get(2).split("\t")[2]),1e-14);
        assertEquals(201,Files.readAllLines(output.resolve("cdf.tsv")).size());
        assertEquals(13,Files.readAllLines(output.resolve("consensus.tsv")).size());
        assertTrue(Files.readString(output.resolve("assignments.tsv")).contains("2\tUrbanPop\t2\t1\t34\tNA"));
    }

    @Test void checksSymmetryAndCoObservation() throws IOException {
        fixture();
        Files.writeString(tmp.resolve("k2.txt"),K2.replaceFirst("0.428571428571429","0.5"));
        assertThrows(IOException.class,this::audit);
        Files.writeString(tmp.resolve("k2.txt"),K2.replace("0.428571428571429","0.52"));
        assertThrows(IOException.class,this::audit);
        Files.writeString(tmp.resolve("k2.txt"),K2);
        Files.writeString(tmp.resolve("draws.txt"),DRAWS.replace("36","30"));
        assertThrows(IOException.class,this::audit);
    }

    @Test void cdfIntervalsIncludeRightEdge() {
        assertEquals(0,ConsensusClusterPlusAudit.bin(0));
        assertEquals(0,ConsensusClusterPlusAudit.bin(0.01));
        assertEquals(24,ConsensusClusterPlusAudit.bin(0.25));
        assertEquals(25,ConsensusClusterPlusAudit.bin(0.250001));
        assertEquals(99,ConsensusClusterPlusAudit.bin(1));
    }
}

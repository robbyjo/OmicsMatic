/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class MagmaRankTest {
    @TempDir Path dir;
    private static final String HEADER = "GENE CHR START STOP NSNPS ZSTAT P\n";

    private String file(String content) throws IOException {
        return Files.writeString(Files.createTempFile(dir,"rank-", ".tsv"),content).toString();
    }

    private Path run(int expected, String format, String input, String sizes, String weights, String... extra)
            throws IOException {
        Path out = Files.createTempDirectory(dir,"run-").resolve("result");
        var args = new ArrayList<>(List.of("rank","--format",format,"--input",input,
                "--sizes",sizes,"--weights",weights,"--out",out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,UTF_8)) {
            int code = MagmaToolsCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(expected,code,log.toString(UTF_8));
        }
        if (expected == 0) {
            for (String name : List.of("ranking.tsv","summary.tsv"))
                assertTrue(Files.readAllLines(out.resolve(name)).size() > 1,name);
        } else if (Files.exists(out)) {
            try (var files = Files.walk(out)) {
                assertTrue(files.noneMatch(f -> f.getFileName().toString().endsWith(".gs")));
            }
        }
        return out;
    }

    private static Map<String,Double> genes(Path out, String file, String trait) throws IOException {
        var lines = Files.readAllLines(out.resolve(file));
        assertEquals("TRAIT\tGENESET",lines.get(0));
        var matches = lines.stream().skip(1).filter(s -> s.startsWith(trait + "\t")).toList();
        assertEquals(1,matches.size(),trait);
        String[] fields = matches.get(0).split("\t",-1);
        assertEquals(2,fields.length);
        var result = new TreeMap<String,Double>();
        for (String pair : fields[1].split(",",-1)) {
            String[] parts = pair.split(":",-1);
            assertEquals(2,parts.length,pair);
            assertFalse(parts[0].isBlank());
            assertNull(result.put(parts[0],Double.parseDouble(parts[1])),pair);
        }
        return result;
    }

    private static void warned(Path out) throws IOException {
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void mhcOverlapIsClosedAndAppliedBeforeRanking() throws IOException {
        String input = file(HEADER
                + "101 6 24999990 25000000 5 21 .001\n"
                + "102 6 34000000 34000010 6 20 .002\n"
                + "103 6 24999999 34000001 5 19 .003\n"
                + "104 6 26000000 26000010 3 18 .004\n"
                + "105 6 34000001 34000008 1 8 .005\n"
                + "106 6 24999990 24999999 6 7 .006\n"
                + "107 3 26000000 26000010 3 9 .007\n");
        String mapping = file("GENE\tSYMBOL\n101\tA\n102\tB\n103\tC\n104\tD\n105\tE\n106\tF\n107\tG\n");
        Path out = run(0,"magma",input,"1,3","raw","--trait","MS","--mapping",mapping,
                "--exclude-region","6:25000000-34000000","--build","GRCh38");
        assertEquals(Map.of("G",9.0),genes(out,"top-1.gs","MS"));
        assertEquals(Map.of("G",9.0,"E",8.0,"F",7.0),genes(out,"top-3.gs","MS"));
    }

    @Test void intersectionDoesNotRefillFromLowerRanks() throws IOException {
        String input = file("GENE\tAD\nENSG1\t12.3456789\nENSG2\t4.25\nENSG3\t3.1\n");
        Path out = run(0,"zscore",input,"2","raw","--expressed",file("GENE\nENSG2\nENSG3\n"));
        assertEquals(Map.of("ENSG1",12.3456789,"ENSG2",4.25),genes(out,"top-2.gs","AD"));
        assertEquals(Map.of("ENSG2",4.25),genes(out,"top-2.expressed.gs","AD"));
    }

    @Test void implicitMatrixRanksEachTraitIndependentlyAndReportsShortLists() throws IOException {
        String input = file("MS\tCRC\nG1\tNA\t-11\nG2\t7\t-2\nG3\t3\t-1\n");
        Path out = run(0,"zscore",input,"1,3","raw","--header","implicit");
        assertEquals(Map.of("G2",7.0),genes(out,"top-1.gs","MS"));
        assertEquals(Map.of("G3",-1.0),genes(out,"top-1.gs","CRC"));
        assertEquals(Map.of("G2",7.0,"G3",3.0),genes(out,"top-3.gs","MS"));
        assertEquals(Map.of("G1",-11.0,"G2",-2.0,"G3",-1.0),genes(out,"top-3.gs","CRC"));
        warned(out);
    }

    @Test void weightsUseSelectedPolicyAndKeepSignedZ() throws IOException {
        String input = file("GENE\tAD\nA\t12.123457\nB\t2.345678\nC\t-1.234567\n");
        Path raw = run(0,"zscore",input,"3","raw");
        Path capped = run(0,"zscore",input,"3","scdrs");
        Path unit = run(0,"zscore",input,"2","uniform");
        assertEquals(Map.of("A",12.123457,"B",2.345678,"C",-1.234567),genes(raw,"top-3.gs","AD"));
        assertEquals(Map.of("A",10.0,"B",2.3457,"C",-1.2346),genes(capped,"top-3.gs","AD"));
        assertEquals(Map.of("A",1.0,"B",1.0),genes(unit,"top-2.gs","AD"));
    }

    @Test void pValuesUseOneSidedUpperTailAndPreserveVerySmallProbabilities() throws IOException {
        String input = file("GENE\tAD\nA\t0.025\nB\t1e-20\nC\t0.95\nD\t0.05\n");
        Path out = run(0,"pvalue",input,"1,4","scdrs");
        assertEquals(Map.of("B",9.2623),genes(out,"top-1.gs","AD"));
        assertEquals(Map.of("A",1.96,"B",9.2623,"C",-1.6449,"D",1.6449),genes(out,"top-4.gs","AD"));
    }

    @Test void tiePoliciesChangeOnlyBoundaryMembership() throws IOException {
        String input = file("GENE\tMS\nX\t6\nZ\t5\nA\t5\nB\t1\n");
        Path byInput = run(0,"zscore",input,"2","raw");
        Path byGene = run(0,"zscore",input,"2","raw","--ties","gene");
        assertEquals(Map.of("X",6.0,"Z",5.0),genes(byInput,"top-2.gs","MS"));
        assertEquals(Map.of("X",6.0,"A",5.0),genes(byGene,"top-2.gs","MS"));
        warned(byInput);
        warned(byGene);
        run(2,"zscore",input,"1,2","raw","--ties","error");
        Path whole = run(0,"zscore",input,"3","raw","--ties","error");
        assertEquals(Map.of("X",6.0,"A",5.0,"Z",5.0),genes(whole,"top-3.gs","MS"));
    }

    @Test void rejectsConflictingMappingAndDuplicateIdentifiers() throws IOException {
        String input = file(HEADER + "101 1 5 10 1 2 .02\n102 2 1 10 1 3 .001\n");
        run(2,"magma",input,"2","raw","--trait","MS","--mapping",
                file("GENE\tSYMBOL\n101\tA\n101\tB\n102\tC\n"));
        run(2,"zscore",file("GENE\tMS\nA\t3\nA\t5\n"),"1","raw");
    }

    @Test void invalidNumbersDoNotPublishAnyGeneSets() throws IOException {
        for (String invalid : List.of("Infinity","-Infinity","oops"))
            run(2,"zscore",file("GENE\tMS\nA\t2\nB\t" + invalid + "\n"),"1","raw");
        for (String invalid : List.of("-0.01","1.01"))
            run(2,"pvalue",file("GENE\tMS\nA\t.2\nB\t" + invalid + "\n"),"1","scdrs");
    }

    @Test void absentInputSkipsDependentCalculation() throws IOException {
        run(3,"magma",dir.resolve("unavailable.genes.out").toString(),"2","raw","--trait","MS");
    }

    @Test void thresholdFiltersUseOnlyFiniteEligibleGenesAndKeepMinimum() throws IOException {
        String input = file("GENE\tMS\nA\t.001\nB\t.021\nC\t.024\nD\t.2\nE\tNA\n");
        Path bh = run(0,"pvalue",input,"4","uniform","--minimum","1","--fdr","0.05");
        assertEquals(3,genes(bh,"top-4.gs","MS").size());
        Path bonf = run(0,"pvalue",input,"4","uniform","--minimum","2","--fwer","0.05");
        assertEquals(Map.of("A",1.0,"B",1.0),genes(bonf,"top-4.gs","MS"));
        run(2,"pvalue",input,"4","uniform","--fdr","0.05","--fwer","0.05");
    }

    @Test void matrixPositionsUseOriginalIdsAndMappingCollisionsFail() throws IOException {
        String input = file("GENE\tMS\tAD\nX\t8\t9\nY\t7\t10\nZ\t6\t7\n");
        String pos = file("GENE\tCHR\tSTART\tSTOP\nX\t6\t1\t10\nY\t6\t11\t12\nZ\t6\t13\t14\n");
        String map = file("GENE\tSYMBOL\nX\tA\nY\tA\nZ\tB\n");
        run(2,"zscore",input,"1","raw","--mapping",map);
        Path result = run(0,"zscore",input,"1","raw","--mapping",map,"--positions",pos,
                "--exclude-region","6:10-10","--build","GRCh38","--traits",file("TRAIT\nMS\n"));
        assertEquals(Map.of("A",7.0),genes(result,"top-1.gs","MS"));
        assertEquals(2,Files.readAllLines(result.resolve("top-1.gs")).size());
        run(2,"zscore",input,"1","raw","--exclude-region","6:10-10","--build","GRCh38");
        run(2,"zscore",input,"1","raw","--traits",file("TRAIT\nunknown\n"));
    }

    @Test void emptyExpressionIntersectionAndEmptyTraitsAreNeverWrittenAsScores() throws IOException {
        Path result = run(0,"zscore",file("GENE\tMS\tAD\nX\t1\tNA\nY\t2\tNA\n"),"1","raw",
                "--expressed",file("GENE\nX\n"),"--no-log","--no-config");
        assertFalse(Files.exists(result.resolve("top-1.expressed.gs")));
        assertEquals(2,Files.readAllLines(result.resolve("top-1.gs")).size());
        assertTrue(Files.readString(result.resolve("summary.tsv")).contains("no_data"));
        warned(result);
    }
}

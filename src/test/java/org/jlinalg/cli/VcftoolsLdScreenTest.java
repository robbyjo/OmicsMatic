/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class VcftoolsLdScreenTest {
    @TempDir Path root;
    private Path input, queries, targets;
    private int attempt;
    private static final String HEADER = "##fileformat=VCFv4.2\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf\n";
    private static final String X = "0|0\t0|0\t0|0\t0|1\t0|1\t1|1";
    private static final String Y = "0|0\t0|0\t0|0\t0|1\t0|1\t0|1";

    private static String site(int pos, String id, String calls) {
        return "1\t" + pos + "\t" + id + "\tA\tG\t.\tPASS\t.\tGT\t" + calls + "\n";
    }

    @BeforeEach void setup() throws Exception {
        input = Files.writeString(root.resolve("panel.vcf"), HEADER + site(10,"x",X) + site(11,"y",Y));
        queries = Files.writeString(root.resolve("queries.tsv"), "ID\tEVENT\nx\tevent1\n");
        targets = Files.writeString(root.resolve("targets.tsv"), "ID\tTRAIT\ny\ttrait1\n");
    }

    private String reported(String rows) throws Exception {
        return Files.writeString(root.resolve("reference.tsv"), "ID1\tID2\tROW\n" + rows).toString();
    }

    private Path run(int expected, String mode, String window, String... extra) {
        var dest = root.resolve("run" + (++attempt));
        var args = new ArrayList<>(List.of("ld-screen", "--input", input.toString(),
                "--queries", queries.toString(), "--targets", targets.toString(),
                "--mode", mode, "--window-bp", window, "--out", dest.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        var stream = new PrintStream(log);
        assertEquals(expected, VcftoolsCli.run(args.toArray(String[]::new), stream, stream), log.toString());
        if (expected != 0) {
            for (String file : List.of("links.tsv","reported.tsv","markers.tsv"))
                assertFalse(Files.exists(dest.resolve(file)));
        }
        return dest;
    }

    private static List<Map<String,String>> read(Path dir, String file) throws Exception {
        var lines = Files.readAllLines(dir.resolve(file + ".tsv"));
        var fields = lines.get(0).split("\t", -1);
        var rows = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            var cells = line.split("\t", -1);
            assertEquals(fields.length, cells.length, line);
            var row = new HashMap<String,String>();
            for (int i=0; i<fields.length; i++) assertNull(row.put(fields[i], cells[i]));
            rows.add(row);
        }
        return rows;
    }

    private static Map<String,String> byKey(Path dir, String file, String key, String field) throws Exception {
        var result = new HashMap<String,String>();
        for (var row : read(dir,file)) assertNull(result.put(row.get(key),row.get(field)));
        return result;
    }

    @Test void strictCutoffUsesUnroundedCorrelation() throws Exception {
        // Dosage vectors (0,0,0,1,1,2) and (0,0,0,1,1,1) have r² = 12² / 180.
        String pairs = reported("x\ty\t8\n");
        var equal = run(0,"genotype","all","--reported",pairs);
        assertTrue(read(equal,"links").isEmpty());
        assertEquals(Map.of("8","below"),byKey(equal,"reported","ROW","STATUS"));
        var lower = run(0,"genotype","1","--min-r2","0.7999999999999999");
        var links = read(lower,"links");
        assertEquals(1,links.size());
        assertEquals(0.8,Double.parseDouble(links.get(0).get("GENO_R2")),1e-14);
        assertTrue(read(run(0,"genotype","all","--min-r2","0.8"),"links").isEmpty());
    }

    @Test void phaseSwitchChangesHaplotypeOnlyAndLabelsDoNotMultiplyPairRows() throws Exception {
        var gz = root.resolve("panel.vcf.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(gz))) {
            out.write((HEADER + site(10,"x",X) + site(11,"y",X.replace("0|1","1|0")))
                    .getBytes(StandardCharsets.UTF_8));
        }
        input = gz;
        Files.writeString(queries,"ID\tEVENT\nx\tevent1\nx\tevent2\n");
        Files.writeString(targets,"ID\tTRAIT\ny\ttrait1\ny\ttrait2\n");
        var rows = read(run(0,"both","all"),"links");
        assertEquals(1,rows.size());
        var link = rows.get(0);
        assertEquals("x",link.get("ID1"));
        assertEquals("y",link.get("ID2"));
        assertEquals("ld",link.get("RELATION"));
        assertEquals("true",link.get("GENO_PASS"));
        assertEquals("false",link.get("HAP_PASS"));
        assertEquals(1,Double.parseDouble(link.get("GENO_R2")),1e-14);
        assertEquals(1.0/16,Double.parseDouble(link.get("HAP_R2")),1e-14);
        assertTrue(read(run(0,"haplotype","all"),"links").isEmpty());
    }

    @Test void identitiesAndAliasesDoNotImplyMeasuredLd() throws Exception {
        Files.writeString(input,HEADER + site(10,"x;altX",X));
        Files.writeString(targets,"ID\tTRAIT\nx\ttrait1\naltX\ttrait2\n");
        var result = run(0,"both","0","--reported",reported("x\tx\t8\nx\taltX\t9\n"));
        assertEquals(Map.of("x","same_id","altX","alias"),byKey(result,"links","ID2","RELATION"));
        assertEquals(Map.of("8","same_id","9","alias"),byKey(result,"reported","ROW","STATUS"));
        for (var link : read(result,"links")) {
            assertEquals("NA",link.get("GENO_R2"));
            assertEquals("NA",link.get("HAP_R2"));
        }
    }

    @Test void reportedPairsRetainFailureReasonsAndBothWindowEdges() throws Exception {
        Files.writeString(input, HEADER + site(5,"left",X) + site(10,"x",X)
                + site(12,"mono","0|0\t0|0\t0|0\t0|0\t0|0\t0|0")
                + site(15,"right",X) + site(16,"far",X)
                + site(10,"trans",X).replaceFirst("^1","2"));
        Files.writeString(targets,"ID\tTRAIT\nleft\tL\nright\tR\nmono\tM\nfar\tF\ntrans\tT\nabsent\tA\n");
        var reference = reported("x\tleft\t8\nx\tright\t9\nx\tmono\t10\nx\tfar\t11\nx\ttrans\t12\nx\tabsent\t13\n");
        var result = run(0,"genotype","5","--reported",reference);
        assertEquals(Map.of("left","ld","right","ld"),byKey(result,"links","ID2","RELATION"));
        assertEquals(Map.of("8","linked","9","linked","10","undefined","11","outside_window",
                "12","different_chromosome","13","unavailable"),byKey(result,"reported","ROW","STATUS"));
        assertTrue(Files.exists(result.resolve("WARNINGS.md")));
    }

    @Test void duplicateVcfIdsAndMultiallelicSitesAreUnavailable() throws Exception {
        Files.writeString(input,HEADER + site(10,"x",X) + site(11,"dup",X)
                + site(12,"multi",X).replace("\tG\t","\tG,C\t") + site(13,"dup",Y));
        Files.writeString(targets,"ID\tTRAIT\ndup\tD\nmulti\tM\nabsent\tA\n");
        var result = run(0,"both","all");
        assertTrue(read(result,"links").isEmpty());
        var markers = byKey(result,"markers","ID","STATUS");
        assertEquals("ok",markers.get("x"));
        assertEquals("ambiguous",markers.get("dup"));
        assertEquals("multiallelic",markers.get("multi"));
        assertEquals("missing",markers.get("absent"));
        assertTrue(Files.exists(result.resolve("WARNINGS.md")));
    }

    @Test void keepAndPairwiseMissingnessSelectTheObservationCount() throws Exception {
        Files.writeString(input, HEADER + site(10,"x","0/0\t0/1\t./.\t0/1\t1/1\t0/0")
                + site(11,"y","1/1\t0/1\t1/1\t./.\t0/0\t0/0"));
        Path keep = Files.writeString(root.resolve("keep"),"e\nd\na\nc\nb\n");
        var rows = read(run(0,"genotype","all","--keep",keep.toString()),"links");
        assertEquals(1,rows.size());
        assertEquals("3",rows.get(0).get("N_INDV"));
        assertEquals(1,Double.parseDouble(rows.get(0).get("GENO_R2")),1e-14);
        Files.writeString(keep,"a\nunknown\n");
        run(2,"genotype","all","--keep",keep.toString());
    }

    @ParameterizedTest @ValueSource(strings={"haplotype","both"})
    void unphasedCallsCannotSupplyHaplotypeLd(String mode) throws Exception {
        Files.writeString(input,HEADER + site(10,"x",X.replace('|','/')) + site(11,"y",Y));
        run(2,mode,"all");
    }

    @Test void malformedInputsDoNotPublishEstimates() throws Exception {
        run(2,"other","all");
        run(2,"both","-1");
        run(2,"genotype","all","--min-r2","NaN");
        run(2,"genotype","all","--min-r2","1.1");
        run(2,"genotype","all","--ignored","value");
        var original = Files.readString(input);
        Files.writeString(input,original.replace("\ta\tb\t","\ta\ta\t"));
        run(2,"both","all");
        Files.writeString(input,HEADER + original);
        run(2,"both","all");
        Files.writeString(input,HEADER + site(10,"x",X.replace("1|1","1|2")) + site(11,"y",Y));
        run(2,"both","all");
        Files.writeString(input,original);
        Files.writeString(queries,"EVENT\tID\nevent1\tx\n");
        run(2,"both","all");
    }

    @Test void missingFilesSkip() {
        run(3,"both","all","--keep",root.resolve("missing.txt").toString());
        input = root.resolve("missing.vcf");
        run(3,"both","all");
    }

    @Test void phaseSetMismatchDoesNotTurnIntoNegativeEvidence() throws Exception {
        String first=site(10,"x",X).replace("\tGT\t","\tGT:PS\t").replace("0|1","0|1:10");
        String second=site(11,"y",X).replace("\tGT\t","\tGT:PS\t").replace("0|1","0|1:11");
        Files.writeString(input,HEADER+first+second);
        var both=run(0,"both","all","--write-all","true");
        var record=read(both,"pairs").get(0);
        assertEquals("true",record.get("GENO_PASS"));
        assertEquals("true",record.get("PHASE_CONFLICT"));
        assertEquals("NA",record.get("HAP_PASS"));
        var hap=run(0,"haplotype","all","--reported",reported("x\ty\t1\n"));
        assertEquals("phase_conflict",read(hap,"reported").get(0).get("STATUS"));
        var skipped=read(hap,"queries").get(0);
        assertEquals("0",skipped.get("TESTED"));
        assertEquals("1",skipped.get("PHASE_SKIPPED"));
        assertEquals("0",skipped.get("OUTSIDE_WINDOW"));
        assertEquals("1",read(both,"queries").get(0).get("TESTED"));
        assertTrue(Files.readString(hap.resolve("WARNINGS.md")).contains("No distinct-record LD comparisons"));
        Files.writeString(input,HEADER+first+second.replace(":11",":010"));
        assertEquals("true",read(run(0,"both","all"),"links").get(0).get("HAP_PASS"));
    }

    @Test void testDecimalBoundaryBeyondBinary64Precision() throws Exception {
        assertEquals(1,read(run(0,"genotype","all","--min-r2","0.799999999999999999999"),"links").size());
        assertTrue(read(run(0,"genotype","all","--min-r2","0.800000000000000000001"),"links").isEmpty());
    }

    @Test void provenanceAndIndependentTraitLabels() throws Exception {
        Files.writeString(queries,"ID\tEVENT\nx\ta,b\nx\tc\nx\tc\n");
        Files.writeString(targets,"ID\tTRAIT\ny\tx\ny\ty\n");
        var dir=run(0,"genotype","all","--min-r2","0.5","--reported",reported("x\ty\t8\nx\ty\t17\n"));
        assertEquals(4,read(dir,"event-traits").size());
        assertEquals(2,read(dir,"reported").size());
        assertEquals(1,read(dir,"links").size());
        assertFalse(Files.exists(dir.resolve("pairs.tsv")));
        assertTrue(Files.readString(dir.resolve("manifest.yaml")).contains(FollowupSupport.hash(queries)));
        run(2,"both","all","--reported",reported("z\ty\t8\n"));
    }
}

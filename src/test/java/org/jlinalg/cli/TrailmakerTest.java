/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class TrailmakerTest {
    @TempDir Path root;
    private static final String MATRIX="%%MatrixMarket matrix coordinate integer general\n";
    private static final String CELLS="bc_wells,sample,species,gene_count,tscp_count,mread_count,bc1_well,bc2_well,bc3_well\n";
    private static final String LIBS="sublibrary\tmatrix\tgenes\tcells\n";
    private static final String FIRST="s1\ta.mtx\tgenes.csv\ta.csv\n";
    private static final String SECOND="s2\tb.mtx\tgenes.csv\tb.csv\n";

    private Path file(String name,String text) throws IOException {
        return Files.writeString(root.resolve(name),text);
    }

    private void data() throws IOException {
        file("genes.csv","gene_id,gene_name,genome\nid1,A,mm10\nid2,A,mm10\n");
        file("a.csv",CELLS+"bc1,X,mm10,1,10,22,A1,B1,C1\nbc2,X,mm10,1,9,15,A1,B3,C2\n");
        file("b.csv",CELLS+"bc1,X,mm10,2,10,23,A1,B1,C1\n");
        file("a.mtx",MATRIX+"2 2 2\n1 1 10\n2 2 9\n");
        file("b.mtx",MATRIX+"1 2 2\n1 1 1\n1 2 9\n");
        file("libs",LIBS+FIRST+SECOND);
    }

    private Path run(int code,String... args) throws IOException {
        var cmd=new ArrayList<>(List.of(args));
        Path dest=root.resolve("result"+code);
        cmd.add("--out");
        cmd.add(dest.toString());
        var log=new ByteArrayOutputStream();
        var stream=new PrintStream(log);
        assertEquals(code,SplitPipeCli.run(cmd.toArray(String[]::new),stream,stream),log::toString);
        String msg=Files.readString(dest.resolve("WARNINGS.md"));
        assertTrue(msg.contains("Original Trailmaker execution skipped"));
        if (code!=0) {
            try (var paths=Files.list(dest)) { assertEquals(3,paths.count()); }
            assertTrue(msg.contains(code==3?"SKIP3":"FAIL2"));
        }
        return dest;
    }

    private Path runDge(int code,String... options) throws IOException {
        var args=new ArrayList<>(List.of("trailmaker","--libraries",root.resolve("libs").toString(),"--stage","filtered"));
        args.addAll(List.of(options));
        return run(code,args.toArray(String[]::new));
    }

    @Test void combinedRetainsSameBarcodeInTwoLibraries() throws IOException {
        data();
        Path out=runDge(0);
        Path d=out.resolve("all-sample/DGE_filtered");
        assertTrue(Files.readString(d.resolve("count_matrix.mtx")).endsWith("3 2 4\n1 1 10\n2 2 9\n3 1 1\n3 2 9\n"));
        var lines=Files.readAllLines(d.resolve("cell_metadata.csv"));
        assertTrue(lines.get(1).startsWith("bc1__s1,"));
        assertTrue(lines.get(3).startsWith("bc1__s2,"));
        var ranks=Files.readAllLines(out.resolve("ranks.tsv"));
        assertTrue(ranks.get(1).contains("bc1__s1"));
        assertTrue(ranks.get(2).contains("bc1__s2"));
        assertEquals("X\t3\t29\t60\t1\t10\t22",Files.readAllLines(out.resolve("samples.tsv")).get(1));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Distinct gene IDs"));
    }

    @Test void unfilteredFloorAndOrderedRemap() throws IOException {
        data();
        Path out=run(0,"trailmaker","--libraries",root.resolve("libs").toString(),"--stage","unfiltered");
        Path d=out.resolve("all-sample/DGE_unfiltered");
        assertTrue(Files.readString(d.resolve("count_matrix.mtx")).endsWith("2 2 3\n1 1 10\n2 1 1\n2 2 9\n"));
        assertTrue(Files.readString(out.resolve("samples.tsv")).contains("X\t2\t20\t45\t1.5\t10\t22.5"));
        assertTrue(Files.readString(out.resolve("wells.tsv")).contains("2\tB3\t0\t0\t0"));
        assertTrue(Files.readString(out.resolve("ranks.tsv")).contains("bc2__s1\t1\t9\t15\tfalse"));
    }

    @Test void suppliedCutoffNoSurvivors() throws IOException {
        data();
        Path out=run(0,"trailmaker","--libraries",root.resolve("libs").toString(),"--stage","unfiltered",
                "--cutoffs",file("cutoffs","sample\tmin_transcripts\nX\t11\n").toString());
        assertFalse(Files.exists(out.resolve("all-sample")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void cutoffRequiresExactSampleSet() throws IOException {
        data();
        run(2,"ranks","--cells",root.resolve("a.csv").toString(),"--stage","unfiltered",
                "--cutoffs",file("mins","sample\tmin_transcripts\nX\t10\nY\t10\n").toString());
    }

    @Test void explicitZeroDoesNotInflateDetectedGenes() throws IOException {
        data();
        file("a.mtx",MATRIX+"2 2 3\n1 1 10\n1 2 0\n2 2 9\n");
        var out=runDge(0);
        assertTrue(Files.readString(out.resolve("all-sample/DGE_filtered/count_matrix.mtx")).contains("1 2 0\n"));
    }

    @Test void metadataMismatchRemovesPartialProducts() throws IOException {
        data();
        file("b.mtx",MATRIX+"1 2 2\n1 1 1\n1 2 8\n");
        runDge(2);
    }

    @Test void duplicatedCoordinateIsRejected() throws IOException {
        data();
        file("a.mtx",MATRIX+"2 2 3\n1 1 10\n1 1 0\n2 2 9\n");
        runDge(2);
    }

    @Test void swappedGenesCannotBeCombined() throws IOException {
        data();
        file("other.csv","gene_id,gene_name,genome\nid2,A,mm10\nid1,A,mm10\n");
        file("libs",LIBS+FIRST+SECOND.replace("genes","other"));
        runDge(2);
    }

    @Test void repeatedInputCannotMasqueradeAsNewSublibrary() throws IOException {
        data();
        file("libs",LIBS+FIRST+FIRST.replace("s1","s2"));
        runDge(2);
    }

    @Test void repeatedBarcodeIsRejectedWithinOneLibrary() throws IOException {
        data();
        file("a.csv",Files.readString(root.resolve("a.csv")).replace("bc2","bc1"));
        runDge(2);
    }

    @Test void skippedMissingMatrix() throws IOException {
        data();
        file("libs",LIBS+FIRST+SECOND.replace("b.mtx","missing.mtx"));
        runDge(3);
    }

    @Test void ranksUseWideTotalsAndQuotedLabels() throws IOException {
        Path input=file("r.csv",CELLS+"X,\"a,b\",g,1,2000000000,3000000000,A1,A1,A1\n"
                +"Y,\"a,b\",g,2,2000000000,3000000000,A1,A1,A1\n");
        var out=run(0,"ranks","--stage","unfiltered","--cells",input.toString());
        assertTrue(Files.readString(out.resolve("samples.tsv")).contains("a,b\t2\t4000000000\t6000000000"));
    }

    @Test void downstreamThresholdsAreStrict() {
        assertTrue(TrailmakerStudy.pass(301,501,5));
        assertFalse(TrailmakerStudy.pass(301,600,6));
        assertFalse(TrailmakerStudy.pass(300,5000,1));
        assertFalse(TrailmakerStudy.pass(10000,20000,1));
        assertFalse(TrailmakerStudy.pass(301,500,1));
        assertFalse(TrailmakerStudy.pass(301,100000,1));
    }

    @Test void studyZeroFeaturesKeepsEarlierMatrix() throws IOException {
        data();
        var out=runDge(0,"--p158","true");
        assertTrue(Files.exists(out.resolve("all-sample/DGE_filtered/count_matrix.mtx")));
        assertTrue(Files.readString(out.resolve("study_features.tsv")).contains("id2\tA.1\t0\tfalse"));
        assertTrue(Files.readString(out.resolve("study_cells.tsv")).contains("false\tNA\tNA\tNA\tfalse"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }
}

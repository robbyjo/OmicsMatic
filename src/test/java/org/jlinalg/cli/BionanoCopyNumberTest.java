/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BionanoCopyNumberTest {
    @TempDir Path dir;
    private static final String MAP = "#h\tCMapId\tContigLength\tSiteID\tLabelChannel\tPosition\tCoverage\n";
    private static final String CALL = "#Id\tChromosome\tStart\tEnd\tWidth\tType\tfractionalCopyNumber\tCopyNumber\tConfidence\tMask_overlap_fract\n";
    private Path file(String name,String text) throws Exception { return Files.writeString(dir.resolve(name),text); }
    private int run(String mode,String target,Path input,String... options) {
        var args = new ArrayList<>(List.of(mode,"--out",dir.resolve(target).toString(),"--input",input.toString()));
        args.addAll(List.of(options));
        return BionanoCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    @Test void coveragePairsReorderedControlsAndPreservesZeroAndMissing() throws Exception {
        Path query = file("q.cmap",MAP+"1\t100\t1\t1\t10\t20\n1\t100\t2\t1\t11\t40\n1\t100\t3\t1\t33\t30\n1\t100\t4\t1\t40\tNA\n1\t100\t5\t0\t100\t0\n");
        file("a.cmap",MAP.replace("#h\t","#h ")+"1\t100\t4\t1\t40\t2\n1\t100\t1\t1\t10\t1\n1\t100\t2\t1\t11\t2\n1\t100\t3\t1\t33\t0\n");
        file("b.cmap",MAP+"1\t100\t2\t1\t11\t2\n1\t100\t3\t1\t33\t0\n1\t100\t1\t1\t10\t1\n1\t100\t4\t1\t40\tNA\n");
        Path controls = file("controls","a.cmap\nb.cmap\n");
        assertEquals(0,run("normalize-coverage","ok",query,"--controls",controls.toString()));
        var rows = Files.readAllLines(dir.resolve("ok/labels.tsv"));
        assertEquals(5,rows.size());
        assertTrue(rows.get(1).endsWith("\t2.0\t1.0\t20.0\tok"));
        assertTrue(rows.get(2).endsWith("\t4.0\t2.0\t20.0\tok"));
        assertTrue(rows.get(3).endsWith("\t0.0\t0.0\tNA\tzero-control"));
        assertTrue(rows.get(4).endsWith("\tNA\tNA\tNA\tmissing-control"));
        assertTrue(Files.exists(dir.resolve("ok/WARNINGS.md")));
    }
    @Test void mismatchDuplicateAndMissingHaveExplicitExitStatus() throws Exception {
        Path q = file("q",MAP+"1\t15\t1\t1\t3\t4\n");
        file("m",MAP+"1\t15\t1\t1\t4\t6\n");
        assertEquals(2,run("normalize-coverage","wrong",q,"--controls",file("l","m\n").toString()));
        assertFalse(Files.exists(dir.resolve("wrong/labels.tsv")));
        assertEquals(2,run("normalize-coverage","same",q,"--controls",file("l2","q\n").toString()));
        assertEquals(3,run("normalize-coverage","absent",q,"--controls",dir.resolve("absent-list").toString()));
        assertTrue(Files.readString(dir.resolve("absent/WARNINGS.md")).contains("SKIP3"));
    }
    @Test void copyNumberReviewHandlesNestedClosedIntervalsAndSourceMaskFlags() throws Exception {
        Path cnv = file("calls",CALL+"1\t1\t10\t40\t31\tgain\t2.45\t2\t1\t0.20\n2\t1\t20\t30\t11\tloss_masked\t1.9\t2\t0.97\t0.80\n3\t1\t30\t30\t1\tgain\t2.1\t2\tNA\t0\n");
        Path labels = file("labels","#CMapId\tLabelChannel\tPosition\tCoverage\tNormalizedCoverage\tfractionalCopyNumber\n1\t1\t40\t8\t4\t3\n1\t1\t30\t2\tNA\t1\n1\t1\t10\t5\t2\t2\n1\t0\t40\t99\t99\t99\n");
        assertEquals(0,run("cnv-review","result",cnv,"--labels",labels.toString(),"--min-confidence","0.97",
                "--max-mask-fraction","0.2","--exclude-masked","true"));
        var rows = Files.readAllLines(dir.resolve("result/calls.tsv"));
        assertEquals(4,rows.size());
        assertTrue(rows.get(1).endsWith("\tretained\t\t3\t3\t5.0\t2\t3.0\t3\t2.0"),rows.get(1));
        assertTrue(rows.get(2).endsWith("\tfiltered\tmask-overlap,masked-call\t1\t1\t2.0\t0\tNA\t1\t1.0"));
        assertTrue(rows.get(3).contains("\tunassessable\tmissing-filter-value\t1"));
    }
    @Test void invalidInclusiveWidthRollsBackAndMissingConverterSkips() throws Exception {
        Path cnv = file("bad",CALL+"x\t1\t10\t20\t10\tgain\t2.5\t2\t1\t0\n");
        assertEquals(2,run("cnv-review","bad-output",cnv));
        assertFalse(Files.exists(dir.resolve("bad-output/calls.tsv")));
        assertEquals(3,run("smap-to-vcf","no-runtime",cnv,"--reference",cnv.toString(),"--xmap",cnv.toString(),
                "--accession","GCA_000001405.15","--sample","Demo","--script",dir.resolve("missing.py").toString()));
        assertFalse(Files.exists(dir.resolve("no-runtime/calls.vcf")));
    }
}

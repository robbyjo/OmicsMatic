/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IsoTwasBurdenTest {
    @TempDir Path dir;

    private int run(String model, String gwas, String ld, String... options) throws Exception {
        Path m = dir.resolve("model.tsv"), g = dir.resolve("gwas.tsv"), l = dir.resolve("ld.tsv");
        Files.writeString(m,model); Files.writeString(g,gwas); Files.writeString(l,ld);
        var args = new ArrayList<>(List.of("burden","--model",m.toString(),"--gwas",g.toString(),
                "--ld",l.toString(),"--gene","Gene1","--out",dir.resolve("out").toString()));
        args.addAll(List.of(options));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return IsoTwasCli.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void labeledLdAndFirstAlleleRulePreserveStatusesAndTopSnp() throws Exception {
        String m = "Feature\tSNP\tWeight\tR2\tALT\tREF\nT\ts2\t2\t0.5\tC\tT\nT\ts1\t1\t0.5\tA\tC\n"
                 + "cut\ts1\t1\t0.01\tA\tC\nabsent\ts3\t1\t0.9\tA\tC\n";
        String g = "SNP\tA1\tA2\tZ\ns1\tA\tC\t3\ns2\tG\tA\t2\n";
        String ld = "SNP\ts2\ts1\ns1\t0.3\t1\ns2\t1\t0.3\n";
        assertEquals(0,run(m,g,ld,"--alpha","0"));
        var data = Files.readAllLines(dir.resolve("out/results.tsv"));
        assertEquals(2,data.size());
        String[] result = data.get(1).split("\t");
        assertEquals(-1 / Math.sqrt(6.2),Double.parseDouble(result[2]),1e-14);
        assertEquals(1,Double.parseDouble(result[4]));
        assertEquals("s1",result[5]);
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("allele"));
        assertEquals(List.of("Feature\tstatus","T\ttested","cut\tbelow_R2_cutoff","absent\tno_matching_SNPs"),
                Files.readAllLines(dir.resolve("out/status.tsv")));
    }

    @Test void positionModeAndBetaSeUseNamedLd() throws Exception {
        String m = "Feature\tChromosome\tPosition\tWeight\tR2\tALT\tREF\nT\t1\t100\t2\t0.8\tA\tC\n";
        String g = "Chromosome\tPosition\tA1\tA2\tBeta\tSE\n1\t100\tA\tC\t-2\t0.5\n";
        assertEquals(0,run(m,g,"\t1:100\n1:100\t1\n","--use-pos","true","--alpha","1","--nperms","9"));
        var r = Files.readAllLines(dir.resolve("out/results.tsv")).get(1).split("\t");
        assertEquals(-4,Double.parseDouble(r[2]));
        assertEquals(0.1,Double.parseDouble(r[4]));
        assertEquals("1:100",r[5]);
    }

    @Test void zeroVariancePreservesTheObservedInfiniteScore() throws Exception {
        String m = "Feature\tSNP\tWeight\tR2\tALT\tREF\nT\ta\t1\t1\tG\tC\n";
        String g = "SNP\tA1\tA2\tZ\na\tG\tC\t2\n";
        assertEquals(0,run(m,g,"SNP\ta\na\t0\n","--nperms","4"));
        var r = Files.readAllLines(dir.resolve("out/results.tsv")).get(1).split("\t");
        assertEquals("Inf",r[2]); assertEquals(0,Double.parseDouble(r[3])); assertEquals(0.2,Double.parseDouble(r[4]));
    }

    @Test void malformedUnmatchedGwasValueIsReported() throws Exception {
        String m = "Feature\tSNP\tWeight\tR2\tALT\tREF\nT\ta\t1\t1\tG\tC\n";
        String g = "SNP\tA1\tA2\tZ\na\tG\tC\t1\nb\tA\tT\toops\n";
        assertEquals(2,run(m,g,"SNP\ta\na\t1\n"));
        assertFalse(Files.exists(dir.resolve("out/results.tsv")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("oops"));
    }

    @Test void missingLdFailsWithoutPublishedResults() throws Exception {
        String m = "Feature\tSNP\tWeight\tR2\tALT\tREF\nT\ta\t1\t1\tG\tC\n";
        assertEquals(2,run(m,"SNP\tA1\tA2\tZ\na\tG\tC\t2\n","SNP\tb\nb\t1\n"));
        assertFalse(Files.exists(dir.resolve("out/results.tsv")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("absent"));
    }

    @Test void repeatedJoinRequestsOriginalAndReportsMissingRuntime() throws Exception {
        String m = "Feature\tSNP\tWeight\tR2\tALT\tREF\nT\ta\t1\t1\tG\tC\nT\ta\t2\t1\tC\tT\n";
        assertEquals(3,run(m,"SNP\tA1\tA2\tZ\na\tG\tC\t2\n","SNP\ta\na\t1\n",
                "--rscript",dir.resolve("missing-Rscript").toString()));
        assertFalse(Files.exists(dir.resolve("out/results.tsv")));
        String w = Files.readString(dir.resolve("out/WARNINGS.md"));
        assertTrue(w.contains("Repeated")); assertTrue(w.contains("SKIP3"));
    }
}

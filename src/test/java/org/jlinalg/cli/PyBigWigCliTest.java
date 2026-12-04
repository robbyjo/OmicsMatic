package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.BigWigMeans;
import org.jlinalg.genetics.BigWigSignal;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PyBigWigCliTest {
    @TempDir Path temp;

    private Path fixture(String name) throws Exception {
        return Path.of(Objects.requireNonNull(getClass().getResource("/igv/bigwig/" + name + ".bw")).toURI());
    }

    @Test void exactMatchesCompleteRawIntervalsForAllThreeEncodings() throws Exception {
        for (String kind : List.of("bedgraph-3","variable-3","fixed-3","many-chromosomes","many-raw-blocks")) {
            Path file = fixture(kind);
            var reference = BigWigSignal.read(file, 10_000_000, 1_000_000, 16_777_216);
            try (var index = new BigWigMeans(file)) {
                assertEquals(reference.dictionary(),index.chromosomes());
                var random = new Random(47);
                for (int i=0; i<50; i++) {
                    var selected = reference.segments().get(random.nextInt(reference.segments().size()));
                    long start = Math.max(0, selected.start()-37);
                    long end = Math.min(index.chromosomes().get(selected.chromosome()),selected.end()+131);
                    double sum=0; long length=0;
                    for (var r : reference.segments()) {
                        if (!r.chromosome().equals(selected.chromosome())) continue;
                        long overlap = Math.max(0, Math.min(end,r.end())-Math.max(start,r.start()));
                        sum += r.value()*overlap;
                        length += overlap;
                    }
                    assertEquals(sum/length,index.mean(selected.chromosome(),start,end,true));
                }
            }
        }
    }

    @Test void uncoveredAndPartialBinsAndFailurePublication() throws Exception {
        Path bed = temp.resolve("windows.bed"), output = temp.resolve("output.tsv");
        Files.writeString(bed,"chr1\t0\t7\nchr1\t0\t8\n");
        String[] args = {"stats","--track",fixture("bedgraph-0").toString(),"--bins",bed.toString(),"--mode","exact","--out",output.toString()};
        assertEquals(0,PyBigWigCli.run(args,System.out,System.err));
        assertEquals(List.of("chrom\tstart\tend\tmean","chr1\t0\t7\tNA","chr1\t0\t8\t-15.30048656463623"), Files.readAllLines(output));
        assertEquals(2,PyBigWigCli.run(args,System.out,System.err));
        Files.delete(output);
        Files.writeString(bed,"chr1\t0\t8\nchr2\t2\t8\n");
        assertEquals(2,PyBigWigCli.run(args,System.out,System.err));
        assertFalse(Files.exists(output));
    }
}

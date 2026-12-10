/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FitHiChIPCoverageTest {
    @TempDir Path dir;
    static final String HEADER = "chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tcount\n";

    private Path file(String name, String text) throws Exception {
        return Files.writeString(dir.resolve(name), text);
    }

    private record Run(int code, String message, Path dir) {}
    private Run run(String name, String... args) {
        Path dest = dir.resolve(name);
        var words = new ArrayList<>(List.of("fit-hichip", "coverage-bias", "--out", dest.toString(), "--resolution", "10"));
        words.addAll(List.of(args));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            int code = JLinAlgCli.run(words.toArray(String[]::new), stream, stream);
            return new Run(code, bytes.toString(), dest);
        }
    }

    @Test void originalIncludesBoundaryPeaksAndCountsEachContactEndBeforeDistanceFiltering() throws Exception {
        var sizes = file("chrom.sizes","chr2\t10\nchr1\t41\nchr3\t10\n");
        var joined = file("joined.tsv", HEADER +
                "chr1\t0\t10\tchr1\t0\t10\t3\nchr1\t0\t10\tchr1\t10\t20\t2\n" +
                "chr1\t20\t30\tchr1\t40\t41\t9\nchr2\t0\t10\tchr2\t0\t10\t3\n" +
                "chr1\t10\t20\tchr2\t0\t10\t90\n");
        var peaks = file("x.bed","track name=x\nchr1\t10\t10\n");
        var a = run("coverage","--interactions",joined.toString(),"--chrom-sizes",sizes.toString(),"--peaks",peaks.toString());
        assertEquals(0, a.code, a.message);
        assertTrue(a.message.contains("chr3"));
        assertEquals(List.of("Chr\tStart\tEnd\tCoverage\tIsPeak\tBias",
                "chr1\t0\t10\t8\t1\t1.6","chr1\t10\t20\t2\t1\t0.4",
                "chr1\t20\t30\t9\t0\t1.2","chr1\t30\t40\t0\t0\t0.0",
                "chr1\t40\t41\t0\t0\t0.0","chr2\t0\t10\t6\t0\t0.8"),
                Files.readAllLines(a.dir.resolve("coverage-bias.tsv")));
    }

    @Test void coverageMatchesRawMultiresolutionCoolerAndPrefixesNumericChromosomes() throws Exception {
        var path = dir.resolve("counts.mcool");
        try (var hdf = HdfFile.write(path)) {
            var group = hdf.putGroup("resolutions").putGroup("10");
            group.putAttribute("format","HDF5::Cooler"); group.putAttribute("format-version",3);
            group.putAttribute("bin-type","fixed"); group.putAttribute("bin-size",10);
            group.putAttribute("storage-mode","symmetric-upper");
            var chrom = group.putGroup("chroms"); chrom.putDataset("name",new String[]{"1","X"});
            chrom.putDataset("length",new int[]{20,10});
            var bins = group.putGroup("bins"); bins.putDataset("chrom",new int[]{0,0,1});
            bins.putDataset("start",new int[]{0,10,0}); bins.putDataset("end",new int[]{10,20,10});
            bins.putDataset("weight",new double[]{0.02,0.01,0.1});
            var index=group.putGroup("indexes"); index.putDataset("chrom_offset",new long[]{0,2,3});
            index.putDataset("bin1_offset",new long[]{0,2,3,4});
            var pixels=group.putGroup("pixels"); pixels.putDataset("bin1_id",new int[]{0,0,1,2});
            pixels.putDataset("bin2_id",new int[]{1,2,1,2}); pixels.putDataset("count",new int[]{2,70,5,1});
        }
        var sizes = file("ref.sizes","chr1\t20\nX\t10\n");
        var peaks = file("peaks.bed","chr1\t20\t40\n");
        var joined = file("pixels.tsv", HEADER + "chr1\t0\t10\tchr1\t10\t20\t2\n" +
                "chr1\t10\t20\tchr1\t10\t20\t5\nX\t0\t10\tX\t0\t10\t1\n");
        var a=run("a","--map",path.toString(),"--peaks",peaks.toString());
        var b=run("b","--interactions",joined.toString(),"--chrom-sizes",sizes.toString(),"--peaks",peaks.toString());
        assertEquals(0,a.code,a.message); assertEquals(0,b.code,b.message);
        assertEquals(Files.readString(b.dir.resolve("coverage-bias.tsv")),Files.readString(a.dir.resolve("coverage-bias.tsv")));
    }

    @Test void malformedAndMissingInputsExposeActionAndPublishNoTables() throws Exception {
        var sizes=file("r.sizes","chr1\t20\n");
        for (String text : List.of("chr1\t0\t10\tchr1\t10\t20\t2\n",
                HEADER+"chr1\t1\t11\tchr1\t10\t20\t2\n",
                HEADER+"chr1\t0\t10\tchr1\t10\t20\t-2\n")) {
            int id=text.hashCode();
            var f=file("f"+id,text);
            var a=run("invalid"+id,"--interactions",f.toString(),"--chrom-sizes",sizes.toString());
            assertEquals(2,a.code,a.message);
            assertTrue(Files.readString(a.dir.resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(a.dir.resolve("coverage-bias.tsv")));
        }
        var a=run("missing","--map",dir.resolve("absent.cool").toString());
        assertEquals(3,a.code,a.message);
        assertTrue(Files.readString(a.dir.resolve("WARNINGS.md")).contains("Restore"));
    }

    @Test void peaksInUnshiftedGenomeCoordinatesWarnForALocusExtract() throws Exception {
        var sizes = file("locus.sizes", "chr6\t20\n");
        var contacts = file("locus.tsv", HEADER + "chr6\t0\t10\tchr6\t10\t20\t2\n");
        var peaks = file("absolute.bed", "chr6\t122600000\t122601000\n");
        var result = run("shifted", "--interactions", contacts.toString(), "--chrom-sizes", sizes.toString(),
                "--peaks", peaks.toString());
        assertEquals(0, result.code, result.message);
        assertTrue(Files.readString(result.dir.resolve("WARNINGS.md")).contains("same coordinate offset"));
        assertTrue(Files.readString(result.dir.resolve("coverage-bias.tsv")).contains("chr6\t0\t10\t2\t0\t1.0"));
    }

    @Test void emptyContactsSkipAndEmptyPeakStratumPreservesZeroBias() throws Exception {
        var sizes=file("z.sizes","chr1\t10\n");
        var f=file("z.tsv",HEADER);
        var a=run("none","--interactions",f.toString(),"--chrom-sizes",sizes.toString());
        assertEquals(3,a.code,a.message);
        Files.writeString(f,HEADER+"chr1\t0\t10\tchr1\t0\t10\t0\n");
        var b=run("zero","--interactions",f.toString(),"--chrom-sizes",sizes.toString());
        assertEquals(0,b.code,b.message); assertTrue(b.message.contains("No --peaks"));
        assertTrue(Files.readString(b.dir.resolve("coverage-bias.tsv")).contains("chr1\t0\t10\t0\t0\t0.0"));
    }
}

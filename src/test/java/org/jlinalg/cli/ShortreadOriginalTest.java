/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ShortreadOriginalTest {
    @TempDir Path temp;

    private int run(String... args) {
        var stream = new PrintStream(new ByteArrayOutputStream());
        return ShortreadCli.run(args, stream, stream);
    }

    @Test void missingFastqAndInterpreterExplainRecovery() throws IOException {
        Path out = temp.resolve("skip");
        assertEquals(3, run("original", "--input", temp.resolve("absent").toString(), "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FASTQ"));
        Path fastq = Files.writeString(temp.resolve("sample.fastq"), "@id\nAC\n+\nHH\n");
        out = temp.resolve("no runtime");
        assertEquals(3, run("original", "--input", fastq.toString(), "--rscript",
                temp.resolve("unavailable executable").toString(), "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Rscript"));
        assertFalse(Files.exists(out.resolve("results")));
        assertFalse(Files.exists(out.resolve("work")));
    }

    @Test void fullModeRejectsSamplingArguments() throws IOException {
        Path fastq = Files.createFile(temp.resolve("sample.fastq"));
        Path out = temp.resolve("invalid");
        assertEquals(2, run("original", "--input", fastq.toString(), "--mode", "full",
                "--sample-size", "3", "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--mode sampled"));
        assertFalse(Files.exists(out.resolve("results")));
    }

    private Path info(String call, String n, String mapped) throws IOException {
        return Files.writeString(temp.resolve("run_info.json"), "{\"call\":\"" + call
                + "\",\"kallisto_version\":\"0.44.0\",\"n_processed\":" + n + ",\"n_pseudoaligned\":" + mapped + "}");
    }

    @Test void joinsSingleEndFragmentCountsAndKeepsShortreadNa() throws IOException {
        Path counts = Files.writeString(temp.resolve("reads.tsv"), "lane\tread\tfilter\taligned\ns\t4\tNA\tNA\n");
        var manifest = new HashMap<String,Object>();
        ShortreadKallisto.summarize(info("kallisto quant --single -i index sample.fq", "4", "3").toString(),
                counts, temp, manifest);
        assertEquals("s\t4\t3\t0.75", Files.readAllLines(temp.resolve("sample-summary.tsv")).get(1));
        assertTrue(Files.readString(counts).contains("NA\tNA"));
        assertEquals("0.44.0", manifest.get("kallisto_version"));
    }

    @Test void rejectsPairedFragmentUnitsDifferentDenominatorsAndImpossibleCounts() throws IOException {
        Path counts = Files.writeString(temp.resolve("reads.tsv"), "lane\tread\tfilter\taligned\ns\t4\tNA\tNA\n");
        for (String[] invalid : new String[][] {
                {"kallisto quant --single-overhang", "4", "3"}, {"kallisto quant --single", "5", "3"},
                {"kallisto quant --single", "4", "5"}, {"kallisto quant --single", "4", "0.9"}}) {
            Path source = info(invalid[0], invalid[1], invalid[2]);
            assertThrows(IOException.class, () -> ShortreadKallisto.summarize(source.toString(), counts, temp, new HashMap<>()));
            assertFalse(Files.exists(temp.resolve("sample-summary.tsv")));
        }
    }

    @Test void sampledModeRetainsTotalAndWarnsAboutAnalyzedSubset() throws IOException {
        Path result = Files.createDirectory(temp.resolve("results"));
        Files.createDirectories(result.resolve("report/image"));
        for (String name : ShortreadOriginal.TABLES) Files.writeString(result.resolve(name + ".tsv"), "header\n");
        for (String name : new String[] {"qa.rds","report/index.html","report/QA.css","report/image/bioclogo-small.gif"})
            Files.writeString(result.resolve(name), "product");
        Files.writeString(result.resolve("runtime.json"),
                "{\"ShortRead\":\"1.70.0\",\"mode\":\"sampled\",\"reads\":30,\"reads_analyzed\":10,\"warnings\":[]}");
        var warnings = new ArrayList<String>();
        ShortreadOriginal.verify(result, "sampled", 10, new HashMap<>(), warnings);
        assertTrue(warnings.stream().anyMatch(w -> w.contains("10 of 30")));
        assertThrows(IOException.class, () -> ShortreadOriginal.verify(result, "sampled", 11, new HashMap<>(), warnings));
        Files.delete(result.resolve("qa.rds"));
        assertThrows(IOException.class, () -> ShortreadOriginal.verify(result, "sampled", 10, new HashMap<>(), warnings));
    }
}
